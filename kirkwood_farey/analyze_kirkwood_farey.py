#!/usr/bin/env python3
"""Test of the 'Farey shadow law' on the Kirkwood gaps.

Input : data/mba_jpl.csv (fetch_data.py)
Output: results.json, gaps_table.csv, results_cache.npz (for plot_results.py)

Canonical variable: x = n/n_J = (a_J/a)^{3/2}; the j:k mean-motion resonance
with Jupiter sits at x = p/q (p > q), resonance order k = p - q.
All random draws use a fixed seed (SEED).
"""
import csv, json, math, os, sys
from fractions import Fraction
import numpy as np
from scipy import ndimage, stats

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "mba_jpl.csv")
SEED = 20261202
A_J = 5.2044
A_MIN, A_MAX = 2.0, 3.5
H = 0.002                    # histogram bin width in x
BG_MED_WIDE = 0.30           # first-pass median width
BG_MED = 0.12                # median-filter width (x units) for the background
BG_SIG = 0.015               # extra Gaussian smoothing of the background
SMOOTH_BINS = 1.0            # Gaussian sigma (bins) of the light smoothing of rho
R_SEARCH = 0.012             # max search radius for the minimum around p/q
W_MAX = 0.06                 # max half-width explored when measuring FWHM
Z_WIN = 0.004                # half-window of the Poisson detection test
N_BOOT = 300
N_PERM = 1000
N_CF = 10_000
CF_EPS = (1e-3, 1e-4)        # effective resolution in x for the CF depth
QMAX_LIST = (12, 15)
QMAX = 12                    # primary (pre-registered) choice
E_STRATA = {"all": (0.0, 1.0), "e<0.10": (0.0, 0.10), "e>0.15": (0.15, 1.0)}

rng = np.random.default_rng(SEED)
X_LO = (A_J / A_MAX) ** 1.5      # histogram support (overwritten from data)
X_HI = (A_J / A_MIN) ** 1.5
# Analysis window: JPL class MBA stops at a = 3.2 AU (x = 2.074; the last
# 0.08 in x is the class cut, so W_LO = 2.15, a < 3.11 AU) and the inner
# edge a < 2.1 AU is shaped by the nu6 secular resonance / Mars-crossing limit,
# not by a mean-motion resonance (counts also collapse there): W_HI = 3.80,
# a > 2.135 AU. Rationals are only tested inside [W_LO, W_HI].
W_LO, W_HI = 2.15, 3.80
EDGES = np.arange(X_LO, X_HI + H, H)
CENT = 0.5 * (EDGES[1:] + EDGES[:-1])


# ----------------------------------------------------------------- data ----
NPY = os.path.join(HERE, "data", "aei.npy")   # optional binary cache (a, e, i)


def load():
    if os.path.exists(NPY):
        a, e, inc = np.load(NPY).T
    else:
        a, e, inc = np.loadtxt(CSV, delimiter=",", skiprows=1, usecols=(1, 2, 3),
                               unpack=True)
    m = (a >= A_MIN) & (a <= A_MAX) & np.isfinite(e)
    return a[m], e[m], inc[m]


# ------------------------------------------------------ density + background
def background(counts):
    """Robust smooth background: wide-median first pass, then iterative
    median filtering (BG_MED) in which depressed bins (< 0.85 bg, dilated) are
    replaced by the current background, so that gaps do not pull it down."""
    c = counts.astype(float)
    def smooth(arr, width):
        n = int(round(width / H)) | 1
        b = ndimage.median_filter(arr, size=n, mode="nearest")
        return ndimage.gaussian_filter1d(b, BG_SIG / H, mode="nearest")
    bg = smooth(c, BG_MED_WIDE)
    for _ in range(8):
        low = ndimage.binary_dilation(c < 0.85 * bg, iterations=2)
        low &= (CENT >= W_LO) & (CENT <= W_HI)   # never touch the data edges
        bg = smooth(np.where(low, np.maximum(bg, c), c), BG_MED)
    return np.maximum(bg, 1e-9)


def rationals(qmax):
    out = set()
    for q in range(1, qmax + 1):
        for p in range(int(math.floor(X_LO * q)), int(math.ceil(X_HI * q)) + 1):
            if math.gcd(p, q) == 1 and W_LO <= p / q <= W_HI:
                out.add((p, q))
    return sorted(out, key=lambda t: t[0] / t[1])


# ------------------------------------------------------------ gap metrics --
def measure(rs, bg, x0, rsearch):
    """Depth D, FWHM half-width, centre of the depression around x0.
    rs = lightly smoothed density, bg = background (same grid)."""
    i0 = int(np.clip(np.searchsorted(CENT, x0), 0, len(CENT) - 1))
    nr = max(1, int(round(rsearch / H)))
    lo, hi = max(0, i0 - nr), min(len(CENT) - 1, i0 + nr)
    ratio = rs / bg
    j = lo + int(np.argmin(ratio[lo:hi + 1]))
    D = 1.0 - ratio[j]
    if D <= 0:
        return D, np.nan, CENT[j]
    half = 1.0 - D / 2.0
    nw = int(round(W_MAX / H))
    # walk outward from the minimum until ratio climbs above half-depth level
    left = j
    while left > max(0, j - nw) and ratio[left] < half:
        left -= 1
    right = j
    while right < min(len(CENT) - 1, j + nw) and ratio[right] < half:
        right += 1
    # linear interpolation of the crossing points
    def cross(k_in, k_out):
        r1, r2 = ratio[k_in], ratio[k_out]
        if r2 == r1:
            return CENT[k_out]
        return CENT[k_in] + (half - r1) / (r2 - r1) * (CENT[k_out] - CENT[k_in])
    if ratio[left] < half or ratio[right] < half:
        return D, np.nan, CENT[j]        # no half-depth crossing within W_MAX
    xl = cross(left + 1, left) if left < j else CENT[j] - H / 2
    xr = cross(right - 1, right) if right > j else CENT[j] + H / 2
    return D, 0.5 * (xr - xl), CENT[j]


def poisson_z(counts, bg, x0):
    m = np.abs(CENT - x0) <= Z_WIN
    obs, exp = counts[m].sum(), bg[m].sum()
    z = (exp - obs) / math.sqrt(max(exp, 1.0))
    p = stats.poisson.cdf(obs, exp)          # one-sided deficit probability
    return z, p, obs, exp


def analyse_stratum(x, qmax, boot=True):
    counts, _ = np.histogram(x, EDGES)
    bg = background(counts)
    rs = ndimage.gaussian_filter1d(counts.astype(float), SMOOTH_BINS)
    rats = rationals(qmax)
    n_tests = len(rats)
    # empirical null for the window-integrated deficit (background systematics
    # from families / imperfect smoothing dominate Poisson noise)
    nb = int(round(Z_WIN / H))
    ker = np.ones(2 * nb + 1)
    dw = 1 - np.convolve(counts, ker, "same") / np.convolve(bg, ker, "same")
    win = (CENT >= W_LO) & (CENT <= W_HI)
    dmed = float(np.median(dw[win]))
    dsig = float(1.4826 * np.median(np.abs(dw[win] - dmed)))
    d_thr = dmed + 3 * dsig
    rows = []
    # process lowest q (then lowest order) first, to flag contamination
    order = sorted(rats, key=lambda t: (t[1], t[0] - t[1]))
    detected_spans = []
    for p, q in order:
        x0 = p / q
        others = [pp / qq for pp, qq in rats if (pp, qq) != (p, q) and qq <= q]
        dmin = min([abs(x0 - o) for o in others], default=1.0)
        rsearch = min(R_SEARCH, 0.5 * dmin)
        D, hw, xmin = measure(rs, bg, x0, rsearch)
        z, pval, obs, exp = poisson_z(counts, bg, x0)
        contaminated = any(lo < x0 < hi or lo < xmin < hi
                           for lo, hi, _ in detected_spans)
        dwin = 1 - obs / exp
        det_pois = (pval < 0.05 / n_tests) and D > 0 and not contaminated
        # localisation: the depression must be narrower than half the distance
        # to the nearest rational of smaller-or-equal denominator, otherwise it
        # is a broad trough that cannot be attributed to p/q
        localized = bool(np.isfinite(hw) and hw < 0.5 * dmin)
        det = det_pois and dwin > d_thr and localized
        hw_lo = hw_hi = np.nan
        if det and boot:
            bs = []
            for _ in range(N_BOOT):
                cb = rng.poisson(counts)
                rsb = ndimage.gaussian_filter1d(cb.astype(float), SMOOTH_BINS)
                bs.append(measure(rsb, background(cb), x0, rsearch)[1])
            bs = np.array(bs, float)
            bs = bs[np.isfinite(bs)]
            if len(bs) > 10:
                hw_lo, hw_hi = np.percentile(bs, [16, 84])
        if det and np.isfinite(hw):
            detected_spans.append((xmin - hw, xmin + hw, (p, q)))
        rows.append(dict(p=p, q=q, x=x0, k=p - q, N=p * p - p * q + q * q,
                         a_AU=A_J * x0 ** (-2 / 3), D=D, halfwidth=hw,
                         halfwidth_lo=hw_lo, halfwidth_hi=hw_hi, x_min=xmin,
                         z=z, p_poisson=pval, n_obs=int(obs), n_exp=exp,
                         D_window=dwin, z_sys=(dwin - dmed) / dsig,
                         localized=localized, d_neigh=dmin,
                         contaminated=contaminated, detected_poisson_only=bool(det_pois),
                         detected=bool(det)))
    rows.sort(key=lambda r: r["x"])
    return dict(counts=counts, bg=bg, rs=rs, rows=rows, n=len(x),
                null=dict(D_window_median=dmed, D_window_sigma_robust=dsig,
                          D_window_threshold=d_thr, n_tests=n_tests))


# --------------------------------------------------------------- Test 1 ----
def ols(y, cols, names):
    X = np.column_stack([np.ones_like(y)] + cols)
    n, k = X.shape
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    rss = float(res @ res)
    tss = float(((y - y.mean()) ** 2).sum())
    dof = n - k
    out = dict(n=n, params=dict(zip(["const"] + names, beta.tolist())))
    out["R2"] = 1 - rss / tss if tss > 0 else np.nan
    out["R2_adj"] = 1 - (1 - out["R2"]) * (n - 1) / dof if dof > 0 else np.nan
    ll = -0.5 * n * (math.log(2 * math.pi * rss / n) + 1)
    out["AIC"] = 2 * (k + 1) - 2 * ll
    out["BIC"] = (k + 1) * math.log(n) - 2 * ll
    if dof > 0:
        s2 = rss / dof
        cov = s2 * np.linalg.inv(X.T @ X)
        se = np.sqrt(np.diag(cov))
        t = beta / se
        pv = 2 * stats.t.sf(np.abs(t), dof)
        out["se"] = dict(zip(["const"] + names, se.tolist()))
        out["pvalue"] = dict(zip(["const"] + names, pv.tolist()))
        tc = stats.t.ppf(0.975, dof)
        out["ci95"] = {nm: [b - tc * s, b + tc * s] for nm, b, s in
                       zip(["const"] + names, beta, se)}
    out["residuals"] = res.tolist()
    return out


def test1(rows, key="detected"):
    d = [r for r in rows if r[key] and np.isfinite(r["halfwidth"])
         and r["halfwidth"] > 0]
    out = dict(n_detected=len(d), gaps=[f"{r['p']}:{r['q']}" for r in d])
    # Complementary (not pre-registered): depth D of ALL rationals vs q, k
    allr = [r for r in rows if not r["contaminated"]]
    Dv = np.array([r["D"] for r in allr])
    out["supp_D_all"] = ols(Dv, [np.log([r["q"] for r in allr]),
                                 np.array([r["k"] for r in allr], float)],
                            ["log_q", "k"])
    out["supp_D_all"].pop("residuals", None)
    if len(d) < 4:
        out["verdict"] = "insufficient detected gaps (<4) to fit"
        return out
    y = np.log([r["halfwidth"] for r in d])
    lq = np.log([r["q"] for r in d])
    lN = np.log([r["N"] for r in d])
    k = np.array([r["k"] for r in d], float)
    out["M1_logq"] = ols(y, [lq], ["log_q"])
    out["M2_logN"] = ols(y, [lN], ["log_N"])
    out["M3_k"] = ols(y, [k], ["k"])
    if len(d) >= 5:
        out["M4_logq_k"] = ols(y, [lq, k], ["log_q", "k"])
        pq = out["M4_logq_k"].get("pvalue", {}).get("log_q", np.nan)
        out["killtest1_p_logq_given_k"] = pq
        out["killtest1_triggered"] = bool(not (pq <= 0.05))
    # q and k are correlated in the sample: report it
    out["corr_logq_k"] = float(np.corrcoef(lq, k)[0, 1]) if np.std(lq) > 0 and np.std(k) > 0 else np.nan
    return out


# --------------------------------------------------------------- Test 2 ----
def depth_field(st, rsearch=0.006):
    """D(x) on the bin grid with a fixed search radius (same rule for all
    position sets)."""
    ratio = st["rs"] / st["bg"]
    nr = int(round(rsearch / H))
    return 1.0 - ndimage.minimum_filter1d(ratio, 2 * nr + 1, mode="nearest")


def test2(st, qmax):
    Dx = depth_field(st)
    rats = rationals(qmax)
    M = len(rats)
    lo, hi = W_LO, W_HI
    idx = lambda xs: np.clip(np.searchsorted(CENT, xs), 0, len(CENT) - 1)
    xf = np.array([p / q for p, q in rats])
    Df = Dx[idx(xf)].mean()
    xu = lo + (np.arange(M) + 0.5) * (hi - lo) / M
    Du = Dx[idx(xu)].mean()
    rnd = rng.uniform(lo, hi, size=(N_PERM, M))
    Dr = Dx[idx(rnd)].mean(axis=1)
    p_perm = (1 + np.sum(Dr >= Df)) / (N_PERM + 1)
    # uniform grid with random phase (same M), to avoid a single lucky phase
    ph = rng.uniform(0, 1, N_PERM)
    Dug = np.array([Dx[idx(lo + (np.arange(M) + f) * (hi - lo) / M)].mean() for f in ph])
    by_q = {}
    for qq in range(1, qmax + 1):
        sel = [Dx[idx(p / q)] for p, q in rats if q == qq]
        if sel:
            by_q[qq] = dict(n=len(sel), mean_D=float(np.mean(sel)))
    # restricted to low-order resonances vs high-order ones
    lowk = [Dx[idx(p / q)] for p, q in rats if p - q <= 3]
    highk = [Dx[idx(p / q)] for p, q in rats if p - q > 3]
    return dict(M=M, mean_D_farey=float(Df), mean_D_uniform_grid=float(Du),
                mean_D_uniform_grid_random_phase=float(Dug.mean()),
                p_vs_uniform_grid_random_phase=float((1 + np.sum(Dug >= Df)) / (N_PERM + 1)),
                mean_D_random=float(Dr.mean()), sd_D_random=float(Dr.std()),
                p_permutation=float(p_perm), z_vs_random=float((Df - Dr.mean()) / Dr.std()),
                mean_D_by_q=by_q,
                mean_D_order_le3=float(np.mean(lowk)) if lowk else None,
                n_order_le3=len(lowk),
                mean_D_order_gt3=float(np.mean(highk)) if highk else None,
                n_order_gt3=len(highk),
                _Dr=Dr, _Dug=Dug)


# --------------------------------------------------------------- Test 3 ----
def cf_quotients(x, eps, maxdepth=40):
    """Vectorised continued fractions of x, truncated when the convergent
    p_n/q_n satisfies |x - p_n/q_n| < eps. Returns list of arrays of the
    partial quotients a_1..a_n (a_0 excluded)."""
    x = np.asarray(x, float)
    n = len(x)
    a0 = np.floor(x)
    frac = x - a0
    h_prev, h = np.ones(n), a0.copy()          # numerators
    k_prev, k = np.zeros(n), np.ones(n)        # denominators
    active = np.abs(x - h / k) >= eps
    quot = np.zeros((n, maxdepth), dtype=np.int64)
    depth = np.zeros(n, dtype=int)
    for d in range(maxdepth):
        if not active.any():
            break
        with np.errstate(divide="ignore", invalid="ignore"):
            y = np.where(active & (frac > 0), 1.0 / frac, np.nan)
        ok = active & np.isfinite(y)
        ai = np.where(ok, np.floor(y), 0)
        quot[ok, d] = ai[ok].astype(np.int64)
        depth[ok] += 1
        h_new = ai * h + h_prev
        k_new = ai * k + k_prev
        h_prev = np.where(ok, h, h_prev); h = np.where(ok, h_new, h)
        k_prev = np.where(ok, k, k_prev); k = np.where(ok, k_new, k)
        frac = np.where(ok, y - ai, frac)
        active = ok & (np.abs(x - h / k) >= eps)
    return quot, depth


def cf_stats(x, eps):
    quot, depth = cf_quotients(x, eps)
    mask = np.arange(quot.shape[1])[None, :] < depth[:, None]
    allq = quot[mask]
    allq = allq[allq > 0]
    frac1 = float(np.mean(allq == 1))
    gm = float(np.exp(np.mean(np.log(allq))))
    # first partial quotient a_1: large a_1 <=> x close to an integer
    hist = np.array([np.sum(allq == 1), np.sum(allq == 2), np.sum(allq == 3),
                     np.sum(allq == 4), np.sum((allq >= 5) & (allq <= 9)),
                     np.sum(allq >= 10)])
    return dict(frac_ones=frac1, geo_mean=gm, mean_depth=float(depth.mean()),
                max_quotient_mean=float(np.mean(np.max(np.where(mask, quot, 0), axis=1))),
                hist=hist)


def sample_background(bg, n):
    cdf = np.cumsum(bg); cdf /= cdf[-1]
    u = rng.uniform(size=n)
    i = np.searchsorted(cdf, u)
    return EDGES[i] + rng.uniform(size=n) * H


def test3(x_all, bg, mask_spans=None):
    out = {}
    if mask_spans:
        keep = np.ones_like(x_all, bool)
        for lo, hi in mask_spans:
            keep &= ~((x_all > lo) & (x_all < hi))
        x_all = x_all[keep]
        bgm = bg.copy()
        for lo, hi in mask_spans:
            bgm[(CENT > lo) & (CENT < hi)] = 0
        bg = bgm
    real = rng.choice(x_all, N_CF, replace=False)
    for eps in CF_EPS:
        sr = cf_stats(real, eps)
        ctrl = [cf_stats(sample_background(bg, N_CF), eps) for _ in range(N_PERM)]
        f1 = np.array([c["frac_ones"] for c in ctrl])
        gm = np.array([c["geo_mean"] for c in ctrl])
        hc = np.sum([c["hist"] for c in ctrl], axis=0) / N_PERM
        chi2, pchi = stats.chisquare(sr["hist"], hc * sr["hist"].sum() / hc.sum())
        p_f1 = (1 + min(np.sum(f1 >= sr["frac_ones"]), np.sum(f1 <= sr["frac_ones"]))) * 2 / (N_PERM + 1)
        p_gm = (1 + min(np.sum(gm >= sr["geo_mean"]), np.sum(gm <= sr["geo_mean"]))) * 2 / (N_PERM + 1)
        out[f"eps={eps:g}"] = dict(
            real=dict(frac_ones=sr["frac_ones"], geo_mean=sr["geo_mean"],
                      mean_depth=sr["mean_depth"], hist=sr["hist"].tolist()),
            control_mean=dict(frac_ones=float(f1.mean()), geo_mean=float(gm.mean()),
                              hist=hc.tolist()),
            control_sd=dict(frac_ones=float(f1.std()), geo_mean=float(gm.std())),
            z_frac_ones=float((sr["frac_ones"] - f1.mean()) / f1.std()),
            z_geo_mean=float((sr["geo_mean"] - gm.mean()) / gm.std()),
            p_frac_ones=float(min(1, p_f1)), p_geo_mean=float(min(1, p_gm)),
            chi2=float(chi2), p_chi2=float(pchi),
            hist_bins=["1", "2", "3", "4", "5-9", ">=10"],
            _f1=f1, _gm=gm)
        sig = (min(p_f1, p_gm, pchi) < 0.05)
        out[f"eps={eps:g}"]["killtest2_triggered"] = bool(not sig)
        # direction expected under the Bad hypothesis: more 1s, smaller geo mean
        out[f"eps={eps:g}"]["direction_bad"] = bool(
            sr["frac_ones"] > f1.mean() and sr["geo_mean"] < gm.mean())
    return out


# ---------------------------------------------------------------- main ------
def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items() if not str(k).startswith("_")}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    return o


def main():
    global X_LO, X_HI, EDGES, CENT
    a, e, inc = load()
    x = (A_J / a) ** 1.5
    X_LO, X_HI = x.min() - 1e-9, x.max() + 1e-9
    EDGES = np.arange(X_LO, X_HI + H, H)
    CENT = 0.5 * (EDGES[1:] + EDGES[:-1])
    print(f"[data] {len(a)} asteroids, x in [{x.min():.3f}, {x.max():.3f}]")
    res = dict(meta=dict(n_objects=int(len(a)), a_J=A_J, a_range=[A_MIN, A_MAX],
                         x_range_data=[X_LO, X_HI], x_window_tested=[W_LO, W_HI],
                         a_range_data=[float(a.min()), float(a.max())], bin_width_x=H, seed=SEED,
                         qmax_primary=QMAX, n_boot=N_BOOT, n_perm=N_PERM,
                         n_cf=N_CF, cf_eps=list(CF_EPS),
                         n_e_lt_0_10=int(np.sum(e < 0.10)),
                         n_e_gt_0_15=int(np.sum(e > 0.15))))
    strata = {}
    for name, (elo, ehi) in E_STRATA.items():
        m = (e >= elo) & (e < ehi) if name != "e>0.15" else (e > elo)
        print(f"[stratum {name}] n={m.sum()}")
        strata[name] = analyse_stratum(x[m], QMAX, boot=True)
    res["detection_null"] = {name: st["null"] for name, st in strata.items()}
    res["test1"] = {name: test1(st["rows"]) for name, st in strata.items()}
    # e-stratification: width ratio (e>0.15)/(e<0.10) for gaps found in both
    both = []
    lo_rows = {(r["p"], r["q"]): r for r in strata["e<0.10"]["rows"] if r["detected"]}
    for r in strata["e>0.15"]["rows"]:
        if r["detected"] and (r["p"], r["q"]) in lo_rows:
            rl = lo_rows[(r["p"], r["q"])]
            both.append(dict(gap=f"{r['p']}:{r['q']}", k=r["k"], q=r["q"],
                             hw_lowe=rl["halfwidth"], hw_highe=r["halfwidth"],
                             ratio=r["halfwidth"] / rl["halfwidth"],
                             D_lowe=rl["D"], D_highe=r["D"]))
    em = {n: float(np.median(e[((e >= lo) & (e < hi)) if n != "e>0.15" else (e > lo)]))
          for n, (lo, hi) in E_STRATA.items()}
    res["e_stratification"] = dict(median_e=em, common_gaps=both)
    res["test1_sensitivity_poisson_only"] = {name: test1(st["rows"], "detected_poisson_only")
                                             for name, st in strata.items()}
    res["test2"] = {}
    t2keep = {}
    for qm in QMAX_LIST:
        t2 = test2(strata["all"], qm)
        t2keep[qm] = t2
        res["test2"][f"Qmax={qm}"] = t2
    t3 = test3(x, strata["all"]["bg"])
    res["test3"] = t3
    # Diagnostic (not pre-registered): mask the detected gaps (+-2 half-widths)
    # in both the real sample and the smooth control, to see whether the CF
    # signal is entirely carried by the few detected low-q gaps.
    spans = [(r["x_min"] - 2 * r["halfwidth"], r["x_min"] + 2 * r["halfwidth"])
             for r in strata["all"]["rows"] if r["detected"]]
    t3m = test3(x, strata["all"]["bg"], spans)
    res["test3_masked_detected_gaps"] = dict(masked_spans_x=spans, **t3m)
    # Test 2 restricted to small denominators (diagnostic)
    st = strata["all"]; Dx = depth_field(st)
    ix = lambda xs: np.clip(np.searchsorted(CENT, xs), 0, len(CENT) - 1)
    sub = {}
    for Q in (1, 2, 3, 4, 5, 6, 8):
        rr = [p / q for p, q in rationals(Q)]
        Df = float(Dx[ix(np.array(rr))].mean())
        Dr = Dx[ix(rng.uniform(W_LO, W_HI, size=(N_PERM, len(rr))))].mean(axis=1)
        sub[f"q<={Q}"] = dict(M=len(rr), mean_D_farey=Df, mean_D_random=float(Dr.mean()),
                              p_permutation=float((1 + np.sum(Dr >= Df)) / (N_PERM + 1)))
    res["test2_by_qmax_cut"] = sub
    # verdicts
    k1 = res["test1"]["all"].get("killtest1_triggered")
    res["verdicts"] = dict(
        killtest1_all=k1,
        killtest1_by_stratum={n: res["test1"][n].get("killtest1_triggered") for n in strata},
        killtest2={k: v["killtest2_triggered"] for k, v in t3.items()})
    with open(os.path.join(HERE, "results.json"), "w") as f:
        json.dump(clean(res), f, indent=2)
    # gaps table
    with open(os.path.join(HERE, "gaps_table.csv"), "w", newline="") as f:
        cols = ["stratum", "p", "q", "k", "N", "x", "a_AU", "x_min", "D", "halfwidth",
                "halfwidth_lo", "halfwidth_hi", "z", "p_poisson", "n_obs", "n_exp",
                "D_window", "z_sys", "d_neigh", "localized", "contaminated", "detected_poisson_only", "detected"]
        w = csv.writer(f); w.writerow(cols)
        for name, st in strata.items():
            for r in st["rows"]:
                w.writerow([name] + [(f"{r[c]:.6g}" if isinstance(r[c], float) else r[c]) for c in cols[1:]])
    # cache for plots
    np.savez_compressed(os.path.join(HERE, "results_cache.npz"),
                        edges=EDGES, cent=CENT,
                        **{f"counts_{n}": st["counts"] for n, st in strata.items()},
                        **{f"bg_{n}": st["bg"] for n, st in strata.items()},
                        t2_Dr=t2keep[QMAX]["_Dr"], t2_Dug=t2keep[QMAX]["_Dug"],
                        **{f"t3_f1_{k}": v["_f1"] for k, v in t3.items()},
                        **{f"t3_gm_{k}": v["_gm"] for k, v in t3.items()})
    print(json.dumps(clean(res["verdicts"]), indent=2))


if __name__ == "__main__":
    main()

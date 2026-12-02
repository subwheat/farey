#!/usr/bin/env python3
"""Three publication-style figures from results.json / gaps_table.csv /
results_cache.npz (produced by analyze_kirkwood_farey.py)."""
import csv, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 200,
                     "font.family": "DejaVu Sans"})

res = json.load(open(os.path.join(HERE, "results.json")))
cache = np.load(os.path.join(HERE, "results_cache.npz"))
rows = list(csv.DictReader(open(os.path.join(HERE, "gaps_table.csv"))))
cent, edges = cache["cent"], cache["edges"]
H = edges[1] - edges[0]
QMAX = res["meta"]["qmax_primary"]
cmap = plt.get_cmap("viridis_r")

# ---------------------------------------------------------------- Fig 1 ----
fig, (ax, axr) = plt.subplots(2, 1, figsize=(7.2, 5.2), sharex=True,
                              gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.06))
c, bg = cache["counts_all"], cache["bg_all"]
ax.step(cent, c / H, where="mid", lw=0.6, color="0.15", label=r"$\rho(x)$ (JPL, numérotés)")
ax.plot(cent, bg / H, lw=1.2, color="#d1495b", label=r"fond lisse $\rho_{\rm fond}$")
ratio = c / bg
axr.plot(cent, ratio, lw=0.5, color="0.2")
axr.axhline(1, color="#d1495b", lw=0.8)
allrows = [r for r in rows if r["stratum"] == "all"]
for r in allrows:
    q = int(r["q"]); x = float(r["x"])
    col = cmap((q - 1) / (QMAX - 1))
    det = r["detected"] == "True"
    ax.axvline(x, ymin=0, ymax=1, color=col, lw=1.1 if det else 0.4,
               alpha=0.9 if det else 0.35, ls="-" if det else ":")
    if det and q <= 5:
        ax.text(x, ax.get_ylim()[1] if False else (c / H).max() * 1.02,
                f"{r['p']}:{r['q']}", rotation=90, ha="center", va="bottom", fontsize=7)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(1, QMAX))
cb = fig.colorbar(sm, ax=[ax, axr], pad=0.01, fraction=0.03)
cb.set_label(r"dénominateur $q$ (trait plein : lacune détectée)")
ax.set_ylabel(r"densité $dN/dx$")
ax.set_ylim(0, (c / H).max() * 1.15)
ax.legend(loc="upper right", frameon=False, fontsize=8)
axr.set_ylim(0, 1.6)
axr.set_ylabel(r"$\rho/\rho_{\rm fond}$")
axr.set_xlabel(r"$x = n/n_J = (a_J/a)^{3/2}$")
ax.set_title("Ceinture principale (JPL SBDB, classe MBA) : "
             + f"{res['meta']['n_objects']:,}".replace(",", " ") + " astéroïdes numérotés")
ax.axvspan(res["meta"]["x_window_tested"][1], cent[-1], color="0.9", zorder=0)
axr.axvspan(res["meta"]["x_window_tested"][1], cent[-1], color="0.9", zorder=0)
for a_ in (ax, axr):
    a_.axvspan(cent[0], res["meta"]["x_window_tested"][0], color="0.9", zorder=0)
fig.savefig(os.path.join(OUT, "fig1_density_farey.png"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Fig 2 ----
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True)
mk = {"all": ("o", "0.1"), "e<0.10": ("s", "#2e86ab"), "e>0.15": ("^", "#d1495b")}
for st, (m, col) in mk.items():
    d = [r for r in rows if r["stratum"] == st and r["detected"] == "True"
         and r["halfwidth"] not in ("", "nan")]
    if not d:
        continue
    q = np.array([int(r["q"]) for r in d]); k = np.array([int(r["k"]) for r in d])
    w = np.array([float(r["halfwidth"]) for r in d])
    lo = np.array([float(r["halfwidth_lo"]) if r["halfwidth_lo"] not in ("", "nan") else np.nan for r in d])
    hi = np.array([float(r["halfwidth_hi"]) if r["halfwidth_hi"] not in ("", "nan") else np.nan for r in d])
    yerr = np.vstack([np.clip(w - np.nan_to_num(lo, nan=w), 0, None),
                      np.clip(np.nan_to_num(hi, nan=w) - w, 0, None)])
    jit = {"all": 0.0, "e<0.10": -0.06, "e>0.15": 0.06}[st]
    axs[0].errorbar(q * np.exp(jit), w, yerr=yerr, fmt=m, color=col, ms=4,
                    lw=0.7, capsize=1.5, label=f"{st} (n={len(d)})")
    axs[1].errorbar(k + jit * 3, w, yerr=yerr, fmt=m, color=col, ms=4, lw=0.7, capsize=1.5)
    if st == "all":
        for r, qq, kk, ww in zip(d, q, k, w):
            axs[0].annotate(f"{r['p']}:{r['q']}", (qq, ww), fontsize=6, xytext=(3, 2),
                            textcoords="offset points")
t1 = res["test1"]["all"]
if "M1_logq" in t1:
    b0 = t1["M1_logq"]["params"]["const"]; b1 = t1["M1_logq"]["params"]["log_q"]
    qq = np.linspace(1, QMAX, 50)
    axs[0].plot(qq, np.exp(b0) * qq ** b1, "k--", lw=0.8, label=f"ajust. pente {b1:.2f}")
    for s, ls in ((-1, ":"), (-2, "-.")):
        axs[0].plot(qq, np.exp(b0) * qq ** s, color="0.6", ls=ls, lw=0.8, label=f"pente {s}")
if "M3_k" in t1:
    b0 = t1["M3_k"]["params"]["const"]; b1 = t1["M3_k"]["params"]["k"]
    kk = np.linspace(0.8, max(int(r["k"]) for r in rows if r["detected"] == "True") + 1, 50)
    axs[1].plot(kk, np.exp(b0 + b1 * kk), "k--", lw=0.8, label=rf"$\propto e^{{{b1:.2f}k}}$")
    axs[1].legend(frameon=False, fontsize=7)
for a_ in axs:
    a_.set_yscale("log")
axs[0].set_xscale("log")
axs[0].set_xlabel(r"dénominateur $q$"); axs[1].set_xlabel(r"ordre $k=|p-q|$")
axs[0].set_ylabel(r"demi-largeur FWHM $\Delta x$")
axs[0].legend(frameon=False, fontsize=6.5, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_width_scaling.png"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Fig 3 ----
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.8))
key = "eps=0.001"
t3 = res["test3"][key]
bins = t3["hist_bins"]
real = np.array(t3["real"]["hist"], float); ctrl = np.array(t3["control_mean"]["hist"], float)
xx = np.arange(len(bins))
axs[0].bar(xx - 0.2, real / real.sum(), 0.4, color="0.2", label="astéroïdes réels")
axs[0].bar(xx + 0.2, ctrl / ctrl.sum(), 0.4, color="#d1495b", alpha=0.8, label="fond lisse")
axs[0].set_xticks(xx); axs[0].set_xticklabels(bins)
axs[0].set_xlabel("quotient partiel $a_i$"); axs[0].set_ylabel("fraction")
axs[0].set_title(rf"CF de $x$ ($\varepsilon={key[4:]}$)", fontsize=8)
axs[0].legend(frameon=False, fontsize=7)
gm = cache[f"t3_gm_{key}"]
axs[1].hist(gm, 40, color="#d1495b", alpha=0.7, label="fond lisse (1000 tirages)")
axs[1].axvline(t3["real"]["geo_mean"], color="0.1", lw=1.5, label="réel")
axs[1].set_xlabel("moyenne géométrique des $a_i$")
axs[1].set_title(f"z = {t3['z_geo_mean']:.1f}, p = {t3['p_geo_mean']:.3g}", fontsize=8)
axs[1].legend(frameon=False, fontsize=6.5)
t2 = res["test2"][f"Qmax={QMAX}"]
axs[2].hist(cache["t2_Dr"], 40, color="0.6", alpha=0.8, label="positions aléatoires")
axs[2].hist(cache["t2_Dug"], 40, color="#2e86ab", alpha=0.6, label="grille uniforme (phase aléat.)")
axs[2].axvline(t2["mean_D_farey"], color="#d1495b", lw=1.5, label=rf"Farey $q\leq{QMAX}$")
axs[2].set_xlabel(r"profondeur moyenne $\langle D\rangle$")
axs[2].set_title(f"Test 2 : p_perm = {t2['p_permutation']:.3g}", fontsize=8)
axs[2].legend(frameon=False, fontsize=6.5)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig3_quotients_controls.png"), bbox_inches="tight")
plt.close(fig)
print("figures written to", OUT)

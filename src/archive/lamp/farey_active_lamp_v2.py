#!/usr/bin/env python3
"""
FAREY-ACTIVE-LAMP-v2 — Extension active de farey_wandering_lamp_v1.py.
Zéro dépendance externe (Python 3.9+ bibliothèque standard uniquement).

Teste si une lampe aveugle choisissant localement son pas favorise des
préfixes à petits quotients partiels. Les centres et leurs angles sont
calculés en double précision. À kappa <= 0.5, les fenêtres sont emboîtées.

Usage :
  python3 farey_active_lamp_v2.py
  python3 farey_active_lamp_v2.py --walks 150 --steps 22 --probes 7 --json certificat_active_lamp_v2.json
"""

import argparse
import json
import math
import random
import time
from typing import Any, Dict, List, Optional, Set, Tuple

SQRT3 = math.sqrt(3.0)
Vertex = Tuple[int, int]
Edge = Tuple[Vertex, Vertex]
TriangleInfo = Tuple[Vertex, Vertex, Vertex, float, float, float]


def eisenstein_norm(p: int, q: int) -> int:
    return p * p - p * q + q * q


def theta_deg(p: int, q: int) -> float:
    u = p - 0.5 * q
    v = (SQRT3 * 0.5) * q
    return math.degrees(2.0 * math.atan2(v, u))


def slope_from_theta_deg(th_deg: float) -> float:
    a = math.radians(th_deg) * 0.5
    return 0.5 + (SQRT3 * 0.5) / math.tan(a)


def certified_continued_fraction(lo_deg: float, hi_deg: float, max_terms: int = 40) -> List[int]:
    """Préfixe commun aux deux bornes, calculé ici en double précision."""
    x_lo = slope_from_theta_deg(hi_deg)
    x_hi = slope_from_theta_deg(lo_deg)
    cf: List[int] = []
    for _ in range(max_terms):
        a_lo = math.floor(x_lo)
        a_hi = math.floor(x_hi)
        if a_lo != a_hi:
            break
        cf.append(int(a_lo))
        r_lo = x_lo - a_lo
        r_hi = x_hi - a_hi
        if r_lo <= 1e-13 or r_hi <= 1e-13:
            break
        x_lo, x_hi = 1.0 / r_hi, 1.0 / r_lo
    return cf


def analyze_beam(m_max: int, center_deg: float, h_deg: float, eps: float = 1e-12) -> Dict[str, Any]:
    """Construit le complexe, contrôle Euler et calcule traversée, degré de faces et hub."""
    lo = center_deg - h_deg
    hi = center_deg + h_deg
    v_in: Set[Vertex] = set()
    e_in: Set[Edge] = set()
    t_in: List[TriangleInfo] = []
    a0: Vertex = (1, 0)
    b0: Vertex = (2, 1)
    ta0, tb0 = 0.0, 60.0
    if lo - eps <= ta0 <= hi + eps:
        v_in.add(a0)
    if lo - eps <= tb0 <= hi + eps:
        v_in.add(b0)
    if a0 in v_in and b0 in v_in:
        e_in.add((a0, b0))

    stack: List[Tuple[Vertex, Vertex, float, float]] = [(a0, b0, ta0, tb0)]
    while stack:
        a, b, ta, tb = stack.pop()
        if tb < lo - eps or ta > hi + eps:
            continue
        mp = a[0] + b[0]
        mq = a[1] + b[1]
        if mp * mp - mp * mq + mq * mq <= m_max:
            m: Vertex = (mp, mq)
            tm = math.degrees(2.0 * math.atan2(SQRT3 * 0.5 * mq, mp - 0.5 * mq))
            m_in = lo - eps <= tm <= hi + eps
            a_in = lo - eps <= ta <= hi + eps
            b_in = lo - eps <= tb <= hi + eps
            if m_in:
                v_in.add(m)
                if a_in:
                    e_in.add((a, m) if a < m else (m, a))
                if b_in:
                    e_in.add((m, b) if m < b else (b, m))
                if a_in and b_in:
                    t_in.append((a, m, b, ta, tm, tb))
            stack.append((a, m, ta, tm))
            stack.append((m, b, tm, tb))

    v_cnt, e_cnt, f_cnt = len(v_in), len(e_in), len(t_in)
    chi = v_cnt - e_cnt + f_cnt
    expected_chi = 1 if v_cnt > 0 else 0
    assert chi == expected_chi, f"Euler violé : V={v_cnt}, E={e_cnt}, F={f_cnt}, chi={chi}"

    deg: Dict[Vertex, int] = {}
    crossing = False
    shared = 0
    if f_cnt > 0:
        e2c: Dict[Edge, List[int]] = {}
        cls: List[int] = []
        for i, (a, m, b, ta, tm, tb) in enumerate(t_in):
            deg[a] = deg.get(a, 0) + 1
            deg[m] = deg.get(m, 0) + 1
            deg[b] = deg.get(b, 0) + 1
            if tb <= center_deg + eps:
                cls.append(0)
            elif ta >= center_deg - eps:
                cls.append(2)
            else:
                cls.append(1)
            for u, w in ((a, m), (m, b), (a, b)):
                e = (u, w) if u < w else (w, u)
                lst = e2c.get(e)
                if lst is None:
                    e2c[e] = [i]
                else:
                    lst.append(i)

        adj: List[List[int]] = [[] for _ in range(f_cnt)]
        for cl in e2c.values():
            if len(cl) == 2:
                shared += 1
                adj[cl[0]].append(cl[1])
                adj[cl[1]].append(cl[0])

        l_starts = [i for i, c in enumerate(cls) if c == 0]
        r_set = {i for i, c in enumerate(cls) if c == 2}
        if l_starts and r_set:
            vis = set(l_starts)
            st = list(l_starts)
            while st:
                cur = st.pop()
                if cur in r_set:
                    crossing = True
                    break
                for nxt in adj[cur]:
                    if nxt not in vis:
                        vis.add(nxt)
                        st.append(nxt)

    max_tri_deg = max(deg.values()) if deg else 0
    hub = max(deg.items(), key=lambda kv: kv[1])[0] if deg else None
    return {"V": v_cnt, "E": e_cnt, "F": f_cnt, "shared": shared, "crossing": crossing,
            "max_tri_deg": max_tri_deg, "hub": hub}


def run_fan_trap_diagnostic() -> List[Dict[str, Any]]:
    tc_31 = theta_deg(3, 1)
    rows: List[Dict[str, Any]] = []
    for k in range(-5, 6):
        th = tc_31 + k * 0.25
        r = analyze_beam(3200, th, 0.9375)
        rows.append({
            "theta_deg": th, "dist_deg": th - tc_31,
            "dist_in_h": (th - tc_31) / 0.9375,
            "V": r["V"], "F": r["F"], "max_tri_deg": r["max_tri_deg"],
            "F_over_deg": (r["F"] / r["max_tri_deg"]) if r["max_tri_deg"] > 0 else 0.0,
            "crossing": r["crossing"],
            "hub": f"{r['hub'][0]}/{r['hub'][1]}" if r["hub"] else "-",
        })
    return rows


def score_candidate(policy: str, r: Dict[str, Any]) -> Tuple[Any, ...]:
    f_cnt = r["F"]
    md = r["max_tri_deg"]
    sh = r["shared"]
    v_cnt = r["V"]
    cr = 1 if r["crossing"] else 0
    ratio = round((f_cnt / md), 6) if md > 0 else 0.0
    if policy == "max_F":
        return (f_cnt, sh, v_cnt)
    if policy == "cross_only":
        return (cr,)
    if policy == "F_over_deg_only":
        return (ratio, f_cnt)
    if policy == "cross_and_F_over_deg":
        return (cr, ratio, f_cnt)
    if policy == "min_F_seeker":
        return (-f_cnt, -v_cnt)
    raise ValueError(f"Politique inconnue : {policy}")


def run_policy_benchmark(policy: str, n_walks: int, t_steps: int, m0: int, h0: float,
                         kappa: float, k_probes: int, random_probes: bool,
                         seed: int = 42) -> Dict[str, Any]:
    rng = random.Random(seed)
    grid_offsets = ([(-1.0 + 2.0 * j / (k_probes - 1)) for j in range(k_probes)]
                    if k_probes > 1 else [0.0])
    all_tail: List[int] = []
    deep_tail: List[int] = []
    max_a_per_walk: List[int] = []
    cf_lens: List[int] = []
    deep_lens: List[int] = []
    samples: List[Dict[str, Any]] = []
    steps_acc = 0
    oui_acc = 0
    well_acc = 0
    f_acc = 0.0
    md_acc = 0.0
    for w in range(n_walks):
        theta = rng.uniform(h0, 60.0 - h0)
        for t in range(t_steps):
            m_t = m0 * (2 ** t)
            h_t = h0 / (2 ** t)
            r = analyze_beam(m_t, theta, h_t)
            steps_acc += 1
            f_acc += r["F"]
            md_acc += r["max_tri_deg"]
            if r["crossing"]:
                oui_acc += 1
            if r["F"] == 0 and r["V"] <= 1:
                well_acc += 1
            if t == t_steps - 1:
                cf = certified_continued_fraction(max(1e-9, theta - h_t), min(60.0 - 1e-9, theta + h_t))
                tail = cf[1:]
                deep = cf[3:]
                cf_lens.append(len(tail))
                deep_lens.append(len(deep))
                if tail:
                    all_tail.extend(tail)
                    max_a_per_walk.append(max(tail))
                if deep:
                    deep_tail.extend(deep)
                if w < 6:
                    samples.append({"theta_deg": round(theta, 6), "cert_cf": cf})
                break

            m_next = m0 * (2 ** (t + 1))
            h_next = h0 / (2 ** (t + 1))
            sigma = kappa * h_t
            if policy == "passive":
                theta = max(h_next, min(60.0 - h_next, theta + sigma * rng.uniform(-1.0, 1.0)))
            else:
                offsets = ([rng.uniform(-1.0, 1.0) for _ in range(k_probes)]
                           if random_probes else grid_offsets)
                best_score: Optional[Tuple[Any, ...]] = None
                best_cands: List[float] = []
                for off in offsets:
                    cand = theta + sigma * off
                    if cand < h_next or cand > 60.0 - h_next:
                        continue
                    rc = analyze_beam(m_next, cand, h_next)
                    sc = score_candidate(policy, rc)
                    if best_score is None or sc > best_score:
                        best_score = sc
                        best_cands = [cand]
                    elif sc == best_score:
                        best_cands.append(cand)
                theta = rng.choice(best_cands)

    def summarize_digits(digits: List[int]) -> Dict[str, float]:
        if not digits:
            return {"khinchin": 0.0, "p_eq1": 0.0, "p_le2": 0.0, "p_ge5": 0.0}
        n = len(digits)
        return {"khinchin": math.exp(sum(math.log(a) for a in digits) / n),
                "p_eq1": sum(1 for a in digits if a == 1) / n,
                "p_le2": sum(1 for a in digits if a <= 2) / n,
                "p_ge5": sum(1 for a in digits if a >= 5) / n}

    s_all = summarize_digits(all_tail)
    s_deep = summarize_digits(deep_tail)
    n_max = len(max_a_per_walk)
    med_max = sorted(max_a_per_walk)[n_max // 2] if n_max else 0
    return {
        "policy": policy, "open_rate": oui_acc / steps_acc, "well_rate": well_acc / steps_acc,
        "mean_F": f_acc / steps_acc, "mean_max_deg": md_acc / steps_acc,
        "mean_cf_len": sum(cf_lens) / len(cf_lens), "mean_deep_len": sum(deep_lens) / len(deep_lens),
        "khinchin_all": s_all["khinchin"], "p_eq1_all": s_all["p_eq1"],
        "p_le2_all": s_all["p_le2"], "p_ge5_all": s_all["p_ge5"],
        "khinchin_deep": s_deep["khinchin"], "p_eq1_deep": s_deep["p_eq1"],
        "p_le2_deep": s_deep["p_le2"],
        "walks_all_max_le2": (sum(1 for m in max_a_per_walk if m <= 2) / n_max) if n_max else 0.0,
        "walks_all_max_le3": (sum(1 for m in max_a_per_walk if m <= 3) / n_max) if n_max else 0.0,
        "median_max_a": med_max,
        "mean_max_a": (sum(max_a_per_walk) / n_max) if n_max else 0.0,
        "samples": samples,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Exécute FAREY-ACTIVE-LAMP-v2.")
    parser.add_argument("--walks", type=int, default=150)
    parser.add_argument("--steps", type=int, default=22)
    parser.add_argument("--m0", type=int, default=200)
    parser.add_argument("--h0", type=float, default=15.0)
    parser.add_argument("--kappa", type=float, default=0.5)
    parser.add_argument("--probes", type=int, default=7)
    parser.add_argument("--random-probes", action="store_true")
    parser.add_argument("--json", type=str, default=None)
    args = parser.parse_args()
    t0 = time.time()
    fan_diag = run_fan_trap_diagnostic()
    policies = ("passive", "max_F", "cross_only", "F_over_deg_only",
                "cross_and_F_over_deg", "min_F_seeker")
    results = [run_policy_benchmark(pol, args.walks, args.steps, args.m0, args.h0,
                                    args.kappa, args.probes, args.random_probes, seed=42)
               for pol in policies]
    robust_rand = run_policy_benchmark("cross_and_F_over_deg", args.walks, args.steps, args.m0,
                                      args.h0, args.kappa, args.probes, True, seed=77)
    elapsed = time.time() - t0
    print(f"FAREY-ACTIVE-LAMP-v2 — {args.walks} lampes x {args.steps} LOD "
          f"(M_fin={args.m0 * 2**(args.steps-1):,}, h_fin={args.h0 / 2**(args.steps-1):.2e}°, "
          f"kappa={args.kappa}, probes={args.probes})")
    print("Euler vérifié pour les complexes construits. Préfixes communs calculés en double précision.")
    print("1. DIAGNOSTIC DU PIÈGE D’ÉVENTAIL AUTOUR DU CUSP 3/1")
    print(f"  {'theta':>7} {'dist/h':>7} | {'V':>3} {'F':>3} {'mDeg':>4} {'F/mDeg':>6} {'Cross':>5} {'Hub':>6}")
    for row in fan_diag:
        print(f"  {row['theta_deg']:6.2f}° {row['dist_in_h']:+6.2f}h | "
              f"{row['V']:3d} {row['F']:3d} {row['max_tri_deg']:4d} {row['F_over_deg']:6.2f} "
              f"{str(row['crossing']):>5} {row['hub']:>6}")
    print("2. COMPARAISON DES POLITIQUES ACTIVES")
    print(f"{'Politique':<22} | {'OUI%':>5} {'Puits':>5} {'<F>':>5} {'mDeg':>4} | "
          f"{'lenCF':>5} {'KhAll':>5} {'KhDp':>5} {'a=1%':>5} {'a<=2%':>5} {'a>=5%':>5} | "
          f"{'Max<=2':>6} {'MedMax':>6}")
    for r in results:
        print(f"{r['policy']:<22} | {100*r['open_rate']:5.1f} {100*r['well_rate']:5.2f} "
              f"{r['mean_F']:5.2f} {r['mean_max_deg']:4.2f} | "
              f"{r['mean_cf_len']:5.1f} {r['khinchin_all']:5.3f} {r['khinchin_deep']:5.3f} "
              f"{100*r['p_eq1_all']:5.1f} {100*r['p_le2_all']:5.1f} {100*r['p_ge5_all']:5.1f} | "
              f"{100*r['walks_all_max_le2']:5.1f}% {r['median_max_a']:6d}")
    print(f"[Contrôle sondes aléatoires] OUI={100*robust_rand['open_rate']:.1f}% | "
          f"lenCF={robust_rand['mean_cf_len']:.1f} | KhAll={robust_rand['khinchin_all']:.3f} | "
          f"a=1:{100*robust_rand['p_eq1_all']:.1f}% | a<=2:{100*robust_rand['p_le2_all']:.1f}% | "
          f"Max<=2:{100*robust_rand['walks_all_max_le2']:.1f}%")
    print("3. EXEMPLES DE FRACTIONS CONTINUES (6 PREMIERS DÉPARTS)")
    for r in results:
        if r["policy"] in ("passive", "max_F", "cross_and_F_over_deg"):
            print(f"[{r['policy']}]")
            for s in r["samples"]:
                print(f"    theta={s['theta_deg']:9.5f}°  certCF={s['cert_cf']}")
    print(f"Temps d'exécution total : {elapsed:.2f} s")
    if args.json:
        payload = {"protocol": "FAREY-ACTIVE-LAMP-v2", "params": vars(args),
                   "fan_trap_diagnostic": fan_diag, "policies": results,
                   "random_probes_control": robust_rand, "elapsed_seconds": elapsed}
        with open(args.json, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        print(f"Certificat JSON écrit dans : {args.json}")


if __name__ == "__main__":
    main()

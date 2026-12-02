#!/usr/bin/env python3
"""
FAREY-WANDERING-LAMP-v1 — Protocole de la lampe errante à faisceau LOD.
Zéro dépendance externe (Python 3.9+ bibliothèque standard uniquement).

Modèle :
  Une lampe se promène aléatoirement sur le bord [0°, 60°] du pavage de Farey
  tandis que son LOD augmente (M_t = M_0 * 2^t) et son faisceau rétrécit sur
  la ligne critique (h_t = h_0 * 2^-t, budget h_t * M_t = const).
  Mise à jour : theta_{t+1} = reflect(theta_t + sigma_t * xi_t), xi_t ~ U[-1, 1].

Trois bancs exacts exécutés :
  1. Balayage du rapport hyperbolique kappa = sigma_t / h_t (à alpha = 1) :
     mesure du clignotement (taux OUI, taux de bascule, AC1), des passages sur
     les puits rationnels (V <= 1, F = 0) et de la perte de mémoire.
  2. Balayage de l'exposant d'échelle alpha (sigma_t = 0.5 * h_0 * 2^(-alpha * t)) :
     isole les deux seuils critiques exacts :
       - alpha_c = 1   (mémoire du faisceau : sigma_t ~ h_t ~ 2^-t)
       - alpha_p = 1/2 (évasion des ombres de cusps : sigma_t ~ Delta_ombre ~ 2^(-t/2))
  3. Test d'évasion d'un puits rationnel profond (départ piégé sur 4/1 à t = 8,
     ombre ~ 2.1 * h_8) en fonction de kappa.

Usage :
  python3 farey_wandering_lamp_v1.py
  python3 farey_wandering_lamp_v1.py --walks 200 --steps 16 --json certificat_lamp_v1.json
"""

import argparse
import json
import math
import random
import time
from typing import Any, Dict, List, Optional, Set, Tuple

Vertex = Tuple[int, int]
Edge = Tuple[Vertex, Vertex]
Triangle = Tuple[Vertex, Vertex, Vertex]


# ---------------------------------------------------------------------------
# 1. Géométrie exacte du secteur de Farey [0°, 60°]
# ---------------------------------------------------------------------------

def eisenstein_norm(p: int, q: int) -> int:
    return p * p - p * q + q * q


def theta_deg(p: int, q: int) -> float:
    u = p - 0.5 * q
    v = (math.sqrt(3.0) / 2.0) * q
    return math.degrees(2.0 * math.atan2(v, u))


def canon_edge(a: Vertex, b: Vertex) -> Edge:
    return (a, b) if a < b else (b, a)


def reflect(x: float, lo: float, hi: float) -> float:
    """Réflexion miroir exacte dans [lo, hi] (compatible symétrie D3 du pavage)."""
    span = hi - lo
    if span <= 0.0:
        return 0.5 * (lo + hi)
    y = (x - lo) % (2.0 * span)
    if y > span:
        y = 2.0 * span - y
    return lo + y


def analyze_beam(
    m_max: int,
    center_deg: float,
    h_deg: float,
    eps: float = 1e-11,
) -> Dict[str, Any]:
    """
    Évalue exactement la sous-triangulation de Farey éclairée par le faisceau
    [center_deg - h_deg, center_deg + h_deg] au LOD m_max.
    Contrôle Euler V - E + F = 1 (ou 0 si V = 0) et détecte :
      - la traversée Gauche -> Droite (A -> B par arêtes partagées),
      - les puits rationnels (cusp_core : V=1, F=0 ; cusp_shadow : V=0, F=0).
    """
    lo = center_deg - h_deg
    hi = center_deg + h_deg
    v_in: Set[Vertex] = set()
    e_in: Set[Edge] = set()
    t_in: List[Triangle] = []

    a0: Vertex = (1, 0)
    b0: Vertex = (2, 1)
    ta0, tb0 = 0.0, 60.0
    if lo - eps <= ta0 <= hi + eps:
        v_in.add(a0)
    if lo - eps <= tb0 <= hi + eps:
        v_in.add(b0)
    if a0 in v_in and b0 in v_in:
        e_in.add(canon_edge(a0, b0))

    stack: List[Tuple[Vertex, Vertex, float, float]] = [(a0, b0, ta0, tb0)]
    while stack:
        a, b, ta, tb = stack.pop()
        if tb < lo - eps or ta > hi + eps:
            continue
        m: Vertex = (a[0] + b[0], a[1] + b[1])
        if eisenstein_norm(*m) <= m_max:
            tm = theta_deg(*m)
            m_in = lo - eps <= tm <= hi + eps
            a_in = lo - eps <= ta <= hi + eps
            b_in = lo - eps <= tb <= hi + eps
            if m_in:
                v_in.add(m)
                if a_in:
                    e_in.add(canon_edge(a, m))
                if b_in:
                    e_in.add(canon_edge(m, b))
                if a_in and b_in:
                    t_in.append((a, m, b))
            stack.append((a, m, ta, tm))
            stack.append((m, b, tm, tb))

    v_cnt, e_cnt, f_cnt = len(v_in), len(e_in), len(t_in)
    chi = v_cnt - e_cnt + f_cnt
    expected_chi = 1 if v_cnt > 0 else 0
    assert chi == expected_chi, f"Euler violé : V={v_cnt}, E={e_cnt}, F={f_cnt}, chi={chi}"

    cls: List[str] = []
    for tri in t_in:
        angs = [theta_deg(*v) for v in tri]
        if max(angs) <= center_deg + eps:
            cls.append("L")
        elif min(angs) >= center_deg - eps:
            cls.append("R")
        else:
            cls.append("C")

    e2c: Dict[Edge, List[int]] = {}
    for i, (a, b, c) in enumerate(t_in):
        for e in (canon_edge(a, b), canon_edge(b, c), canon_edge(a, c)):
            e2c.setdefault(e, []).append(i)

    shared = sum(1 for cl in e2c.values() if len(cl) == 2)

    crossing = False
    l_starts = [i for i, c in enumerate(cls) if c == "L"]
    r_set = {i for i, c in enumerate(cls) if c == "R"}
    if l_starts and r_set:
        adj: List[List[int]] = [[] for _ in range(f_cnt)]
        for cl in e2c.values():
            if len(cl) == 2:
                adj[cl[0]].append(cl[1])
                adj[cl[1]].append(cl[0])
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

    well_type = "none"
    cusp: Optional[Vertex] = None
    if f_cnt == 0:
        if v_cnt == 1:
            well_type = "cusp_core"
            cusp = next(iter(v_in))
        elif v_cnt == 0:
            well_type = "cusp_shadow"
        else:
            well_type = "orphan_chain"

    return {
        "V": v_cnt,
        "E": e_cnt,
        "F": f_cnt,
        "shared": shared,
        "crossing": crossing,
        "well_type": well_type,
        "cusp": cusp,
    }


def pearson_corr(pairs: List[Tuple[float, float]]) -> float:
    n = len(pairs)
    if n < 2:
        return 0.0
    mx = sum(a for a, _ in pairs) / n
    my = sum(b for _, b in pairs) / n
    vx = sum((a - mx) ** 2 for a, _ in pairs) / n
    vy = sum((b - my) ** 2 for _, b in pairs) / n
    if vx <= 0.0 or vy <= 0.0:
        return 0.0
    cov = sum((a - mx) * (b - my) for a, b in pairs) / n
    return cov / math.sqrt(vx * vy)


# ---------------------------------------------------------------------------
# 2. Bancs 1 & 2 : Ensemble de lampes errantes (balayage kappa et alpha)
# ---------------------------------------------------------------------------

def run_lamp_ensemble(
    n_walks: int,
    t_steps: int,
    m0: int,
    h0: float,
    mode: str,
    param: float,
    seed: int = 42,
) -> Dict[str, Any]:
    rng = random.Random(seed)
    total_steps = 0
    crossings = 0
    flips = 0
    sum_v = 0
    sum_f = 0
    well_core = 0
    well_shadow = 0
    well_stay = 0
    well_opp = 0
    overlap_sum = 0.0
    c_pairs: List[Tuple[float, float]] = []
    v_pairs: List[Tuple[float, float]] = []
    cusp_hits: Dict[str, int] = {}

    for _ in range(n_walks):
        theta = rng.uniform(h0, 60.0 - h0)
        prev_cross: Optional[int] = None
        prev_v: Optional[int] = None
        prev_well = False
        prev_interval: Optional[Tuple[float, float]] = None

        for t in range(t_steps):
            m_t = m0 * (2 ** t)
            h_t = h0 / (2 ** t)
            theta = reflect(theta, h_t, 60.0 - h_t)
            r = analyze_beam(m_t, theta, h_t)

            c_bit = 1 if r["crossing"] else 0
            in_well = (r["F"] == 0 and r["V"] <= 1)

            total_steps += 1
            crossings += c_bit
            sum_v += r["V"]
            sum_f += r["F"]
            if r["well_type"] == "cusp_core":
                well_core += 1
                if r["cusp"] is not None:
                    k_cusp = f"{r['cusp'][0]}/{r['cusp'][1]}(N={eisenstein_norm(*r['cusp'])})"
                    cusp_hits[k_cusp] = cusp_hits.get(k_cusp, 0) + 1
            elif r["well_type"] == "cusp_shadow":
                well_shadow += 1

            cur_interval = (theta - h_t, theta + h_t)
            if prev_cross is not None and prev_v is not None and prev_interval is not None:
                if c_bit != prev_cross:
                    flips += 1
                c_pairs.append((float(prev_cross), float(c_bit)))
                v_pairs.append((float(prev_v), float(r["V"])))
                ov = max(
                    0.0,
                    min(prev_interval[1], cur_interval[1]) - max(prev_interval[0], cur_interval[0]),
                )
                overlap_sum += ov / (2.0 * h_t)
                if prev_well:
                    well_opp += 1
                    if in_well:
                        well_stay += 1

            prev_cross = c_bit
            prev_v = r["V"]
            prev_well = in_well
            prev_interval = cur_interval

            if mode == "kappa":
                sigma_t = param * h_t
            elif mode == "alpha":
                sigma_t = (0.5 * h0) * (2.0 ** (-param * t))
            else:
                raise ValueError(f"Mode inconnu : {mode}")

            xi = rng.uniform(-1.0, 1.0)
            theta = theta + sigma_t * xi

    top_cusps = sorted(cusp_hits.items(), key=lambda kv: kv[1], reverse=True)[:5]
    n_trans = n_walks * (t_steps - 1)
    return {
        "param": param,
        "open_rate": crossings / total_steps,
        "flip_rate": flips / n_trans,
        "mean_V": sum_v / total_steps,
        "mean_F": sum_f / total_steps,
        "beam_overlap": overlap_sum / n_trans,
        "well_rate": (well_core + well_shadow) / total_steps,
        "well_core_rate": well_core / total_steps,
        "well_shadow_rate": well_shadow / total_steps,
        "well_persist": (well_stay / well_opp) if well_opp > 0 else 0.0,
        "ac1_cross": pearson_corr(c_pairs),
        "ac1_V": pearson_corr(v_pairs),
        "top_cusps": top_cusps,
    }


# ---------------------------------------------------------------------------
# 3. Banc 3 : Évasion d'un puits rationnel profond (4/1 à t = 8)
# ---------------------------------------------------------------------------

def run_well_escape_test(
    n_walks: int,
    m0: int,
    h0: float,
    t_start: int = 8,
    dt_max: int = 10,
    kappas: Tuple[float, ...] = (0.0, 0.25, 0.50, 1.0, 1.5, 2.0, 3.0, 5.0),
    seed: int = 123,
) -> List[Dict[str, Any]]:
    tc_41 = theta_deg(4, 1)
    rows: List[Dict[str, Any]] = []

    for kappa in kappas:
        rng = random.Random(seed)
        escaped = 0
        esc_steps: List[int] = []
        fin_well = 0
        fin_v_sum = 0

        for _ in range(n_walks):
            th = tc_41
            did_esc = False
            for dt in range(1, dt_max + 1):
                t = t_start + dt
                h_prev = h0 / (2 ** (t - 1))
                h_t = h0 / (2 ** t)
                m_t = m0 * (2 ** t)
                xi = rng.uniform(-1.0, 1.0)
                th = reflect(th + kappa * h_prev * xi, h_t, 60.0 - h_t)
                r = analyze_beam(m_t, th, h_t)
                if (not did_esc) and r["F"] > 0:
                    did_esc = True
                    esc_steps.append(dt)
                if dt == dt_max:
                    if r["F"] == 0 and r["V"] <= 1:
                        fin_well += 1
                    fin_v_sum += r["V"]
            if did_esc:
                escaped += 1

        rows.append({
            "kappa": kappa,
            "escape_rate": escaped / n_walks,
            "mean_escape_step": (sum(esc_steps) / len(esc_steps)) if esc_steps else None,
            "final_well_rate": fin_well / n_walks,
            "final_mean_V": fin_v_sum / n_walks,
        })
    return rows


# ---------------------------------------------------------------------------
# 4. Affichage et exécution
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description="Exécute FAREY-WANDERING-LAMP-v1.")
    parser.add_argument("--walks", type=int, default=200, help="Trajectoires par réglage (défaut: 200).")
    parser.add_argument("--steps", type=int, default=16, help="Pas LOD t=0..T-1 (défaut: 16).")
    parser.add_argument("--m0", type=int, default=200, help="Norme initiale M0 (défaut: 200).")
    parser.add_argument("--h0", type=float, default=15.0, help="Demi-ouverture initiale en degrés (défaut: 15.0).")
    parser.add_argument("--json", type=str, default=None, help="Export JSON optionnel.")
    args = parser.parse_args()

    t0 = time.time()
    sep = "=" * 98

    kappas = (0.0, 0.25, 0.50, 0.75, 1.0, 1.5, 2.5, 5.0)
    alphas = (0.0, 0.25, 0.50, 0.75, 1.0, 1.25, 1.50, 2.0)

    res_kappa = [
        run_lamp_ensemble(args.walks, args.steps, args.m0, args.h0, "kappa", k, seed=42)
        for k in kappas
    ]
    res_alpha = [
        run_lamp_ensemble(args.walks, args.steps, args.m0, args.h0, "alpha", a, seed=42)
        for a in alphas
    ]
    res_escape = run_well_escape_test(args.walks, args.m0, args.h0)
    elapsed = time.time() - t0

    print(sep)
    print(
        f"FAREY-WANDERING-LAMP-v1 — {args.walks} lampes x {args.steps} LOD "
        f"(M0={args.m0}, h0={args.h0}°, budget h*M={args.m0 * math.radians(args.h0):.2f})"
    )
    print("Auto-audit Euler (V - E + F = 1 ou 0) vérifié sur 100 % des états.")
    print(sep)

    print("\n1. RAPPORT HYPERBOLIQUE kappa = sigma_t / h_t (à alpha = 1, pas uniforme xi ~ U[-1, 1])")
    print(
        f"{'kappa':>6} | {'OUI%':>6} {'Flip%':>6} {'<V>':>6} {'<F>':>6} {'Recouv':>7} | "
        f"{'Puits%':>7} {'Core%':>6} {'Shad%':>6} {'Pers.%':>7} | {'AC1(c)':>7} {'AC1(V)':>7}"
    )
    for r in res_kappa:
        print(
            f"{r['param']:6.2f} | {100*r['open_rate']:5.1f}% {100*r['flip_rate']:5.1f}% "
            f"{r['mean_V']:6.2f} {r['mean_F']:6.2f} {100*r['beam_overlap']:6.1f}% | "
            f"{100*r['well_rate']:6.2f}% {100*r['well_core_rate']:5.2f}% {100*r['well_shadow_rate']:5.2f}% "
            f"{100*r['well_persist']:6.1f}% | {r['ac1_cross']:+7.3f} {r['ac1_V']:+7.3f}"
        )

    print("\n2. EXPOSANT D'ÉCHELLE alpha (sigma_t = 0.5 * h0 * 2^(-alpha * t) contre h_t = h0 * 2^(-t))")
    print(
        f"{'alpha':>6} | {'OUI%':>6} {'Flip%':>6} {'<V>':>6} {'<F>':>6} {'Recouv':>7} | "
        f"{'Puits%':>7} {'Pers.%':>7} | {'AC1(c)':>7} {'AC1(V)':>7}"
    )
    for r in res_alpha:
        print(
            f"{r['param']:6.2f} | {100*r['open_rate']:5.1f}% {100*r['flip_rate']:5.1f}% "
            f"{r['mean_V']:6.2f} {r['mean_F']:6.2f} {100*r['beam_overlap']:6.1f}% | "
            f"{100*r['well_rate']:6.2f}% {100*r['well_persist']:6.1f}% | "
            f"{r['ac1_cross']:+7.3f} {r['ac1_V']:+7.3f}"
        )

    print("\n3. ÉVASION D'UN PUITS RATIONNEL PROFOND (4/1 à t=8, h8=0.0586°, ombre≈0.122°≈2.1*h8, 10 pas)")
    print(f"{'kappa':>6} | {'Évadés%':>8} {'Pas moy évasion':>16} {'FinPuits%':>10} {'<V>_fin':>8}")
    for r in res_escape:
        esc_str = f"{r['mean_escape_step']:16.2f}" if r["mean_escape_step"] is not None else f"{'inf':>16}"
        print(
            f"{r['kappa']:6.2f} | {100*r['escape_rate']:7.1f}% {esc_str} "
            f"{100*r['final_well_rate']:9.1f}% {r['final_mean_V']:8.2f}"
        )

    print(f"\nTemps d'exécution total : {elapsed:.2f} s")
    print(sep)

    if args.json:
        payload = {
            "protocol": "FAREY-WANDERING-LAMP-v1",
            "params": {"walks": args.walks, "steps": args.steps, "m0": args.m0, "h0": args.h0},
            "kappa_scan": res_kappa,
            "alpha_scan": res_alpha,
            "well_escape": res_escape,
            "elapsed_seconds": elapsed,
        }
        with open(args.json, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        print(f"Certificat JSON écrit dans : {args.json}")


if __name__ == "__main__":
    main()

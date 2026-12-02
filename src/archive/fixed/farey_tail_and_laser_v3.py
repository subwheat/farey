#!/usr/bin/env python3
"""FAREY-TAIL-AND-LASER-v3. Rejeu du banc, bibliothèque standard.

Protocole des deux tableaux (40 départs pour la queue, 30 pour les lasers) :
python3 farey_tail_and_laser_v3.py --walks 30 --tail-walks 40 --steps 36 --json certificat_laser_v3.json --audit-json audit_v3_observations.json

Le paramètre --walks seul fixe l'effectif des deux bancs comme dans le script
initial. Les calculs d'angle utilisent Decimal à 60 chiffres. Les pentes
converties sont tronquées à 45 décimales pour les comparaisons entières.
Les coûts normalisés et les scores du laser utilisent des flottants.
"""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal, getcontext
from functools import lru_cache
import json
import math
import random
import time

getcontext().prec = 60
SQRT3_D = Decimal(3).sqrt()
PI_D = Decimal("3.141592653589793238462643383279502884197169399375105820974944")
SCALE = 10**45


def tan_dec(a):
    s, c = Decimal(0), Decimal(1)
    ts, tc = a, Decimal(1)
    a2 = a*a
    for i in range(1,35):
        s += ts
        ts = -ts*a2/Decimal((2*i)*(2*i+1))
        tc = -tc*a2/Decimal((2*i-1)*(2*i))
        c += tc
        if abs(ts) < Decimal("1e-55") and abs(tc) < Decimal("1e-55"):
            break
    return s/c


def atan_dec(x):
    if x == 0:
        return Decimal(0)
    if x > 1:
        return PI_D/Decimal(2)-atan_dec(Decimal(1)/x)
    k = 0
    while x > Decimal("0.08"):
        x = x/(Decimal(1)+(Decimal(1)+x*x).sqrt())
        k += 1
    s, x2, term = x, x*x, x
    for i in range(1,32):
        term = -term*x2
        add = term/Decimal(2*i+1)
        s += add
        if abs(add) < Decimal("1e-50"):
            break
    return s*(Decimal(2)**k)


@lru_cache(maxsize=50000)
def slope_from_theta_rad(th_rad):
    return Decimal("0.5")+(SQRT3_D/Decimal(2))/tan_dec(th_rad/Decimal(2))


@lru_cache(maxsize=50000)
def theta_rad_exact(p,q):
    if q == 0:
        return Decimal(0)
    return Decimal(2)*atan_dec((SQRT3_D*Decimal(q)/Decimal(2))/(Decimal(p)-Decimal(q)/Decimal(2)))


def certified_cf_exact(lo_rad,hi_rad,max_terms=65):
    x_lo, x_hi = slope_from_theta_rad(hi_rad), slope_from_theta_rad(lo_rad)
    cf = []
    for _ in range(max_terms):
        a_lo, a_hi = int(x_lo), int(x_hi)
        if a_lo != a_hi:
            break
        cf.append(a_lo)
        r_lo, r_hi = x_lo-Decimal(a_lo), x_hi-Decimal(a_hi)
        if r_lo <= Decimal("1e-50") or r_hi <= Decimal("1e-50"):
            break
        x_lo, x_hi = Decimal(1)/r_hi, Decimal(1)/r_lo
    return cf


def analyze_beam_exact(m_max, center_rad, h_rad):
    """Construit le complexe induit et contrôle Euler avant la traversée duale."""
    x_lo = int(slope_from_theta_rad(center_rad+h_rad)*SCALE)
    x_mid = int(slope_from_theta_rad(center_rad)*SCALE)
    x_hi = int(slope_from_theta_rad(center_rad-h_rad)*SCALE)
    vertices, edges, triangles = set(), set(), []

    def status(p,q):
        if q == 0:
            return False, 0
        sp = p*SCALE
        return x_lo*q <= sp <= x_hi*q, 0 if sp >= x_mid*q else 2

    def edge(u,v):
        return (u,v) if u < v else (v,u)

    a0, b0 = (1,0), (2,1)
    a0_in, a0_s = status(*a0)
    b0_in, b0_s = status(*b0)
    if a0_in:
        vertices.add(a0)
    if b0_in:
        vertices.add(b0)
    if a0_in and b0_in:
        edges.add((a0,b0))
    stack = [(a0,b0,a0_in,b0_in,a0_s,b0_s)]
    while stack:
        a,b,a_in,b_in,a_s,b_s = stack.pop()
        if a[1] > 0 and a[0]*SCALE < x_lo*a[1]:
            continue
        if b[1] > 0 and b[0]*SCALE > x_hi*b[1]:
            continue
        mp,mq = a[0]+b[0], a[1]+b[1]
        if mp*mp-mp*mq+mq*mq <= m_max:
            m = (mp,mq)
            m_in,m_s = status(mp,mq)
            if m_in:
                vertices.add(m)
                if a_in:
                    edges.add(edge(a,m))
                if b_in:
                    edges.add(edge(m,b))
                if a_in and b_in:
                    triangles.append((a,m,b,a_s,m_s,b_s))
            stack.append((a,m,a_in,m_in,a_s,m_s))
            stack.append((m,b,m_in,b_in,m_s,b_s))
    v_cnt, e_cnt, f_cnt = len(vertices),len(edges),len(triangles)
    assert v_cnt-e_cnt+f_cnt == (1 if v_cnt else 0), "Euler violé."
    deg = Counter()
    e2c = defaultdict(list)
    cls = []
    for i,(a,m,b,a_s,m_s,b_s) in enumerate(triangles):
        deg.update((a,m,b))
        cls.append(0 if b_s == 0 else (2 if a_s == 2 else 1))
        for u,v in ((a,m),(m,b),(a,b)):
            e2c[edge(u,v)].append(i)
    adj = [[] for _ in triangles]
    shared = 0
    for cl in e2c.values():
        if len(cl) == 2:
            i,j = cl
            adj[i].append(j)
            adj[j].append(i)
            shared += 1
    st = [i for i,c in enumerate(cls) if c == 0]
    vis = set(st)
    right = {i for i,c in enumerate(cls) if c == 2}
    crossing = False
    while st and right:
        cur = st.pop()
        if cur in right:
            crossing = True
            break
        for nxt in adj[cur]:
            if nxt not in vis:
                vis.add(nxt)
                st.append(nxt)
    return v_cnt,e_cnt,f_cnt,shared,crossing,max(deg.values(),default=0)


@lru_cache(maxsize=50000)
def exact_h_min_crossing(m_max,center_rad):
    """Dernières branches pures éligibles, à gauche et à droite."""
    x_c = int(slope_from_theta_rad(center_rad)*SCALE)
    a,b = (1,0),(2,1)
    last_l = last_r = None
    index = 0
    while True:
        mp,mq = a[0]+b[0], a[1]+b[1]
        if mp*mp-mp*mq+mq*mq > m_max:
            break
        m = (mp,mq)
        if mp*SCALE > x_c*mq:
            cp,cq = a[0]+mp,a[1]+mq
            if cp*cp-cp*cq+cq*cq <= m_max:
                last_l = (index,a,b)
            a = m
        else:
            cp,cq = mp+b[0],mq+b[1]
            if cp*cp-cp*cq+cq*cq <= m_max:
                last_r = (index,a,b)
            b = m
        index += 1
    if last_l is None or last_r is None:
        return None, float("inf")
    _,a_r,b_r = min(last_l,last_r)
    h = max(center_rad-theta_rad_exact(*a_r), theta_rad_exact(*b_r)-center_rad)
    return h,float(h*Decimal(m_max)/SQRT3_D)


def self_audit_h_min():
    rng = random.Random(99)
    checked = 0
    for _ in range(15):
        th = Decimal(str(rng.uniform(15.0,45.0)))*PI_D/Decimal(180)
        hmin,_ = exact_h_min_crossing(8000,th)
        if hmin is not None and hmin < min(th,PI_D/Decimal(3)-th)*Decimal("0.99"):
            cr_lo = analyze_beam_exact(8000,th,hmin*Decimal("0.9999"))[4]
            cr_hi = analyze_beam_exact(8000,th,hmin*Decimal("1.0001"))[4]
            assert (not cr_lo) and cr_hi
            checked += 1
    return checked


def run_tail_depth_profile(n_walks=30,t_steps=38,m0=200,seed=42,observations=None):
    rng = random.Random(seed)
    h0_rad = PI_D/Decimal(12)
    offsets = [Decimal(-1)+Decimal(2*j)/Decimal(6) for j in range(7)]
    cfs = []
    oui = tot = 0
    for _ in range(n_walks):
        initial = rng.uniform(15.0,45.0)
        th = Decimal(str(initial))*PI_D/Decimal(180)
        bits = []
        for t in range(t_steps):
            m_t = m0*(2**t)
            h_t = h0_rad/(Decimal(2)**t)
            cr = analyze_beam_exact(m_t,th,h_t)[4]
            bits.append(int(cr))
            tot += 1
            oui += cr
            if t == t_steps-1:
                cf = certified_cf_exact(th-h_t,th+h_t)
                cfs.append(cf)
                if observations is not None:
                    observations.append({"start_deg":initial,"bounds_rad":[str(th-h_t),str(th+h_t)],"cf":cf,"bits":bits})
                break
            m_next = m0*(2**(t+1))
            h_next = h0_rad/(Decimal(2)**(t+1))
            sigma = Decimal("0.5")*h_t
            best_sc, best_cands = None, []
            for off in offsets:
                cand = th+sigma*off
                if cand <= h_next or cand >= PI_D/Decimal(3)-h_next:
                    continue
                _,_,fc,_,crc,mdc = analyze_beam_exact(m_next,cand,h_next)
                sc = (1 if crc else 0, round(fc/mdc,6) if mdc > 0 else 0.0, fc)
                if best_sc is None or sc > best_sc:
                    best_sc, best_cands = sc, [cand]
                elif sc == best_sc:
                    best_cands.append(cand)
            th = rng.choice(best_cands)
    bins_out = []
    for lo_n, hi_n in ((1,5),(6,10),(11,15),(16,20)):
        digs = [c[n] for c in cfs for n in range(lo_n,min(hi_n+1,len(c)))]
        if digs:
            nd = len(digs)
            bins_out.append({"range":f"n={lo_n}..{hi_n}","N":nd,
                "p1":sum(a == 1 for a in digs)/nd, "p2":sum(a == 2 for a in digs)/nd,
                "p3p":sum(a >= 3 for a in digs)/nd,"kh":math.exp(sum(math.log(a) for a in digs)/nd)})
    return {"open_rate":oui/tot,"mean_cf_len":sum(len(c)-1 for c in cfs)/len(cfs),
            "bins":bins_out,"samples":cfs[:4]}


def run_laser_mode(label,mode,n_walks=30,t_steps=36,m0=200,k_probes=9,seed=42,observations=None):
    rng = random.Random(seed)
    h0_rad = PI_D/Decimal(12)
    offsets = [Decimal(-1)+Decimal(2*j)/Decimal(k_probes-1) for j in range(k_probes)]
    c_gold = Decimal(30)*SQRT3_D
    cfs, ceff_deep, peaks = [], [], []
    for _ in range(n_walks):
        initial = rng.uniform(15.0,45.0)
        th = Decimal(str(initial))*PI_D/Decimal(180)
        w_ceffs, centers = [], []
        for t in range(t_steps):
            m_t = m0*(2**t)
            h_t = h0_rad/(Decimal(2)**t)
            _,ceff = exact_h_min_crossing(m_t,th)
            w_ceffs.append(ceff)
            if observations is not None:
                centers.append(str(th))
            if t >= t_steps//3:
                ceff_deep.append(ceff)
            if t == t_steps-1:
                cf = certified_cf_exact(th-h_t,th+h_t)
                cfs.append(cf)
                peaks.append(max(w_ceffs[t_steps//3:]))
                if observations is not None:
                    observations.append({"start_deg":initial,"centers_rad":centers,
                       "costs":[v if math.isfinite(v) else None for v in w_ceffs],
                       "bounds_rad":[str(th-h_t),str(th+h_t)],"cf":cf})
                break
            h_next = h0_rad/(Decimal(2)**(t+1))
            sigma = Decimal("0.5")*h_t
            if mode == "passive":
                th = max(h_next,min(PI_D/Decimal(3)-h_next,th+sigma*Decimal(str(rng.uniform(-1.0,1.0)))))
                continue
            best_sc, best_cands = None,[]
            for off in offsets:
                cand = th+sigma*off
                if cand <= h_next or cand >= PI_D/Decimal(3)-h_next:
                    continue
                c1 = exact_h_min_crossing(m0*(2**(t+1)),cand)[1]
                if mode == "myopic":
                    sc = (-c1,)
                else:
                    c2 = exact_h_min_crossing(m0*(2**(t+2)),cand)[1]
                    c3 = exact_h_min_crossing(m0*(2**(t+3)),cand)[1]
                    c_max3 = max(c1,c2,c3)
                    if mode == "minimax3":
                        sc = (-c_max3, -(c1+c2+c3)/3.0)
                    elif mode == "hybrid_gold":
                        under = 1 if c_max3 <= 40.5 else 0
                        m1 = m0*(2**(t+1))
                        _,_,fc,_,crc,mdc = analyze_beam_exact(m1,cand,c_gold/Decimal(m1))
                        ratio = round(fc/mdc,6) if mdc > 0 else 0.0
                        sc = (under,1 if crc else 0,ratio,-c_max3)
                    else:
                        raise ValueError(mode)
                if best_sc is None or sc > best_sc:
                    best_sc, best_cands = sc,[cand]
                elif sc == best_sc:
                    best_cands.append(cand)
            th = rng.choice(best_cands)
    deep_digs = [a for c in cfs for a in c[4:]]
    nd = len(deep_digs)
    ceff_s = sorted(ceff_deep)
    peaks_s = sorted(peaks)
    return {"label":label,"mean_cf_len":sum(len(c)-1 for c in cfs)/len(cfs),
            "kh":math.exp(sum(math.log(a) for a in deep_digs)/nd) if nd else 0.0,
            "p1":sum(a == 1 for a in deep_digs)/nd if nd else 0.0,
            "p2":sum(a == 2 for a in deep_digs)/nd if nd else 0.0,
            "p3p":sum(a >= 3 for a in deep_digs)/nd if nd else 0.0,
            "c_med_s3":ceff_s[len(ceff_s)//2],"c_p95_s3":ceff_s[int(0.95*len(ceff_s))],
            "peak_med_s3":peaks_s[len(peaks_s)//2],"oui_at_30s3":sum(v <= 30 for v in ceff_deep)/len(ceff_deep),
            "oui_at_40p5s3":sum(v <= 40.5 for v in ceff_deep)/len(ceff_deep),"samples":cfs[:4]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--walks",type=int,default=30)
    parser.add_argument("--tail-walks",type=int,default=None)
    parser.add_argument("--steps",type=int,default=36)
    parser.add_argument("--json")
    parser.add_argument("--audit-json", help="Sauver aussi les centres, coûts par niveau, fenêtres finales et chiffres.")
    args = parser.parse_args()
    if min(args.walks, args.tail_walks if args.tail_walks is not None else args.walks, args.steps) < 1:
        parser.error("Les effectifs et le nombre de niveaux doivent être positifs.")
    t0 = time.time()
    checked = self_audit_h_min()
    laser_records = {}
    tail_records = []
    tail_walks = args.walks if args.tail_walks is None else args.tail_walks
    tail = run_tail_depth_profile(n_walks=tail_walks,t_steps=38,observations=tail_records)
    print(f"Audit simple à M=8000 : {checked}/15 centres inclus, tous passent.")
    print(f"Queue : {tail_walks} × 38, OUI {tail['open_rate']:.3%}, longueur {tail['mean_cf_len']:.3f}.")
    for b in tail["bins"]:
        print(b,flush=True)
    lasers = []
    for label,mode in (("Lampe passive","passive"),("Laser Myope (1-pas)","myopic"),
                       ("Laser Minimax-3 √3","minimax3"),("Laser Hybride √3+Hub","hybrid_gold")):
        laser_records[mode] = []
        r = run_laser_mode(label,mode,n_walks=args.walks,t_steps=args.steps,observations=laser_records[mode])
        lasers.append(r)
        print(label,{k:v for k,v in r.items() if k not in ("label","samples")},flush=True)
    elapsed = time.time()-t0
    if args.json:
        with open(args.json,"w",encoding="utf-8") as f:
            json.dump({"tail_profile":tail,"lasers":lasers,"elapsed":elapsed},f,indent=2,ensure_ascii=False)
    if args.audit_json:
        with open(args.audit_json,"w",encoding="utf-8") as f:
            json.dump({"m0":200,"tail_steps":38,"laser_steps":args.steps,"tail_seed":42,"laser_seed":42,
                       "tail_walks":tail_walks,"laser_walks":args.walks,"hmin_checks":{"drawn":15,"checked":checked},
                       "tail":tail_records,"laser":laser_records},f,separators=(",",":"),ensure_ascii=False,allow_nan=False)


if __name__ == "__main__":
    main()

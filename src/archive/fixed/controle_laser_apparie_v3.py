#!/usr/bin/env python3
"""Comparaison appariée des horizons 1, 2, 3 et de l'hybride.

Python 3.9+, bibliothèque standard. Placer farey_tail_and_laser_v3.py à côté
de ce script. Les angles et mises à jour suivent les conventions numériques de
ce module. La comparaison par blocs donne le même encadrement sur sa pente
entière tronquée. Le nombre d'itérations par blocs est O(log M), en comptant
chaque division et racine carrée entière comme une opération.

Usage : python3 controle_laser_apparie_v3.py --json controle_laser_apparie_v3.json
"""
import argparse
from decimal import Decimal
from functools import lru_cache
import json
import math
import random

import farey_tail_and_laser_v3 as ref


def add_multiple(v, k, w):
    return v[0] + k*w[0], v[1] + k*w[1]


def norm(v):
    p, q = v
    return p*p - p*q + q*q


def last_admissible(v, w, M):
    """Dernier j ≥ 0 tel que N(v+jw)≤M ou −1 si l'origine est exclue."""
    nv = norm(v)
    if nv > M:
        return -1
    nw = norm(w)
    p, q = v
    s, t = w
    cross = 2*p*s + 2*q*t - p*t - q*s
    return (math.isqrt(cross*cross + 4*nw*(M-nv)) - cross) // (2*nw)


def bracket_blocks(M, slope):
    """Renvoie le dernier encadrement permettant les deux branches pures."""
    a, b = (1, 0), (2, 1)
    left, right = ref.SCALE, slope-2*ref.SCALE
    if right <= 0:
        raise ValueError("Le centre doit être strictement intérieur au secteur.")
    last, total = [None, None], 0
    while True:
        is_left = left > right
        v, w = (a,b) if is_left else (b,a)
        n = last_admissible(v, w, M)
        # La chaîne de référence classe une égalité à droite.
        if is_left and right:
            n = min(n, (left-1)//right)
        elif not is_left:
            n = min(n, right//left)
        if n < 1:
            break
        two_v = (2*v[0], 2*v[1])
        j = min(n, (last_admissible(two_v, w, M)+1)//2)
        if j >= 1:
            old = add_multiple(v, j-1, w)
            pair = (old,w) if is_left else (w,old)
            last[0 if is_left else 1] = total+j, pair
        total += n
        new = add_multiple(v,n,w)
        if is_left:
            a, left = new, left-n*right
        else:
            b, right = new, right-n*left
    if any(entry is None for entry in last):
        return None
    return min(last, key=lambda item:item[0])[1]


angle = lru_cache(maxsize=30000)(ref.theta_rad_exact)


@lru_cache(maxsize=30000)
def slope_of(center):
    return int(ref.slope_from_theta_rad(center)*ref.SCALE)


@lru_cache(maxsize=100000)
def physical_cost(M, center):
    """M h_min / √3, inf si aucune traversée, aux conventions de la v3."""
    pair = bracket_blocks(M,slope_of(center))
    if pair is None:
        return math.inf
    a,b = pair
    half_width = max(center-angle(*a), angle(*b)-center)
    return float(half_width*Decimal(M)/ref.SQRT3_D)


def check_blocks():
    """Compare les coûts numériques puis les encadrements entiers sur des séries de contrôle."""
    rng = random.Random(6451)
    n = 0
    for t in (0,1,5,9,15,23,35):
        M = 200 << t
        for i in range(26):
            if i == 25 and t < 15:
                center = angle(3,1) + Decimal('1e-16')
            else:
                center = Decimal(str(rng.uniform(15,45))) * ref.PI_D/180
            got = physical_cost(M,center)
            expected = ref.exact_h_min_crossing(M,center)[1]
            assert got == expected, (M, center, got, expected)
            n += 1
    # Identité de l'encadrement, indépendamment des appels trigonométriques,
    # y compris des pentes rationnelles et des seuils très petits.
    witnesses = 0
    for z in range(1000):
        M = rng.randint(8,100000)
        s = rng.randint(2*ref.SCALE+1, 1000*ref.SCALE)
        if z%4 == 0:
            s = (3 + z%5)*ref.SCALE
        a,b = (1,0),(2,1)
        last = [None,None]
        i = 0
        while True:
            m = add_multiple(a,1,b)
            if norm(m) > M: break
            is_left = m[0]*ref.SCALE > s*m[1]
            child = add_multiple(m,1,a if is_left else b)
            if norm(child) <= M:
                last[0 if is_left else 1] = i, (a,b)
            if is_left: a = m
            else: b = m
            i += 1
        expected = None if None in last else min(last)[1]
        assert expected == bracket_blocks(M,s)
        witnesses += 1
    return {'coûts identiques à la v3': n,
            'encadrements identiques au balayage par médiantes': witnesses}


def tapes(n, levels):
    starts, moves, ties = random.Random(42), random.Random(431), random.Random(712)
    starts_deg = [str(starts.uniform(15,45)) for _ in range(n)]
    passives, orders = [], []
    for _ in range(n):
        path, choices = [], []
        for _ in range(levels-1):
            path.append(Decimal(str(moves.uniform(-1,1))))
            perm = list(range(9))
            ties.shuffle(perm)
            choices.append(perm)
        passives.append(path)
        orders.append(choices)
    return starts_deg, passives, orders


def path(mode, start, passive, orders, T):
    center = Decimal(start)*ref.PI_D/180
    h0 = ref.PI_D/12
    rows, centers = [], []
    for t in range(T):
        M = 200<<t
        h = h0/(1<<t)
        cost = physical_cost(M,center)
        rows.append(cost)
        centers.append(str(center))
        if t == T-1: break
        if mode == 'passive':
            center += h*passive[t]/2
            continue
        scores, candidates = [], []
        for j in range(9):
            cand = center + h*Decimal(j-4)/8
            candidates.append(cand)
            assert h/2 < cand < ref.PI_D/3-h/2
            horizon = 3 if mode == 'hybride' else int(mode[1:])
            future = [physical_cost(M<<s,cand) for s in range(1,horizon+1)]
            peak = max(future)
            if mode == 'hybride':
                _,_,faces,_,cross,degree = ref.analyze_beam_exact(
                    2*M, cand, 30*ref.SQRT3_D/(2*M))
                scores.append((peak<=40.5, cross, round(faces/degree,6) if degree else 0., -peak))
            else:
                scores.append((-peak, -sum(future)/horizon))
        best_index = max(orders[t], key=scores.__getitem__)
        center = candidates[best_index]
    cf = ref.certified_cf_exact(center-h,center+h)
    return rows, cf, centers, [str(center-h), str(center+h)]


def quantile(xs, p):
    vals = sorted(xs)
    return vals[math.floor(p*len(vals))]


def summary(rows):
    flat = [x for seq in rows for x in seq]
    tops = [max(seq) for seq in rows]
    return {'N':len(flat), 'N_oui_30':sum(x<=30 for x in flat),
            'N_oui_40p5':sum(x<=40.5 for x in flat),
            'n_sans_coupure_40p5':sum(x<=40.5 for x in tops),
            'mediane_superieure':quantile(flat,.5), 'p95':quantile(flat,.95),
            'mediane_superieure_maxima':quantile(tops,.5),
            'maximum':max(flat), 'inf':sum(math.isinf(x) for x in flat)}


def run(n,T):
    checks = check_blocks()
    starts, passive, orders = tapes(n,T)
    results = {}
    t0 = T//3
    peaks = {}
    for mode in ('passive','W1','W2','W3','hybride'):
        data = [path(mode,start,pa,ord_,T) for start,pa,ord_ in zip(starts,passive,orders)]
        rows = [r[0] for r in data]
        digits = [a for _,cf,_,_ in data for a in cf[4:]]
        peaks[mode] = [max(row[t0:]) for row in rows]
        results[mode] = {'debut':summary([row[:t0] for row in rows]),
                         'profond':summary([row[t0:] for row in rows]),
                         'ensemble':summary(rows),
                         'chiffres_n4_ou_plus':len(digits),
                         'egaux_1_n4_ou_plus':digits.count(1),
                         'egaux_2_n4_ou_plus':digits.count(2),
                         'moyenne_geom_n4_ou_plus':math.exp(sum(map(math.log,digits))/len(digits)) if digits else None,
                         'lenCF':sum(len(cf)-1 for _,cf,_,_ in data)/n,
                         'trajectoires':[{'cf':cf,'costs':row,'centers_rad':locs,'bounds_rad':bounds}
                                         for row,cf,locs,bounds in data]}
        print(mode,results[mode]['profond'],flush=True)
    comparisons = {}
    for a,b in [('W1','W2'),('W2','W3'),('W3','hybride')]:
        pair = list(zip(peaks[a],peaks[b]))
        comparisons[a+' vers '+b] = {
            'maximum_profond_diminue':sum(y<x for x,y in pair),
            'maximum_profond_identique':sum(y==x for x,y in pair),
            'maximum_profond_augmente':sum(y>x for x,y in pair)}
    return {'methode':'Même liste de départs ; rubans indépendants pour les départs (42), les mouvements passifs (431) et les permutations de départage (712). horizon appliqué à chaque candidat fixe. Quantiles : valeur d’indice plancher(pN), base 0. Le percentile et la médiane sont agrégés sur les états, sauf médiane des maxima, calculée sur les trajectoires. costs = M h_min/√3. null dans costs ou les résumés de coût signifie infini.',
            'n_trajectoires':n,'n_niveaux':T,'premier_niveau_profond':t0,
            'departs_degres':starts,'verifications':checks,'modes':results,
            'comparaisons_appariees':comparisons}


def json_finite(x):
    if isinstance(x,float) and not math.isfinite(x): return None
    if isinstance(x,dict): return {k:json_finite(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [json_finite(v) for v in x]
    return x


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--walks',type=int,default=30)
    parser.add_argument('--steps',type=int,default=36)
    parser.add_argument('--certifier',action='store_true',help='certifie les observations du banc à 36 niveaux')
    parser.add_argument('--json',default='controle_laser_apparie_v3.json')
    args=parser.parse_args()
    if args.walks<1 or args.steps<3: parser.error('Il faut au moins 1 trajectoire et 3 niveaux.')
    if args.certifier and args.steps!=36: parser.error('La certification est réglée pour les 36 niveaux de référence.')
    result=run(args.walks,args.steps)
    if args.certifier:
        from controle_intervalles_v3 import verify_observations
        groups = {mode: data['trajectoires'] for mode,data in result['modes'].items()}
        result['verification_intervalles'] = verify_observations(groups,[])
    with open(args.json,'w',encoding='utf-8') as fp:
        json.dump(json_finite(result),fp,ensure_ascii=False,indent=1,allow_nan=False)

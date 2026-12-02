#!/usr/bin/env python3
"""Vérification indépendante des 36 ouvertures emboîtées et des préfixes finaux.

Usage: python3 nested_verify.py nested_walk_W3.json [nested_walk_W4.json ...]
Le budget symbolique est fixé par le contact du centre du départ 20 avec le
cusp 13/2 au premier pas. Les frontières et les demi-intervalles sont fermés.
Les comparaisons géométriques utilisent des encadrements rationnels à 80
décimales, ou une identité symbolique lorsqu'un point coïncide avec un cusp.
Dépend de controle_intervalles_v3.py et farey_note_v1_audit.py.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path

import controle_intervalles_v3 as audit
from controle_intervalles_v3 import v1

PI = v1.constants()[0]
START20 = Fraction('15.19496279034183')
CUSP = (13, 2)
COEFF = Fraction(9,64)
ZERO = v1.integer(0)
UNITY = v1.integer(1)
CUSP_ANGLE = audit.angular_distance(CUSP, ZERO)
M0 = 200


def radians(degrees):
    return PI.scale(degrees.numerator).over(degrees.denominator * 180)


# H is h_0. Centers and edges are generated directly as theta_0 + coeff*H.
H = (CUSP_ANGLE - radians(START20)).scale(64).over(9)
B = H.scale(M0).div(audit.S3)


def mul_fraction(value, coeff):
    quantity = value.scale(abs(coeff.numerator)).over(coeff.denominator)
    return quantity if coeff >= 0 else ZERO - quantity


class Angle:
    """Encadrement de l'angle et éventuel sommet exact pour le test d'égalité."""
    def __init__(self, start, coeff):
        self.value = radians(start) + mul_fraction(H, coeff)
        self.vertex = CUSP if start == START20 and coeff == COEFF else None
        self.slope = audit.slope(v1.tan_interval(self.value.over(2)))

    def compare(self, vertex):
        # Signe de p/q − x(angle), avec convention 1/0 = infini.
        if self.vertex is not None:
            p, q = vertex
            a, b = self.vertex
            delta = p*b - a*q
            return (delta > 0) - (delta < 0)
        return v1.cmp_slope(vertex, self.slope)


def triangulate(start, level, coord):
    cap = M0 << level
    denom = 32 << level
    lo = Angle(start, Fraction(coord - 32, denom))
    mid = Angle(start, Fraction(coord, denom))
    hi = Angle(start, Fraction(coord + 32, denom))
    assert 0 < lo.value.lo < hi.value.hi < PI.lo // 3
    stack = [((1, 0), (2, 1))]
    vertices, edges, pure, edge_owners = set(), set(), [], {}
    while stack:
        a, b = stack.pop()
        if hi.compare(a) < 0 or lo.compare(b) > 0:
            continue
        a_in = lo.compare(a) <= 0
        b_in = hi.compare(b) >= 0
        if a_in:
            vertices.add(a)
        if b_in:
            vertices.add(b)
        if a_in and b_in:
            edges.add((a,b))
        m = v1.add(a,b)
        if v1.norm(m) > cap:
            continue
        stack.extend(((a,m),(m,b)))
        if a_in and b_in:
            tag = 'L' if mid.compare(b) >= 0 else ('R' if mid.compare(a) <= 0 else 'C')
            i = len(pure)
            pure.append(tag)
            for e in ((a,m),(m,b),(a,b)):
                edge_owners.setdefault(e, []).append(i)
    primal = {v: [] for v in vertices}
    for a,b in edges:
        primal[a].append(b)
        primal[b].append(a)
    unseen = set(vertices)
    components = 0
    while unseen:
        components += 1
        visit = [unseen.pop()]
        while visit:
            for v in primal[visit.pop()]:
                if v in unseen:
                    unseen.remove(v)
                    visit.append(v)
    assert len(vertices) - len(edges) + len(pure) == components == bool(vertices)
    adj = [[] for _ in pure]
    for faces in edge_owners.values():
        assert len(faces) in (1,2)
        if len(faces)==2:
            i,j=faces
            adj[i].append(j)
            adj[j].append(i)
    visit = [i for i,v in enumerate(pure) if v=='L']
    seen = set(visit)
    while visit:
        i = visit.pop()
        if pure[i]=='R':
            return True, len(vertices), len(edges), len(pure)
        for j in adj[i]:
            if j not in seen:
                seen.add(j)
                visit.append(j)
    return False,len(vertices),len(edges),len(pure)


def common_prefix(start, level, coord):
    den = 32 << level
    start_lo = Angle(start, Fraction(coord-32, den))
    start_hi = Angle(start, Fraction(coord+32, den))
    low, high = start_hi.slope, start_lo.slope
    prefix=[]
    while True:
        a,b=low.lo//v1.S, high.lo//v1.S
        assert low.hi//v1.S==a and high.hi//v1.S==b
        if a!=b:
            return prefix
        prefix.append(a)
        low, high = UNITY.div(high - v1.integer(a)), UNITY.div(low - v1.integer(a))


def distribution(digits):
    freq = Counter(digits)
    return {'effectif': len(digits), 'histogramme': dict(sorted(freq.items())),
            'moyenne_geometrique': math.exp(math.fsum(math.log(i) for i in digits)/len(digits))
            if digits else None}


def set_contact(cusp, coeff):
    global H, CUSP, COEFF, B
    CUSP, COEFF = cusp, coeff
    if coeff == 0:
        raise ValueError('Coefficient nul')
    H = mul_fraction(audit.angular_distance(CUSP, ZERO)-radians(START20), 1/COEFF)
    assert H.lo>0
    B = H.scale(M0).div(audit.S3)


def verify(input_paths):
    output = {'budget_symbolique': f'200*(theta{CUSP}-theta0[20])/({COEFF}*sqrt(3))',
              'intervalle_B_sur_10e80':[str(B.lo),str(B.hi)], 'horizons':{}}
    starts = json.loads(Path('controle_laser_apparie_v3.json').read_text())['departs_degres']
    cache = {}
    for path in input_paths:
        data=json.loads(path.read_text())
        per=[]
        assert len(data['starts'])==30 and len({row['start_index'] for row in data['starts']})==30
        for row in data['starts']:
            no=row['start_index']
            start=Fraction(starts[no-1])
            assert start == Fraction(row['start_deg'])
            route=tuple(row['signed_probes'])
            assert len(route)==36 and all(isinstance(j,int) and abs(j)<=32 for j in route)
            if (start,route) not in cache:
                coord=0
                states=[]
                for level,probe in enumerate(route,1):
                    coord=2*coord+probe
                    opened,V,E,F=triangulate(start,level,coord)
                    assert opened,(no,level,coord,V,E,F)
                    states.append([V,E,F])
                cache[start,route]={'depart':no,'prefixe_avec_a0':common_prefix(start,36,coord),
                                    'triplets_VEF':states}
            per.append(cache[start,route])
        tails=[p['prefixe_avec_a0'][1:] for p in per]
        output['horizons'][('horizon_libre' if data.get('offline') else 'W'+str(data['W']))]={'ouvertures':len(per)*36, 'controle_Euler':len(per)*36,
                'comptages_par_depart':per,
                'effectifs_longueurs':dict(sorted(Counter(map(len,tails)).items())),
                'statistiques_depuis_a1':distribution([a for z in tails for a in z]),
                'statistiques_depuis_a4':distribution([a for z in tails for a in z[3:]]),
                'par_blocs':{f'{n}..{n+4}':distribution([a for z in tails for a in z[n-1:n+4]])
                        for n in range(1,max(map(len,tails))+1,5)}}
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('trajectoires',nargs='+',type=Path)
    p.add_argument('--sortie',type=Path,default=Path('nested_verify.json'))
    p.add_argument('--cusp',nargs=2,type=int,default=(13,2),metavar=('P','Q'))
    p.add_argument('--coefficient',type=Fraction,default=Fraction(9,64))
    args=p.parse_args()
    set_contact(tuple(args.cusp),args.coefficient)
    result=verify(args.trajectoires)
    args.sortie.write_text(json.dumps(result,indent=1,ensure_ascii=False)+'\n')
    for name,row in result['horizons'].items():
        print(name,row['ouvertures'],row['statistiques_depuis_a1'])
if __name__=='__main__':
    main()

#!/usr/bin/env python3
"""Certifie les préfixes finaux et les coûts aux centres effectivement enregistrés.

Les centres Decimal en radians sont lus comme rationnels exacts. L'arbre dual
donne le plus petit intervalle de couture portant un témoin sur chaque rive.
Les comparaisons de rationnels et les décisions aux budgets 30 et 40,5 sont
ensuite recoupées par une triangulation complète, selon le niveau indiqué.
Dépend de farey_note_v1_audit.py. Exécuter ce script après le banc principal.
"""
import json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import farey_note_v1_audit as v1

v1.S = 10**80
ONE = v1.integer(1)
S3 = v1.root(3)


def interval(value):
    r = Fraction(str(value))
    return v1.I(r.numerator*v1.S//r.denominator, v1.up(r.numerator*v1.S, r.denominator))


def slope(tangent):
    return (ONE+S3.div(tangent)).over(2)


def certified_prefix(left, right):
    low = slope(v1.tan_interval(interval(right).over(2)))
    high = slope(v1.tan_interval(interval(left).over(2)))
    out = []
    while True:
        a = low.lo//v1.S
        b = high.lo//v1.S
        if low.hi//v1.S != a or high.hi//v1.S != b:
            raise ArithmeticError('Partie entière indécidable')
        if a != b:
            return out
        out.append(a)
        low,high = ONE.div(high-v1.integer(a)), ONE.div(low-v1.integer(a))


@lru_cache(maxsize=65536)
def tangent_vertex(v):
    p,q=v
    return S3.scale(q).over(2*p-q)


def absolute(x):
    return v1.I(max(0,x.lo,-x.hi),max(-x.lo,x.hi))


def angular_distance(vertex,center_tangent):
    # tan((theta_vertex-theta_center)/2)
    t=tangent_vertex(vertex)
    z=absolute((t-center_tangent).div(ONE+t*center_tangent))
    if z.hi >= v1.S:
        raise ArithmeticError('Argument de la série trop grand')
    z2, power, total, k=z*z,z,z,0
    while True:
        k+=1
        power=power*z2
        term=power.over(2*k+1)
        if term.hi<=1:
            return v1.I(total.lo-term.hi,total.hi+term.hi).scale(2)
        total=total-term if k%2 else total+term


def minimal_cost(center, cap):
    tr=v1.tan_interval(center.over(2))
    return minimal_cost_from_tangent(tr,cap)


def minimal_cost_from_tangent(tr,cap):
    xc=slope(tr)
    a,b=(1,0),(2,1)
    last={}
    step=0
    while True:
        m=v1.add(a,b)
        if v1.norm(m)>cap:
            break
        side=v1.cmp_slope(m,xc)
        raw=(step,a,b)
        child=v1.add(a,m) if side>0 else v1.add(b,m)
        if v1.norm(child)<=cap:
            last[side]=raw
        if side>0:
            a=m
        else:
            b=m
        step+=1
    if len(last)<2:
        return None
    _,a,b=min(last.values())
    x=angular_distance(a,tr); y=angular_distance(b,tr)
    return v1.I(max(x.lo,y.lo),max(x.hi,y.hi)).scale(cap).div(S3)


def opened(cost,threshold):
    if cost is None or cost.lo>threshold.hi:
        return False
    if cost.hi<=threshold.lo:
        return True
    raise ArithmeticError('Égalité de budget à résoudre')


def verify_observations(series, tail):
    for rec in tail:
        assert certified_prefix(*rec['bounds_rad'])==rec['cf']
    out={}
    for mode, paths in series.items():
        entries=[]; brute_n=0
        for rec in paths:
            assert certified_prefix(*rec['bounds_rad'])==rec['cf']
            enc=[]
            for t,s in enumerate(rec['centers_rad']):
                center=interval(s); cap=200*(2**t)
                cost=minimal_cost(center,cap)
                if cost is not None:
                    f=rec['costs'][t]
                    a,b=cost.lo/v1.S,cost.hi/v1.S
                    assert abs(f-(a+b)/2)<max(1e-12,abs(f)*2e-14),(t,f,a,b)
                else:
                    assert rec['costs'][t] in (None,float('inf'),'inf','Infinity')
                if t>=12:
                    mid=slope(v1.tan_interval(center.over(2)))
                    for th in [v1.integer(30),v1.integer(81).over(2)]:
                        h=(S3*th).over(cap)
                        lo=slope(v1.tan_interval((center+h).over(2)))
                        hi=slope(v1.tan_interval((center-h).over(2)))
                        assert v1.brute(mid,lo,hi,cap)==opened(cost,th)
                        brute_n+=1
                enc.append(cost)
            entries.append(enc)
        out[mode]={'centres':sum(map(len,entries)), 'triangulations_avec_Euler':brute_n}
        for start,end in [(0,12),(12,36),(0,36)]:
            samples=[k for xs in entries for k in xs[start:end]]
            out[mode][f't{start}_{end-1}']={
                'etats':len(samples), 'ouverts_30':sum(opened(k,v1.integer(30)) for k in samples),
                'ouverts_40p5':sum(opened(k,v1.integer(81).over(2)) for k in samples)}
    return out


if __name__ == '__main__':
    data = json.loads(Path('audit_v3_observations.json').read_text(encoding='utf-8'))
    result = verify_observations(data['laser'],data['tail'])
    out = {'prefixes_certifies': len(data['tail'])+sum(len(g) for g in data['laser'].values()),
           'definition': 'Au centre décimal enregistré en radians, 80 décimales à arrondi extérieur. Les choix de pilotage intermédiaires ne sont pas recertifiés.', 'laser':result}
    tr_noble=S3.div(v1.integer(4)+v1.root(5))
    noble=[minimal_cost_from_tangent(tr_noble,200*2**t) for t in range(36)]
    values=sorted(z.lo/v1.S for z in noble[12:])
    out['noble_statique_memes_niveaux']={
        'normalisation':'M h_min / sqrt(3), centre de pente [3;1,1,...]',
        't12_35':[z.lo/v1.S for z in noble[12:]],
        'p95':values[int(0.95*len(values))], 'max':values[-1],
        'mediane_superieure':values[len(values)//2],
        'ouverts_30':sum(opened(z,v1.integer(30)) for z in noble[12:]),
        'ouverts_40p5':sum(opened(z,v1.integer(81).over(2)) for z in noble[12:])}
    Path('verification_intervalles_v3.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out,ensure_ascii=False,indent=2))

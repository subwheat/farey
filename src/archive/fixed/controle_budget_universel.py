#!/usr/bin/env python3
"""Budget uniforme sur un continuum de départs, 36 niveaux, K >= 7.

Les angles annoncés dans TARGETS sont des décimaux exacts en degrés. Pour
chaque intervalle de centres on le découpe à tous les sommets visibles. Le
dernier encadrement portant les deux rives reste le même dans chaque cellule
ouverte. Le maximum de sa largeur requise est à l'une de ses deux limites.
Aux centres exactement sur un sommet, la convention « face pure dans un
demi-intervalle fermé » conserve les témoins de chaque limite latérale.

Python 3.9+, dépend de controle_intervalles_v3.py et farey_note_v1_audit.py.
Exécution : python3 controle_budget_universel.py
"""
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import json
from functools import lru_cache

import controle_intervalles_v3 as iv
from controle_intervalles_v3 import v1

PI, _ = v1.constants()
TARGETS = {
   7: ('19.41006796361501','33.450849871720294','44.477512185929925'),
   9: ('19.2081571116495','31.044975628140154','44.477512185929925')
}
T = 36


def tangent_degrees(degrees):
    return v1.tan_interval((iv.interval(degrees)*PI).over(360))


def compare(a,b):
    if a.hi < b.lo:
        return -1
    if a.lo > b.hi:
        return 1
    raise ArithmeticError('Ordre non séparé à la précision choisie.')


def split(left,right,cap):
    """Liste triée des points de coupure (tan demi-angle croissant)."""
    first=tangent_degrees(left)
    last=tangent_degrees(right)
    nodes=[((1,0),(2,1))]
    cuts=[(first, str(left)), (last, str(right))]
    while nodes:
        a,b=nodes.pop()
        if compare(iv.tangent_vertex(a),last)>0 or compare(iv.tangent_vertex(b),first)<0:
            continue
        mid=v1.add(a,b)
        if v1.norm(mid)>cap:
            continue
        value=iv.tangent_vertex(mid)
        if compare(first,value)<0 and compare(value,last)<0:
            cuts.append((value,list(mid)))
        nodes.extend(((a,mid),(mid,b)))
    cuts.sort(key=lambda item:item[0].lo)
    for a,b in zip(cuts,cuts[1:]):
        assert compare(a[0],b[0])<0
    return cuts


def bracket(cap,x):
    """Dernier intervalle de la chaîne de couture ayant les deux témoins purs."""
    a,b=(1,0),(2,1)
    seen={}
    n=0
    while True:
        mid=v1.add(a,b)
        if v1.norm(mid)>cap:
            break
        is_left=compare(iv.tangent_vertex(mid),x)<0
        child=v1.add(a if is_left else b,mid)
        if v1.norm(child)<=cap:
            seen[is_left]=(n,a,b)
        if is_left:
            a=mid
        else:
            b=mid
        n+=1
    if len(seen)<2:
        raise ArithmeticError('Cellule sans traversée sur le secteur entier.')
    return min(seen.values())[1:]


def sup_interval(level,left,right):
    cap=200<<level
    cuts=split(left,right,cap)
    best=None
    for (l,lid),(r,rid) in zip(cuts,cuts[1:]):
        a,b=bracket(cap,(l+r).over(2))
        # Maximum sur [l,r] de max(theta−theta_a,theta_b−theta).
        # a et b sont constants dans le morceau ouvert.
        for u,x,xid in ((a,r,rid),(b,l,lid)):
            value=iv.angular_distance(u,x).scale(cap).div(iv.S3)
            if best is None or value.hi>best[0].hi:
                best=(value,{'left':lid,'right':rid,'at':xid,'vertex':list(u),'bracket':[list(a),list(b)]})
    return best[0],best[1],len(cuts)-1


def enclosure(x,places=14):
    scale=10**places
    l=Decimal(x.lo*scale//v1.S).scaleb(-places)
    r=Decimal(v1.up(x.hi*scale,v1.S)).scaleb(-places)
    return [str(l),str(r)]


def main():
    lo,target,nums=sup_interval(0,Fraction(15),Fraction(45))
    assert target['at']==[11,4] and target['vertex']==[1,0] and target['left']==[14,5]
    assert target['bracket']==[[1,0],[2,1]]
    expected=iv.angular_distance((1,0),iv.tangent_vertex((11,4))).scale(200).div(iv.S3)
    assert (lo.lo,lo.hi)==(expected.lo,expected.hi)
    groups={}
    for probes,target_list in TARGETS.items():
        targets=[Fraction(t) for t in target_list]
        radius=Fraction(15,2)
        assert targets[0]-radius<=15 and targets[-1]+radius>=45
        assert all(b-a<2*radius for a,b in zip(targets,targets[1:]))
        stages=[]
        for target_deg,center in zip(target_list,targets):
            per=[]
            for t in range(1,T):
                radius_t=Fraction(15,(probes-1)*(1<<t))
                worst,where,count=sup_interval(t,center-radius_t,center+radius_t)
                assert worst.hi < lo.lo
                per.append({'niveau':t, 'coût_pire_encadrement':enclosure(worst),'cellules':count})
            stages.append({'cible_en_degrés':target_deg,'niveaux':per})
        groups[probes]=stages
    output={'niveaux':T,'K_min_certifie_par_ce_temoin':min(TARGETS),'centre_initial_degres':[15,45],
            'formule_seuil':'(400/sqrt(3)) atan(2 sqrt(3)/9)',
            'seuil_normalise_encadrement':enclosure(lo),
            'cellule_limite_t0':target,'nombre_cellules_t0':nums,'cibles_par_K':groups}
    Path('budget_universel.json').write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(enclosure(lo),target,nums)
    for probes,stages in groups.items():
        for s in stages:
            p=max(s['niveaux'],key=lambda z:Decimal(z['coût_pire_encadrement'][1]))
            print(probes,s['cible_en_degrés'],p)
if __name__=='__main__':
    main()

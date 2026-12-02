#!/usr/bin/env python3
"""Seuil de budget sur les 30 départs appariés de la V2, t=0..35 inclus.

Le budget vaut Mh_min/sqrt(3). La mobilité est de 15°/2^(t+1), comme en V2.
Les coordonnées accessibles sont rationnelles en degrés. La recherche fournit
des témoins de faisabilité ; la dichotomie et les contrôles ultérieurs utilisent
un encadrement rationnel de pi et des fonctions trigonométriques.
"""
import argparse
import json
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import controle_intervalles_v3 as cert
import controle_laser_apparie_v3 as fast

T = 36
PI, _ = cert.v1.constants()
S = cert.v1.S


def point(depart, t, lattice, k):
    """Centre exact en degrés, avec I_t de demi-largeur 15°/2^t."""
    return depart + Fraction(15*lattice,(k-1)*(1<<t))


def radians_interval(degrees):
    return PI.scale(degrees.numerator).over(180*degrees.denominator)


def approx_radians(degrees):
    return (fast.ref.PI_D * Decimal(degrees.numerator))/(180*Decimal(degrees.denominator))


def cost_interval(degrees, t):
    out = cert.minimal_cost(radians_interval(degrees), 200<<t)
    return out


def witness(depart, k, allowed):
    """Recherche avec retours arrière et priorité au minimax à trois pas.

    Le classement des branches sert uniquement à trouver un témoin. À chaque
    nœud la décision de ne pas entrer dans une branche utilise une approximation ;
    toute solution publiée est ensuite revérifiée à chaque pas. Un échec de cette
    recherche ne constituerait donc pas un certificat d'impossibilité.
    """
    def key(t, lattice):
        theta = approx_radians(point(depart,t,lattice,k))
        c = [fast.physical_cost((200<<t)<<s,theta) for s in range(min(3,T-t))]
        return max(c),sum(c),lattice

    @lru_cache(maxsize=None)
    def visit(t, lattice):
        if t==T-1:
            return ()
        next_t=t+1
        viable=[]
        for j in range(k):
            n=2*lattice+2*j-(k-1)
            theta=approx_radians(point(depart,next_t,n,k))
            cost=fast.physical_cost(200<<next_t,theta)
            if cost<=allowed:
                viable.append((key(next_t,n),n,j))
        for _,n,j in sorted(viable):
            path=visit(next_t,n)
            if path is not None:
                return (j,)+path
        return None

    path=visit(0,0)
    if path is None:
        raise ValueError('La recherche n’a trouvé aucun témoin.')
    return path,visit.cache_info().misses


def digits(frac,decimals=20,up=False):
    with localcontext() as ctx:
        ctx.prec=120
        ctx.rounding=ROUND_CEILING if up else ROUND_FLOOR
        return format(Decimal(frac.numerator)/Decimal(frac.denominator),f'.{decimals}f')


def first_levels_bound(starts,k,levels):
    """Calcule exactement max_depart min_trajet max_t u sur les premiers niveaux.

    Le noeud mémorisé identifie quel coût porte la valeur choisie à chaque
    minimum/maximum. Toute comparaison de valeurs distinctes est certifiée.
    """
    def choose(a,b,maximum):
        if a[0]==b[0] or (a[1] is None and b[1] is None):
            return a
        if a[1] is None:
            return a if maximum else b
        if b[1] is None:
            return b if maximum else a
        if a[1].hi < b[1].lo:
            return b if maximum else a
        if b[1].hi < a[1].lo:
            return a if maximum else b
        raise ArithmeticError(('Comparaison indécidable',a,b))
    best_all=None
    for i,st in enumerate(starts):
        states={0:((i,0,0),cost_interval(st,0))}
        for t in range(1,levels):
            new={}
            node_costs={}
            for n,past in states.items():
                for j in range(k):
                    z=2*n+2*j-(k-1)
                    if z not in node_costs:
                        node_costs[z]=((i,t,z),cost_interval(point(st,t,z,k),t))
                    peak=choose(past,node_costs[z],True)
                    new[z]=choose(new[z],peak,False) if z in new else peak
            states=new
        first=None
        for path in states.values():
            first=path if first is None else choose(first,path,False)
        best_all=first if best_all is None else choose(first,best_all,True)
    return best_all


def audit_grid(starts, k, bottleneck, root_cost):
    expected=root_cost.hi/S
    paths=[]
    worst_after=0
    witnessed=False
    for i, st in enumerate(starts):
        path,nodes=witness(st,k,expected+1e-11)
        lattice=0
        peak=0
        init=cost_interval(st,0)
        if (i,0,0)==bottleneck:
            witnessed=True
        else:
            assert init.hi<root_cost.lo
        for t,j in enumerate(path,1):
            assert 0<=j<k
            lattice=2*lattice+2*j-(k-1)
            degrees=point(st,t,lattice,k)
            value=cost_interval(degrees,t)
            if (i,t,lattice)==bottleneck:
                assert value==root_cost
                witnessed=True
            else:
                assert value.hi < root_cost.lo, (k,i,t,lattice,bottleneck)
            peak=max(peak,value.hi)
        paths.append({'depart':i+1,'sondes_0_a_K_moins_1':list(path),
                      'pic_ulterieur_majore':digits(Fraction(peak,S),12,up=True),
                      'noeuds_visites':nodes})
        worst_after=max(worst_after,peak)
    assert witnessed
    return {'K':k,'niveaux':T,'temoins':paths,'nombre_decisions_certifiees':len(starts)*T,
            'departs_certifies':len(starts),'pic_t1_35_majore':digits(Fraction(worst_after,S),12,up=True)}


def bisection(lower_certificate, upper_certificate, precision=Fraction(1,10**12)):
    lo,hi=Fraction(0),Fraction(128)
    it=0
    while hi-lo>precision:
        midpoint=(hi+lo)/2
        if midpoint*S < lower_certificate:
            lo=midpoint
        elif midpoint*S >= upper_certificate:
            hi=midpoint
        else:
            raise RuntimeError('Précision insuffisante pour une décision au milieu.')
        it+=1
    return {'iterations':it,'intervalle_initial':[0,128], 'borne_infeasible':str(lo),
            'borne_faisable':str(hi),'encadrement_decimal':[digits(lo,14),digits(hi,14,up=True)],
            'largeur_exacte':str(hi-lo)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--starts',default='controle_laser_apparie_v3.json')
    parser.add_argument('--grilles',nargs='+',type=int,default=[3,5,7,9,17])
    parser.add_argument('--json',default='seuil_farey_trajets.json')
    args=parser.parse_args()
    if min(args.grilles)<2:parser.error('K doit être au moins égal à 2.')
    starts=[Fraction(x) for x in json.loads(Path(args.starts).read_text())['departs_degres']]
    costs=[cost_interval(st,0) for st in starts]
    j=max(range(len(starts)),key=lambda i:costs[i].lo)
    root=costs[j]
    assert all(c.hi<root.lo for i,c in enumerate(costs) if i!=j)
    result={'T':T,'departs_degres':[str(st) for st in starts], 'depart_contraignant':j+1,
            'cout_initial_decimales':[digits(Fraction(root.lo,S),80),digits(Fraction(root.hi,S),80,up=True)],
            'cout_initial_intervalle_exact_sur_10e80':[str(root.lo),str(root.hi)],
            'grilles':[]}
    for k in args.grilles:
        levels=4 if k==3 else 1
        bottleneck, threshold=first_levels_bound(starts,k,levels)
        grid=audit_grid(starts,k,bottleneck,threshold)
        bi,bt,bn=bottleneck
        theta=point(starts[bi],bt,bn,k)
        grid['seuil_exactement_atteint']=True
        grid['temoin_inferieur']={'nombre_de_niveaux_explores_exhaustivement':levels,
             'numero_depart':bi+1,'niveau':bt,'indice_sur_reseau':bn,
             'centre_degres_rationnel':str(theta),'M':200<<bt,
             'encadrement_Farey':fast.bracket_blocks(200<<bt,fast.slope_of(approx_radians(theta))),
             'cout_encadrement_entier_sur_10e80':[str(threshold.lo),str(threshold.hi)]}
        grid['dichotomie']=bisection(threshold.lo,threshold.hi)
        result['grilles'].append(grid)
        print(k,grid['pic_t1_35_majore'],sum(p['noeuds_visites'] for p in grid['temoins']),flush=True)
    Path(args.json).write_text(json.dumps(result,indent=1,ensure_ascii=False)+'\n')

if __name__=='__main__':
    main()

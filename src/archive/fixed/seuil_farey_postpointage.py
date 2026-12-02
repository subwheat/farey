#!/usr/bin/env python3
"""Recherche de trajectoires après le premier pointage ; t=1..36.

Les centres admissibles sur la grille sont des rationnels exacts en degrés.
Les branchements de recherche emploient des approximations ; bornes et
témoins annoncés sont vérifiés séparément par arithmétique d'intervalles.
"""
from fractions import Fraction
from decimal import Decimal
from functools import lru_cache
import json
import math
from pathlib import Path

import seuil_farey_trajets as grid
from controle_laser_apparie_v3 import bracket_blocks,ref

K=65
LAST=36
STEPS=tuple(2*j-(K-1) for j in range(K))


class SearchLimit(Exception):
    pass


class Axis:
    def __init__(self,start_deg):
        self.exact=start_deg
        self.start=float(start_deg)
        self.theta_rad=math.radians(self.start)

    def degrees(self,t,n):
        return grid.point(self.exact,t,n,K)

    @lru_cache(maxsize=250000)
    def approx(self,t,n,look=0):
        deg=self.start + math.ldexp(15*n/(K-1),-t)
        theta=math.radians(deg)
        tan=math.tan(0.5*theta)
        x=0.5+math.sqrt(3)/(2*tan)
        cap=200<<(t+look)
        pair=bracket_blocks(cap, int(x*ref.SCALE))
        if pair is None:return math.inf
        a,b=pair
        ds=[]
        for p,q in (a,b):
            tan_v=math.sqrt(3)*q/(2*p-q)
            d=2*math.atan(abs(tan_v-tan)/(1+tan_v*tan))
            ds.append(d)
        return cap*max(ds)/math.sqrt(3)

    @lru_cache(maxsize=150000)
    def rigorous(self,t,n):
        return grid.cost_interval(self.degrees(t,n),t)

    def eligible(self,t,n,budget, exact=False):
        if exact:
            cost=self.rigorous(t,n)
            if cost is None:return False
            limit=budget*grid.S
            if cost.hi<=limit:return True
            if cost.lo>limit:return False
            raise ArithmeticError('Comparaison indécidable')
        return self.approx(t,n)<=float(budget)

    def path(self,budget,cap,exact=False):
        """DFS à seuil fixe avec priorité à la géométrie des trois échelles."""
        seen=set()
        def visit(t,n):
            if t==LAST:return ()
            state=(t,n)
            if state in seen:return None
            seen.add(state)
            if len(seen)>cap:raise SearchLimit
            possible=[]
            for j,z in enumerate(STEPS):
                child=2*n+z
                if self.eligible(t+1,child,budget,exact):
                    costs=tuple(self.approx(t+1,child,s) for s in range(min(3,LAST-t)))
                    possible.append((max(costs),sum(costs),child,j))
            for _,__,child,j in sorted(possible):
                suffix=visit(t+1,child)
                if suffix is not None:
                    return (j,)+suffix
            return None
        route=visit(0,0)
        return route,len(seen)

def lower_three(axis):
    """Borne certifiée par programmation dynamique sur les trois premiers coups."""
    def pick(v,w,maximum):
        if v[0]==w[0] or (v[1] is None and w[1] is None):
            return v
        if v[1] is None:
            return v if maximum else w
        if w[1] is None:
            return w if maximum else v
        if v[1].hi<w[1].lo:
            return w if maximum else v
        if w[1].hi<v[1].lo:
            return v if maximum else w
        raise ArithmeticError('Comparaison de minima/maxima non résolue')
    prev={0:(None,grid.cert.v1.integer(0))}
    levels=[]
    for t in range(1,4):
        new={}; seen={}
        for n,peak in prev.items():
            for step in STEPS:
                z=2*n+step
                if z not in seen:
                    seen[z]=((t,z),axis.rigorous(t,z))
                nxt=pick(peak,seen[z],True)
                new[z]=pick(new[z],nxt,False) if z in new else nxt
        lo=None
        for item in new.values():
            lo=item if lo is None else pick(lo,item,False)
        prev=new
        levels.append({'t':t,'nombre_etats':len(new),'noeud':lo[0],
                       'intervalle_entier_sur_10e80':[str(lo[1].lo),str(lo[1].hi)]})
    return lo,levels


def online(axis,threshold,W,binding=None):
    """Horizon de W niveaux futurs, recadrage permis entre étapes anticipées.

    Les trois premiers coûts à axe fixe (ou moins à l'horizon) donnent un
    ordre de visite d'enfants. Le premier enfant admettant une continuation
    viable jusqu'à l'horizon est choisi. On replanifie au pas suivant.
    """
    route=[]
    for t in range(LAST):
        horizon=min(t+W,LAST)
        @lru_cache(maxsize=None)
        def choice(t0,n):
            candidates=[]
            for j,z in enumerate(STEPS):
                child=2*n+z
                value=axis.rigorous(t0+1,child)
                if value is None or value.lo>threshold.hi:
                    continue
                equality=(t0+1,child)==binding
                if not equality and value.hi>=threshold.lo:
                    raise ArithmeticError('Budget comparé à une valeur ambiguë')
                if equality:
                    assert value==threshold
                if equality or value.hi<threshold.lo:
                    scores=[axis.approx(t0+1,child,s) for s in range(min(3,horizon-t0))]
                    candidates.append((max(scores),sum(scores),child,j))
            for _,__,child,j in sorted(candidates):
                if t0+1==horizon or choice(t0+1,child) is not None:
                    return j
            return None
        if t==0:
            n=0
        j=choice(t,n)
        if j is None:
            return route
        route.append(j)
        n=2*n+STEPS[j]
    return route


def verify_route(axis, route, binding, threshold, is_binding_start):
    if len(route)!=LAST:
        raise ValueError('Trajet incomplet')
    n=0
    binding_seen=False
    maximum=0
    for t,j in enumerate(route,1):
        n=2*n+STEPS[j]
        assert 0<=j<K
        val=axis.rigorous(t,n)
        if is_binding_start and (t,n)==binding:
            assert val==threshold
            binding_seen=True
        else:
            assert val is not None and val.hi<threshold.lo,(t,n)
        maximum=max(maximum,val.hi)
    if is_binding_start:assert binding_seen
    return str(maximum)


def run_record():
    starts=[Fraction(x) for x in json.loads(Path('controle_laser_apparie_v3.json').read_text())['departs_degres']]
    binding_axis=18  # 19e départ, identifié à l'exploration approchée
    axis=Axis(starts[binding_axis])
    (binding,threshold),levels=lower_three(axis)
    B=float(threshold.hi/grid.S)+1e-10
    lower={'depart_numero':binding_axis+1,'noeud':binding,
           'centre_degres_exact':str(axis.degrees(*binding)),
           'encadrement_Farey':bracket_blocks(200<<binding[0],grid.fast.slope_of(
                    grid.approx_radians(axis.degrees(*binding)))),
           'calcul_minimax_des_trois_premiers_niveaux':levels}
    out={'K':K,'T':LAST,'niveaux_payants':'t=1..36','borne_inferieure':lower,
         'dichotomie':grid.bisection(threshold.lo,threshold.hi),
         'temoins_horizon_libre':[],'pilotage_en_horizon_glissant':{}}
    out['marge_proposition_horizon_libre']=1e-10
    out['marge_decision_horizon_glissant']=0
    for i,start in enumerate(starts):
        a=Axis(start)
        route,nodes=a.path(B,5000)
        maximum=verify_route(a,route,binding,threshold,i==binding_axis)
        out['temoins_horizon_libre'].append({'numero_depart':i+1,'sondes':list(route),
                                             'majorant_pic_sur_10e80':maximum,'noeuds_visites':nodes})
        for w in (3,4,5,6):
            route=online(a,threshold,w,binding if i==binding_axis else None)
            max_rig=verify_route(a,route,binding,threshold,i==binding_axis) if len(route)==LAST else None
            out['pilotage_en_horizon_glissant'].setdefault(f'W{w}',[]).append(
                {'numero_depart':i+1,'sondes':route,'majorant_pic_sur_10e80':max_rig})
        if (i+1)%5==0:print(i+1,'départs contrôlés',flush=True)
    rawlo=Fraction(out['dichotomie']['borne_infeasible'])
    rawhi=Fraction(out['dichotomie']['borne_faisable'])
    def brute(axis,t,n,budget):
        center=grid.radians_interval(axis.degrees(t,n))
        width=(grid.cert.S3*grid.cert.interval(budget)).over(200<<t)
        v1=grid.cert.v1
        mid=grid.cert.slope(v1.tan_interval(center.over(2)))
        lo=grid.cert.slope(v1.tan_interval((center+width).over(2)))
        hi=grid.cert.slope(v1.tan_interval((center-width).over(2)))
        return v1.brute(mid,lo,hi,200<<t)
    for start,rec in zip(starts,out['pilotage_en_horizon_glissant']['W3']):
        axis=Axis(start);n=0
        for t,j in enumerate(rec['sondes'],1):
            n=2*n+STEPS[j]
            assert brute(axis,t,n,rawhi)
    assert not brute(Axis(starts[binding_axis]),*binding,rawlo)
    out['triangulations_avec_controle_Euler']={'sur_W3_a_la_borne_haute':len(starts)*LAST,
                                              'echec_au_goulet_a_la_borne_basse':1}
    out['trajets_identiques_a_W3']= {
        name:sum(a['sondes']==b['sondes'] for a,b in zip(records,out['pilotage_en_horizon_glissant']['W3']))
        for name,records in out['pilotage_en_horizon_glissant'].items()
    }
    Path('seuil_farey_postpointage.json').write_text(json.dumps(out,indent=1,ensure_ascii=False)+'\n')


if __name__=='__main__':
    run_record()

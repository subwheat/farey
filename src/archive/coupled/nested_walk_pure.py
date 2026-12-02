#!/usr/bin/env python3
"""Laser à faisceaux fermés emboîtés, admissibilité exacte de chaque sonde.

Les comparaisons du centre et des extrémités avec les sommets de Farey
utilisent des intervalles rationnels à arrondis dirigés. Le classement porte
sur les bornes supérieures entières du coût, avec 80 décimales de précision.
Exécution avec Python et sa bibliothèque standard : python3 nested_walk_pure.py
"""
import argparse
import json
from fractions import Fraction
from functools import lru_cache

import nested_verify as verify
from pathlib import Path

STARTS = json.loads(Path("controle_laser_apparie_v3.json").read_text())["departs_degres"]

S = verify.v1.S
CUSP = (13,2)
verify.set_contact(CUSP, Fraction(9,64))

@lru_cache(None)
def vertex_angle(vertex):
    return verify.audit.angular_distance(vertex, verify.ZERO)

class Axis:
    def __init__(self,start):
        self.start=Fraction(start)
        self.is_binding=self.start==verify.START20
        self.radians=verify.radians(self.start)

    @lru_cache(None)
    def coordinate(self,t,n):
        den=32<<t
        if n>=0:
            return self.radians+verify.H.scale(n).over(den)
        return self.radians-verify.H.scale(-n).over(den)

    def compare(self,t,n,vertex):
        """Signe de angle(centre)-angle(sommet), égalités symboliques incluses."""
        val=self.coordinate(t,n)
        v=vertex_angle(vertex)
        if val.hi<v.lo:
            return -1
        if val.lo>v.hi:
            return 1
        if self.is_binding and n==9*(1<<(t-1)) and vertex==CUSP:
            return 0
        raise ArithmeticError(f'Égalité indécidable à t={t}, n={n}, v={vertex}')

    @lru_cache(None)
    def bracket(self,t,n):
        a,b=(1,0),(2,1)
        cap=200<<t
        last_l=last_r=None
        step=0
        while True:
            m=verify.v1.add(a,b)
            if verify.v1.norm(m)>cap:break
            side=self.compare(t,n,m)
            if side>=0 and verify.v1.norm(verify.v1.add(a,m))<=cap:
                last_l=(step,a,b)
            if side<=0 and verify.v1.norm(verify.v1.add(m,b))<=cap:
                last_r=(step,a,b)
            if side==0:break
            if side>0:a=m
            else:b=m
            step+=1
        if last_l is None or last_r is None:return None
        _,v,w=min(last_l,last_r)
        return v,w

    @lru_cache(None)
    def opened(self,t,n):
        pair=self.bracket(t,n)
        if pair is None:return False
        v,w=pair
        return self.compare(t,n-32,v)<=0 and self.compare(t,n+32,w)>=0

    @lru_cache(None)
    def score(self,t,n,s):
        pair=self.bracket(t+s,n<<s)
        if pair is None:return float('inf')
        center=self.coordinate(t,n)
        left=(center-vertex_angle(pair[0])).hi
        right=(vertex_angle(pair[1])-center).hi
        return max(left,right)*(200<<(t+s))

    @lru_cache(None)
    def frontier(self,t,n,end):
        if t==end:return {n}
        out=set()
        for signed in range(-32,33):
            z=2*n+signed
            if self.opened(t+1,z):
                out.update(self.frontier(t+1,z,end))
        return out

    def route(self,W,first_breadth,T=36):
        @lru_cache(None)
        def choice(t,n,end):
            ordered=[]
            for j in range(-32,33):
                z=2*n+j
                if not self.opened(t+1,z):continue
                costs=[self.score(t+1,z,s) for s in range(min(3,end-t))]
                key=(max(costs),sum(costs),j)
                if t==0 and first_breadth:
                    key=(-len(self.frontier(1,z,end)),)+key
                ordered.append((key,j))
            for _,j in sorted(ordered):
                if t+1==end or choice(t+1,2*n+j,end) is not None:
                    return j
            return None
        n=0
        route=[]
        for t in range(T):
            j=choice(t,n,min(T,t+W))
            if j is None:break
            route.append(j)
            n=2*n+j
        return route

def run(horizons):
    output={w:[] for w in horizons}
    for i,start in enumerate(STARTS,1):
        axis=Axis(start)
        for w in horizons:
            route=axis.route(w,first_breadth=(w==3))
            assert len(route)==36,(i,w)
            output[w].append({'start_index':i,'start_deg':start,'signed_probes':route})
        if i%5==0:print('Départs vérifiés',i,flush=True)
        axis.bracket.cache_clear()
        axis.coordinate.cache_clear()
        axis.opened.cache_clear()
        axis.score.cache_clear()
        axis.frontier.cache_clear()
    for w,rows in output.items():
        filename=f'nested_walk_pure_W{w}.json'
        with open(filename,'w') as f:
            json.dump({'B_symbolique':'200*(theta(13/2)-theta0[20])/(sqrt(3)*9/64)','W':w,
                       'breadth_on_first_move':w==3,'T':36,'K':65,'starts':rows},f)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--horizons',nargs='+',type=int,default=[3,4,5,6])
    run(parser.parse_args().horizons)

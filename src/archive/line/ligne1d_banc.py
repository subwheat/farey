#!/usr/bin/env python3
"""Banc fixe 1D du pavage de Farey, arithmétique rationnelle certifiée.

Python 3.9+ sans dépendances. À M = 200*2**t, la hauteur q est au plus
isqrt(M). Les cellules sont les intervalles fermés entre deux voisins de
Farey. Une cellule entière est exigée dans chaque demi-faisceau.
"""
from fractions import Fraction as F
from itertools import chain, count, repeat
from math import gcd, isqrt
from pathlib import Path
import json

class Centre:
    """Compare le centre exact à tout rationnel par ses convergents."""
    def __init__(self, digits=None, rational=None):
        self.rational = rational
        self.digits = iter(digits) if digits is not None else None
        self.a, self.b, self.c, self.d = 0, 1, 1, 0
        self.lo, self.hi = F(0), F(1)
        if rational is not None:
            self.lo = self.hi = rational

    def refine(self):
        digit = next(self.digits)
        self.a, self.b = self.b, digit*self.b + self.a
        self.c, self.d = self.d, digit*self.d + self.c
        if self.c:
            self.lo,self.hi = sorted((F(self.a,self.c), F(self.b,self.d)))

    def compare(self, k):
        if self.rational is not None:
            return (self.rational > k) - (self.rational < k)
        while self.lo < k < self.hi:
            self.refine()
        return 1 if k <= self.lo else -1

    def sign(self, expr):
        a,b = expr
        if not a:
            return (b>0)-(b<0)
        return self.compare(-b/a)*(1 if a>0 else -1)

    def compare_expr(self,x,y):
        return self.sign((x[0]-y[0],x[1]-y[1]))

    def print_value(self, expr, places=8):
        a,b = expr
        sc = 10**places
        def nearest(q):
            return (2*sc*q.numerator+q.denominator)//(2*q.denominator)
        while True:
            p,r = nearest(a*self.lo+b), nearest(a*self.hi+b)
            if p==r:
                return f'{p//sc}.{p%sc:0{places}d}'
            self.refine()

def next_out(prev,cur,Q):
    """Voisin suivant en allant de prev à cur pour la suite de Farey d'ordre Q."""
    if cur in (0,1):
        return None
    k=(Q+prev.denominator)//cur.denominator
    return F(k*cur.numerator-prev.numerator,k*cur.denominator-prev.denominator)

def closest(x,Q):
    """Encadrement par voisins de Farey; pour x rationnel visible, inclut x."""
    l,r=F(0),F(1)
    while l.denominator+r.denominator<=Q:
        z=F(l.numerator+r.numerator,l.denominator+r.denominator)
        s=x.compare(z)
        if s==0:
            def neighbor(v):
                j=(Q-v.denominator)//z.denominator
                return F(v.numerator+j*z.numerator,v.denominator+j*z.denominator)
            return [neighbor(l),z,neighbor(r)]
        if s>0:
            l=z
        else:
            r=z
    return [l,r]

def distance(x,v):
    return (F(1),-v) if x.compare(v)>=0 else (F(-1),v)

def cutoff(x,Q):
    group=closest(x,Q)
    if len(group)==2:
        l,r=group
        group=[next_out(r,l,Q),l,r,next_out(l,r,Q)]
    assert None not in group
    h1=distance(x,group[0]); h2=distance(x,group[-1])
    return (h1 if x.compare_expr(h1,h2)>=0 else h2),group

def inspect(x,Q,h):
    """Parcourt indépendamment les sommets du faisceau et toutes ses arêtes."""
    base=closest(x,Q)
    on=lambda v:v is not None and x.compare_expr(distance(x,v),h)<=0
    def extension(prev,cur):
        out=[]
        while cur is not None and on(cur):
            out.append(cur)
            prev,cur=cur,next_out(prev,cur,Q)
        return out
    vs=list(reversed(extension(base[1],base[0])))
    if len(base)==3 and on(base[1]):
        vs.append(base[1])
    vs+=extension(base[-2],base[-1])
    edges=list(zip(vs,vs[1:]))
    for l,r in edges:
        assert r.numerator*l.denominator-l.numerator*r.denominator==1
        assert l.denominator+r.denominator>Q
    assert len(vs)-len(edges)==bool(vs)
    cr=any(x.compare(r)>=0 for l,r in edges) and any(x.compare(l)<=0 for l,r in edges)
    return cr,len(vs),len(edges)

def run(label,x,B):
    rec=[]
    peak=None
    longest=current=0
    for t in range(1,37):
        M=200<<t;Q=isqrt(M)
        h,group=cutoff(x,Q)
        cost=(M*h[0],M*h[1])
        opened=x.sign((cost[0],cost[1]-B))<=0
        for radius,expected in ((h,True),((F(0),F(B,M)),opened)):
            ok,V,E=inspect(x,Q,radius)
            assert ok==expected
        if t<=5:
            vv=sorted(set(F(p,q) for q in range(1,Q+1) for p in range(q+1) if gcd(p,q)==1))
            left=[v for v in vv if x.compare(v)>=0]
            right=[v for v in vv if x.compare(v)<=0]
            assert (left[-2],right[1])==(group[0],group[-1])
        rec.append({'t':t,'Q':Q,'coeff_x':str(cost[0]),'constante':str(cost[1]),
                    'budget':x.print_value(cost),'ouvert':opened,'V_au_budget_test':V,'E_au_budget_test':E})
        if peak is None or x.compare_expr(cost,peak)>0:
            peak,pt=cost,t
        current=0 if opened else current+1
        longest=max(current,longest)
    return {'centre':label,'ouverts':sum(r['ouvert'] for r in rec),'coupure_max':longest,
            'pic':x.print_value(peak),'t_pic':pt,'niveaux':rec}

def main():
    series=[
        ('[0;1,1,...]',Centre(chain([0],repeat(1)))),
        ('[0;2,2,...]',Centre(chain([0],repeat(2)))),
        ('1/2',Centre(rational=F(1,2))),
        ('[0;1 (8 fois),59,1,1,...]',Centre(chain([0],repeat(1,8),[59],repeat(1)))),
        ('[0;1,2,3,4,...]',Centre(chain([0],count(1))))]
    B=10
    d={'budget_test':B,'M0':200,'niveaux':'t=1..36','coefficient_budget':'B=M*h',
       'series':[run(k,x,B) for k,x in series]}
    Path('ligne1d_banc.json').write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    for r in d['series']:
        print(r['centre'],r['ouverts'],r['coupure_max'],r['pic'],r['t_pic'])

if __name__=='__main__':
    main()

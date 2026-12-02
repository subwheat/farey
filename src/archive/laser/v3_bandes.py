#!/usr/bin/env python3
"""Enveloppes périodiques normalisées de h M_req et M h_min.

Python standard 3.9+. Les formules radicales sont validées dans Q(racine d).
Un second calcul suit le chemin de Farey rationnel d'une couture quadratique.
Les produits de contrôle à profondeur finie sont encadrés rationnellement,
en utilisant z-z³/3 <= arctan(z) <= z. Le paramètre h est en radians.
"""
import argparse
import json
import math
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product


@dataclass(frozen=True)
class Q:
    """a + b racine(d), pour d entier positif non carré."""
    d: int
    a: F
    b: F

    def lift(self, x):
        if isinstance(x, Q):
            if x.d != self.d:
                raise ValueError("Corps différents")
            return x
        return Q(self.d, F(x), F(0))

    def __add__(self, other):
        q = self.lift(other)
        return Q(self.d, self.a+q.a, self.b+q.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(self.d, -self.a, -self.b)

    def __sub__(self, x):
        return self + (-self.lift(x))

    def __rsub__(self, x):
        return self.lift(x)-self

    def __mul__(self, x):
        q = self.lift(x)
        return Q(self.d, self.a*q.a+self.d*self.b*q.b, self.a*q.b+self.b*q.a)

    __rmul__ = __mul__

    def __truediv__(self, x):
        q = self.lift(x)
        n = q.a*q.a-self.d*q.b*q.b
        return self*Q(self.d, q.a/n, -q.b/n)

    def __rtruediv__(self, x):
        return self.lift(x)/self

    def sign(self):
        a, b = self.a, self.b
        def s(z):
            return (z > 0)-(z < 0)
        if not a or not b or s(a)==s(b):
            return s(b) if not a else s(a)
        return s(a)*s(a*a-self.d*b*b)

    def __lt__(self, other):
        return (self-other).sign() < 0

    def __abs__(self):
        return -self if self.sign() < 0 else self

    def bounds(self, places=160):
        scale = 10**places
        low = F(math.isqrt(self.d*scale*scale), scale)
        limits = (self.a+self.b*low, self.a+self.b*(low+F(1,scale)))
        return min(limits), max(limits)

    def value(self):
        return float(self.bounds()[0])

    def exact_pair(self):
        return [str(self.a), str(self.b)]


def cases():
    def r(d):
        return Q(d, F(0), F(1))
    g, s, c, b = (r(d) for d in [5,2,3,13])
    return [
        ('Noble', (1,), [(1+g)/2], ((15+7*g)/2, 20+9*g)),
        ('Argent', (2,), [1+s], (3+11*s/4, 20+57*s/4)),
        ('Cristal', (1,2), [(1+c)/2, 1+c], (3+2*c, 45+26*c)),
        ('Bronze', (3,), [(3+b)/2], (4+17*b/13, F(85,2)+307*b/26)),
    ]


def h_coeff(t, r, k):
    """h coeff = h q_n² g(x)/racine(3), en limite de phase."""
    return max(t.lift(1), (t-k)/(r+k))/(t+r)


def band(digits, tails):
    stages = []
    for i, a in enumerate(digits):
        t = tails[i]
        # Pour une période de longueur 1 ou 2, la récurrence renversée
        # a les mêmes queues ; ceci fixe r à chaque phase du cycle.
        r = 1/tails[i-1]
        r_prev = 1/tails[(i-2)%len(tails)]
        for k in range(a):
            h = h_coeff(t,r,k)
            prev = (h_coeff(t,r,k-1) if k else
                    h_coeff(tails[i-1],r_prev,digits[i-1]-1)/(r*r))
            w = max(2*r+2*k+1,r+a+2)
            if prev < h:
                raise ArithmeticError("Emboîtement des phases violé")
            if h < prev:
                stages.append((h*w*w,prev*w*w))
    return stages


def add(v,w):
    return v[0]+w[0], v[1]+w[1]


def norm(v):
    p,q = v
    return p*p-p*q+q*q


def finite_check(x, digits, start_period=42, end_period=46):
    """Énumération du chemin à partir des racines 1/0 et 2/1.

    Les deux distances à la couture sont comparées dans le corps quadratique
    via tan(delta/2)/racine(3) = |qx-p|/(2px-p-qx+2q).
    """
    def angle_tangent(v):
        p,q=v
        return abs(q*x-p)/((2*p-q)*x+2*q-p)

    length = (end_period+3)*sum(digits)+8
    left,right = (1,0),(2,1)
    rows = []
    for _ in range(length):
        m=add(left,right)
        h=max(angle_tangent(left),angle_tangent(right))
        side=(m[0]-m[1]*x).sign()
        if side>0:
            child=add(left,m)
            left=m
        else:
            child=add(right,m)
            right=m
        rows.append((h,side,norm(child)))
    # L'index initial est sans effet sur les extrema d'un cycle complet.
    first=start_period*sum(digits)
    last=end_period*sum(digits)
    corners=[[],[]]
    for i in range(first,last):
        h=rows[i][0]
        h_old=rows[i-1][0]
        if h==h_old:
            continue
        if not h<h_old:
            raise ArithmeticError("La fente ne se resserre pas.")
        pure={}
        for _,side,n in rows[i:]:
            if side not in pure:
                pure[side]=n
            if len(pure)==2:
                break
        if len(pure)!=2:
            raise ArithmeticError("Prolonger le chemin.")
        m=max(pure.values())
        for corner,h_value in zip(corners,(h,h_old)):
            low,hi=h_value.bounds()
            if not 0<low<1:
                raise ArithmeticError("Augmenter la précision des racines.")
            corner.append((2*m*(low-hi**3),2*m*hi))
    lower=(min(lo for lo,_ in corners[0]),min(hi for _,hi in corners[0]))
    upper=(max(lo for lo,_ in corners[1]),max(hi for _,hi in corners[1]))
    return lower, upper


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--json',default='v3_bandes.json')
    args=cli.parse_args()
    results={}
    for name,digits,tails,expected in cases():
        stages=band(digits,tails)
        lo,hi=min(a for a,_ in stages),max(b for _,b in stages)
        assert (lo,hi)==expected, (name,lo,hi)
        finite=finite_check(3+1/tails[0],digits)
        for bound,target in zip(finite,expected):
            target_lo,target_hi=target.bounds()
            maxi=max(abs(u-v) for u,v in product(bound,(target_lo,target_hi)))
            assert maxi < F(1,10**14), (name,float(maxi))
        total_log_width=sum(math.log(b.value()/a.value()) for a,b in stages)
        def opening_fraction(budget):
            width=sum(max(0.0, math.log(min(b.value(),budget)/a.value())) for a,b in stages)
            return width/total_log_width
        results[name]={
            'periode':list(digits), 'radicande':lo.d,
            'liminf_coefs_a_b':lo.exact_pair(), 'limsup_coefs_a_b':hi.exact_pair(),
            'liminf':lo.value(), 'limsup':hi.value(),
            'taux_dyadiques_par_budget_normalise':{
                str(budget):opening_fraction(budget) for budget in (15,30,40.5,55)},
            'phases_actives_coins':[[a.value(),b.value()] for a,b in stages],
            'verification_chaine':'Extrema aux périodes 42 à 45 vérifiés à 10^-14 près des limites.',
        }
    with open(args.json,'w',encoding='utf-8') as handle:
        json.dump({'normalisation':'h M_req / sqrt(3) ou M h_min / sqrt(3)',
                   'coefficients':'valeur = a + b sqrt(radicande)',
                   'resultats':results},handle,ensure_ascii=False,indent=2)
        handle.write('\n')
    for name,row in results.items():
        print(name,f"{row['liminf']:.12f}",f"{row['limsup']:.12f}")


if __name__=='__main__':
    main()

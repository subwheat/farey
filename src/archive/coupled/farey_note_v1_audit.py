#!/usr/bin/env python3
"""Annexe numérique de la note V1. Seuils A→B pour six centres, Python 3.9+.

python3 farey_note_v1_audit.py
python3 farey_note_v1_audit.py --zooms 120 --m0 100 --detail
Les comparaisons sont faites avec des intervalles rationnels arrondis vers
l'extérieur. Les valeurs affichées de hM sont arrondies. --detail donne
chaque seuil et les deux médiantes des branches pures qui l'atteignent.
"""
import argparse
import math
from dataclasses import dataclass
from decimal import Decimal, localcontext
from itertools import groupby
from fractions import Fraction

S = 1  # échelle commune, fixée une fois par calcul


def up(n, d):
    return -((-n)//d)


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __add__(self, b):
        return I(self.lo+b.lo, self.hi+b.hi)

    def __sub__(self, b):
        return I(self.lo-b.hi, self.hi-b.lo)

    def __mul__(self, b):
        corners = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(corners)//S, up(max(corners), S))

    def div(self, b):
        if b.lo <= 0:
            raise ArithmeticError("La division exige un dénominateur strictement positif.")
        return self*I(S*S//b.hi, up(S*S, b.lo))

    def over(self, n):
        return I(self.lo//n, up(self.hi, n))

    def scale(self, n):
        if n < 0:
            raise ValueError("Le multiplicateur entier doit être positif ou nul.")
        return I(n*self.lo, n*self.hi)


def integer(n):
    return I(n*S, n*S)


def root(n):
    v = math.isqrt(n*S*S)
    return I(v, v+(v*v < n*S*S))


def atan_inv(d):
    """Série alternée de atan(1/d), reste borné par le premier terme omis."""
    x = integer(1).over(d)
    x2, power, acc, k = x*x, x, integer(0), 0
    while True:
        term = power.over(2*k+1)
        if term.hi <= 1:
            return I(acc.lo-term.hi, acc.hi+term.hi)
        acc = acc+term if k%2 == 0 else acc-term
        power, k = power*x2, k+1


def constants():
    pi = atan_inv(5).scale(16)-atan_inv(239).scale(4)
    # Somme de 1/k!, avec le reste strictement inférieur à 2/k!
    # lorsque k est le premier indice omis et k >= 2.
    term, total, k = integer(1), integer(1), 0
    while True:
        k += 1
        term = term.over(k)
        if term.hi <= 1:
            break
        total = total+term
    return pi, I(total.lo, total.hi+2*term.hi)


def tan_interval(x):
    """Les arguments de ce laboratoire sont dans [0,1] radian."""
    if not 0 <= x.lo <= x.hi <= S:
        raise ValueError("Argument hors du domaine certifié du développement.")
    sin_term, cos_term = x, integer(1)
    sine, cosine, x2, k = x, cos_term, x*x, 0
    while True:
        k += 1
        sin_term = (sin_term*x2).over((2*k)*(2*k+1))
        cos_term = (cos_term*x2).over((2*k-1)*(2*k))
        if max(sin_term.hi, cos_term.hi) <= 1:
            sine = I(sine.lo-sin_term.hi, sine.hi+sin_term.hi)
            cosine = I(cosine.lo-cos_term.hi, cosine.hi+cos_term.hi)
            return sine.div(cosine)
        sine = sine-sin_term if k%2 else sine+sin_term
        cosine = cosine-cos_term if k%2 else cosine+cos_term


def cf_prefix(x, length=18):
    """Arrêt si une partie entière ne peut plus être certifiée."""
    digits = []
    for _ in range(length):
        a = x.lo//S
        if a != x.hi//S or x.lo == a*S:
            break
        digits.append(a)
        x = integer(1).div(x-integer(a))
    return digits


def cmp_slope(v, bound):
    p, q = v
    if p*S > q*bound.hi:
        return 1
    if p*S < q*bound.lo:
        return -1
    raise ArithmeticError("Comparaison indécidable aux bornes de précision choisies.")


def norm(v):
    p,q = v
    return p*p-p*q+q*q


def add(u,v):
    return (u[0]+v[0], u[1]+v[1])


def crossing(center, low, high):
    """Les pentes décroissent quand l'angle croît dans le secteur AB.

    On quitte la boucle quand la prochaine médiante de couture a une norme
    supérieure aux deux témoins. Tout descendant a une norme plus grande.
    """
    a,b = (1,0),(2,1)
    best = {}
    while True:
        m = add(a,b)
        if len(best) == 2 and norm(m) > max(best['A'][0], best['B'][0]):
            return max(best['A'][0],best['B'][0]), best
        fits = cmp_slope(a, high) < 0 and cmp_slope(b, low) > 0
        if cmp_slope(m, center)>0:
            side, child = 'A', add(a,m)
            a = m
        else:
            side, child = 'B', add(m,b)
            b = m
        if fits and (side not in best or norm(child) < best[side][0]):
            best[side] = norm(child), child


def brute(center, low, high, cap):
    """Triangulation par médiantes, puis recherche dans le graphe d'adjacence."""
    stack = [((1,0),(2,1))]
    tags, owners = [], {}
    vertices, edges = set(), []
    while stack:
        a,b = stack.pop()
        if cmp_slope(a,low)<0 or cmp_slope(b,high)>0:
            continue
        a_inside = cmp_slope(a,high)<0
        b_inside = cmp_slope(b,low)>0
        if a_inside:
            vertices.add(a)
        if b_inside:
            vertices.add(b)
        if a_inside and b_inside:
            edges.append((a,b))
        m = add(a,b)
        if norm(m)>cap:
            continue
        stack.extend(((a,m),(m,b)))
        if a_inside and b_inside:
            idx = len(tags)
            tags.append('B' if cmp_slope(a,center)<0 else
                        'A' if cmp_slope(b,center)>0 else 'T')
            for edge in ((a,m),(m,b),(a,b)):
                owners.setdefault(edge,[]).append(idx)
    # Euler du primal induit, orphelines et sommets isolés compris.
    primal = {v: [] for v in vertices}
    for a,b in edges:
        primal[a].append(b)
        primal[b].append(a)
    unseen = vertices.copy()
    components = 0
    while unseen:
        components += 1
        pending = [unseen.pop()]
        while pending:
            for v in primal[pending.pop()]:
                if v in unseen:
                    unseen.remove(v)
                    pending.append(v)
    if len(vertices)-len(edges)+len(tags) != components:
        raise AssertionError("Contrôle d'Euler du primal en échec.")
    graph = [[] for _ in tags]
    for adj in owners.values():
        if len(adj)==2:
            i,j = adj
            graph[i].append(j)
            graph[j].append(i)
    visit = [i for i,t in enumerate(tags) if t=='A']
    seen = set(visit)
    while visit:
        idx = visit.pop()
        if tags[idx]=='B':
            return True
        for other in graph[idx]:
            if other not in seen:
                seen.add(other)
                visit.append(other)
    return False


def ac(bits, lag):
    """Même estimateur que v1 : moyenne globale et n-lag paires."""
    n, total = len(bits), sum(bits)
    if lag >= n or total in (0, n):
        return None
    cov = sum((n*a-total)*(n*b-total) for a,b in zip(bits,bits[lag:]))
    return Fraction(cov, (n-lag)*total*(n-total))


def centre_par_cylindre(chiffre):
    """Encadre la pente [3; a1, a2, ...] par les extrémités d'un cylindre.

    Chaque fraction continue de la forme [3; a1,...,aj, ...] est comprise
    entre p_j/q_j et (p_j+p_{j-1})/(q_j+q_{j-1}). Le cylindre est raffiné
    jusqu'à une largeur sous 1/S. Les valeurs des termes futurs sont inutiles.
    """
    p, q = 3, 1
    ancien_p, ancien_q = 1, 0
    indice = 1
    while q * (q + ancien_q) < S:
        a = chiffre(indice)
        p, ancien_p = a*p+ancien_p, p
        q, ancien_q = a*q+ancien_q, q
        indice += 1
    num, den = p+ancien_p, q+ancien_q
    return I(min(p*S//q,num*S//den),max(up(p*S,q),up(num*S,den)))


def audit_pic_10e(pi, e):
    """Audit du coefficient continu et de la phase à R30, côte à côte."""
    one, sqrt3 = integer(1), root(3)
    t = tan_interval((pi*e).over(36))
    v, u, a = (12385,3034), (94504,23151), 59
    w = tuple(b+(a+2)*c for b,c in zip(v,u))
    tv = sqrt3.scale(v[1]).over(2*v[0]-v[1])
    ecart = t-tv
    assert ecart.hi < 0 or ecart.lo > 0
    ecart = ecart if ecart.lo > 0 else I(-ecart.hi,-ecart.lo)
    z = ecart.div(one+t*tv)  # tan(d_v/2)>0
    assert z.hi < S
    # Pour z petit : z-z³/3 < atan(z) < z. Suffisant pour certifier
    # tous les arrondis imprimés ci-dessous.
    zmin = z-(z*z*z).over(3)
    dv = I(2*zmin.lo,2*z.hi)
    h30 = pi.over(6<<29)
    scale_peak = sqrt3.scale((a+2)**2*u[1]).over(v[1])
    def affiche(nom, interval, decimals):
        pas = 10**decimals
        low = (2*interval.lo*pas+S)//(2*S)
        high = (2*interval.hi*pas+S)//(2*S)
        if low != high:
            raise ArithmeticError(f"Arrondi non certifié pour {nom}.")
        print(nom, format(Decimal(low)/pas,f'.{decimals}f'))
    print("Couture 10e°, pic R30 :")
    affiche("  Distance au convergent exclu (rad)", dv, 18)
    affiche("  Produit distance × norme de w", dv.scale(norm(w)), 6)
    affiche("  Terme universel de premier ordre", scale_peak, 6)
    # Résoudre x=(t_cf*p_u+p_v)/(t_cf*q_u+q_v) pour le quotient complet.
    x = (one+sqrt3.div(t)).over(2)
    num = integer(v[0])-x.scale(v[1])
    den = x.scale(u[1])-integer(u[0])
    if den.hi < 0:
        num, den = I(-num.hi,-num.lo), I(-den.hi,-den.lo)
    t_cf = num.div(den)
    r = integer(v[1]).over(u[1])
    denom = integer(a+2)
    correction = (denom+r).div(denom)
    corrected = scale_peak*correction*correction*t_cf.div(t_cf+r)
    affiche("  Terme avec les deux corrections de fraction continue", corrected, 6)
    phase = h30.div(dv)
    affiche("  Phase dyadique", phase, 9)
    affiche("  Prédiction de premier ordre au zoom R30", phase*scale_peak, 6)
    affiche("  Prédiction corrigée au zoom R30", phase*corrected, 6)
    affiche("  Coût observé au zoom R30", h30.scale(norm(w)), 6)


def run(levels, budget, detail):
    pi, e = constants()
    one, sqrt3 = integer(1), root(3)
    def slope(tan_half):
        return (one+sqrt3.div(tan_half)).over(2)
    def tangent(slope_center):
        return sqrt3.div(slope_center.scale(2)-one)
    noble = (integer(5)+root(5)).over(2)
    centers = [('Noble',tangent(noble)), ('Cristal',tangent(integer(2)+sqrt3)),
               ('60°/π',tan_interval(one.over(6))), ('10e°',tan_interval((pi*e).over(36)))]
    # a_0=3. Les indices des quotients partiels commencent à 1.
    def aux_puissances_de_deux(j):
        return 2 if j & (j-1) == 0 else 1
    def aux_entiers_doubles(j):
        return 2+(j-1)//2
    centers.extend([
        ('Borné apériodique', tangent(centre_par_cylindre(aux_puissances_de_deux))),
        ('Chiffres doublés', tangent(centre_par_cylindre(aux_entiers_doubles))),
    ])
    widths = [pi.over(6 << (k-1)) for k in range(2,levels+2)]
    shifts = [tan_interval(h.over(2)) for h in widths]
    for name,t in centers:
        bits, costs = [], []
        x = slope(t)
        for k,(h,d) in enumerate(zip(widths,shifts),2):
            low = slope((t+d).div(one-t*d))
            high = slope((t-d).div(one+t*d))
            threshold, branches = crossing(x,low,high)
            if k<=4:
                if brute(x,low,high,threshold-1) or not brute(x,low,high,threshold):
                    raise AssertionError((name,k,threshold))
            bit = int(threshold <= budget << (k-1))
            bits.append(bit)
            # Vérifie que l'affichage à 6 décimales est déterminé par les bornes.
            scale_out = 10**6
            lower = (2*h.lo*threshold*scale_out+S)//(2*S)
            upper = (2*h.hi*threshold*scale_out+S)//(2*S)
            if lower != upper:
                raise ArithmeticError("Arrondi de hM encore indéterminé.")
            costs.append(lower)
            if detail:
                print(name, 'R'+str(k), 'M='+str(threshold), 'A='+str(branches['A'][1]),
                      'B='+str(branches['B'][1]), 'hM='+format(Decimal(lower)/scale_out,'f'),
                      'bit='+str(bit))
        longest = max((sum(1 for _ in seq) for b,seq in groupby(bits) if b==0),default=0)
        print(name, ''.join(map(str,bits)))
        print('  Début de la fraction continue :', cf_prefix(x))
        print(f"  OUI {sum(bits)}/{levels} ; coût min {min(costs)/1e6:.6f},"
              f" max {max(costs)/1e6:.6f} à R{costs.index(max(costs))+2} ;"
              f" coupure maximale {longest}.")
        lag19 = ac(bits,19)
        if lag19 is not None:
            matches = sum(a==b for a,b in zip(bits,bits[19:]))
            peak = max(range(1,min(29,len(bits)-2)+1),key=lambda j: abs(ac(bits,j)))
            print(f"  AC(19) = {lag19} ; accords à 19 : {matches}/{len(bits)-19} ;"
                  f" pic en valeur absolue : {ac(bits,peak)} à {peak}.")
    audit_pic_10e(pi,e)
    print(f"Seuils certifiés : {len(centers)*levels}. Triangulations avec test de traversée et Euler : {2*len(centers)*min(levels,3)}.")


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zooms',type=int,default=60)
    parser.add_argument('--m0',type=int,default=100)
    parser.add_argument('--detail',action='store_true')
    args = parser.parse_args()
    if args.zooms<1 or args.m0<1:
        parser.error('zooms et m0 doivent être positifs')
    S = 10**(50+(args.zooms*31)//100)
    with localcontext() as ctx:
        ctx.prec = 40
        run(args.zooms,args.m0,args.detail)

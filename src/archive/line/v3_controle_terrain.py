#!/usr/bin/env python3
"""Rejoue les mêmes faisceaux sur trois terrains unidimensionnels.

Exécuter à côté de ligne1d_banc.py, ligne1d_pilotage.json et v3_densite.py.
Les fractions, les bornes du centre de Liouville et tous les prédicats de
traversée sont exacts. Un centre fixé à un sommet appartient aux deux rives.
"""
import argparse
from fractions import Fraction
from itertools import chain, count, repeat
import json
from math import factorial, gcd, isqrt
from pathlib import Path

from ligne1d_banc import Centre, cutoff, distance, inspect
from v3_densite import farey_intervals


class Liouville(Centre):
    """x = somme, n>=1, de 10^(-n!); encadrements stricts à chaque étape."""
    def __init__(self):
        super().__init__()
        self.n = 0
        self.lo = Fraction(0)
        self.hi = Fraction(1)

    def refine(self):
        self.n += 1
        self.lo += Fraction(1, 10 ** factorial(self.n))
        next_term = Fraction(1, 10 ** factorial(self.n + 1))
        self.hi = self.lo + 2 * next_term


FIXED = [
    ('or', lambda: Centre(chain([0], repeat(1)))),
    ('argent', lambda: Centre(chain([0], repeat(2)))),
    ('demi', lambda: Centre(rational=Fraction(1, 2))),
    ('un_seul_59', lambda: Centre(chain([0], repeat(1, 8), [59], repeat(1)))),
    ('quotients_croissants', lambda: Centre(chain([0], count(1)))),
    ('liouville', Liouville),
]
TERRAINS = ('farey', 'uniforme_pas_1_sur_M', 'uniforme_effectif_apparie')


def floor_upper_linear(x, multiplier, intercept):
    """Partie entière de multiplier*x+intercept."""
    while True:
        a, b = sorted((multiplier*x.lo+intercept, multiplier*x.hi+intercept))
        left = a.numerator // a.denominator
        right = b.numerator // b.denominator
        if left == right:
            return left
        x.refine()


def uniform_observation(x, d, radius):
    floor_mid = floor_upper_linear(x, d, 0)
    ceil_mid = -floor_upper_linear(x, -d, 0)
    low = max(0, -floor_upper_linear(x, -d, d*radius))
    high = min(d, floor_upper_linear(x, d, d*radius))
    vertices = max(0, high-low+1)
    edges = max(0, vertices-1)
    # Deux bornes consécutives dans chaque demi-fenêtre fermée.
    has_left = min(high, floor_mid)-low >= 1
    has_right = high-max(low, ceil_mid) >= 1
    traversed = has_left and has_right

    # Contrôle indépendant avec les deux cellules les plus proches du centre.
    a, b = floor_mid-1, ceil_mid+1
    assert 0 <= a < b <= d, 'Centre trop proche d’un bord pour ce banc.'
    endpoints_inside = all(
        x.compare_expr(distance(x, Fraction(k, d)), (0, radius)) <= 0
        for k in (a,b))
    assert traversed == endpoints_inside
    assert vertices-edges == bool(vertices)
    return {'ouvert': traversed, 'V': vertices, 'E': edges}


def brute_farey(x, qmax, radius):
    vs = sorted({Fraction(p, q) for q in range(1, qmax+1) for p in range(q+1)
                 if gcd(p, q) == 1 and x.compare_expr(distance(x, Fraction(p,q)), (0,radius)) <= 0})
    left = sum(x.compare(v) >= 0 for v in vs)
    right = sum(x.compare(v) <= 0 for v in vs)
    return left >= 2 and right >= 2, len(vs), max(0,len(vs)-1)


def farey_observation(x, qmax, radius, brute):
    ok, v, e = inspect(x, qmax, (0, radius))
    required, _ = cutoff(x, qmax)
    assert (x.compare_expr(required, (0, radius)) <= 0) == ok
    if brute:
        assert (ok,v,e) == brute_farey(x, qmax, radius)
    assert v-e == bool(v)
    return {'ouvert': ok, 'V': v, 'E': e}


def summarize(rows, terrain):
    bits = ''.join('1' if row[terrain]['ouvert'] else '0' for row in rows)
    return {'ouverts': bits.count('1'),
            'max_coupure': max(map(len, bits.split('1'))),
            'bits': bits}


def replay(slug, centers, budget, trace=None):
    rows = []
    for t in range(1, 37):
        x = next(centers)
        m = 200 << t
        qmax = isqrt(m)
        d = farey_intervals(qmax)
        radius = Fraction(budget, m)
        assert x.compare(radius)>0 and x.compare(1-radius)<0
        row = {'t': t, 'M': m, 'Q': qmax, 'D_apparie': d, 'h': str(radius),
               'farey': farey_observation(x, qmax, radius, t<=5),
               'uniforme_pas_1_sur_M': uniform_observation(x, m, radius),
               'uniforme_effectif_apparie': uniform_observation(x, d, radius)}
        if trace is not None:
            step = trace[t-1]
            assert step['t']==t and str(x.rational)==step['centre']
            assert (row['farey']['V'],row['farey']['E'])==(step['V'],step['E'])
            row['centre'] = step['centre']
            row['sonde_signee'] = step['sonde_signee']
        rows.append(row)
    return {'axe': slug, 'B': budget,
            'synthese': {terrain: summarize(rows, terrain) for terrain in TERRAINS},
            'niveaux': rows}


def make_data(pilot_path):
    runs = []
    for budget in (2,10):
        for slug, make in FIXED:
            runs.append(replay(slug, repeat(make()), budget))

    original = json.loads(pilot_path.read_text(encoding='utf-8'))
    assert original['B']==10 and original['K']==65 and len(original['niveaux'])==36
    cur = Fraction(original['centre_initial'])
    for t,step in enumerate(original['niveaux'],1):
        j=step['sonde_signee']
        assert type(j) is int and abs(j)<=32
        nxt=Fraction(step['centre'])
        assert nxt-cur == j*Fraction(10,32*(200<<t))
        cur=nxt
    centers = (Centre(rational=Fraction(s['centre'])) for s in original['niveaux'])
    runs.append(replay('pilotage_de_5_sur_8_vers_or', centers, 10, original['niveaux']))

    assert all(r['synthese']['uniforme_pas_1_sur_M']['ouverts'] == 36 for r in runs)
    assert all(r['synthese']['uniforme_effectif_apparie']['ouverts'] == (36 if r['B']==10 else 0)
               for r in runs)
    for t in range(1,37):
        m=200<<t
        d=farey_intervals(isqrt(m))
        assert 2*d<m and 10*d>=2*m
    n=len(runs)*36*len(TERRAINS)
    return {'protocole':'V3-controle-terrain-1D',
            'description':'Fenêtres identiques rejouées sur trois terrains. Les centres fixes ont B=2 et 10; le pilote existant à B=10 conserve tous ses centres rationnels exacts.',
            'terrains':{'farey':'Fractions irréductibles sur [0,1] de dénominateur <=Q=floor(sqrt(M)).',
                        'uniforme_pas_1_sur_M':'j/M, 0<=j<=M.',
                        'uniforme_effectif_apparie':'j/D, 0<=j<=D, D=sum(phi(q),q=1..Q). Même nombre total de sommets et même longueur de secteur que Farey.'},
            'axes':{'or':'[0;1,1,...]','argent':'[0;2,2,...]','demi':'1/2',
                    'un_seul_59':'[0;huit fois 1,59,1,1,...]',
                    'quotients_croissants':'[0;1,2,3,...]',
                    'liouville':'somme de 10^(-n!) pour n >= 1',
                    'pilotage_de_5_sur_8_vers_or':'Pilotage original à 65 sondes, cible (sqrt(5)-1)/2; lecture de la trajectoire rationnelle de ligne1d_pilotage.json.'},
            'comparaisons_de_terrains':len(runs)*36, 'etats_avec_Euler':n,
            'enumerations_Farey_independantes':len(runs)*5, 'series':runs}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pilotage',type=Path,default=Path('ligne1d_pilotage.json'))
    parser.add_argument('--sortie',type=Path,default=Path('v3_controle_terrain.json'))
    args=parser.parse_args()
    data=make_data(args.pilotage)
    args.sortie.write_text(json.dumps(data,indent=1,ensure_ascii=False)+'\n',encoding='utf-8')
    for rec in data['series']:
        print(rec['B'],rec['axe'],*[rec['synthese'][k]['ouverts'] for k in TERRAINS],
              rec['synthese']['farey']['max_coupure'])
    print(data['etats_avec_Euler'],'contrôles Euler ;',data['enumerations_Farey_independantes'],'énumérations brutes.')


if __name__=='__main__':
    main()

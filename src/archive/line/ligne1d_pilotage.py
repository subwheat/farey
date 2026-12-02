"""Pilotage emboîté sur la droite de Farey, de 5/8 vers (sqrt(5)-1)/2.

Exécuter avec Python 3.9+ à côté de ligne1d_banc.py.
Chaque choix de sonde est déterminé par des comparaisons rationnelles sur la cible.
"""
import json
from fractions import Fraction
from itertools import chain, repeat
from math import isqrt
from pathlib import Path
from ligne1d_banc import Centre, distance, inspect

def main():
    target = Centre(chain([0], repeat(1)))
    center = Fraction(5, 8)
    budget = Fraction(10)
    result = []
    for t in range(1,37):
        M = 200 << t
        h = budget/M
        candidates = [(j, center + h * j/32) for j in range(-32,33)]
        j, new = candidates[0]
        for probe, point in candidates[1:]:
            if target.compare_expr(distance(target, point),distance(target,new)) < 0:
                j,new=probe,point
        assert abs(new-center) <= h
        assert target.compare_expr(distance(target,new), (Fraction(0),h/64))<=0
        src=Centre(rational=new)
        opened,V,E=inspect(src,isqrt(M),(Fraction(0),h))
        assert opened and V-E==1
        result.append({'t':t,'sonde_signee':j,'centre':str(new),'V':V,'E':E})
        center=new
    Path('ligne1d_pilotage.json').write_text(json.dumps({'centre_initial':'5/8','cible':'(sqrt(5)-1)/2','B':10,'K':65,'ouverts':len(result),'niveaux':result},indent=2)+'\n')
    print(len(result), 'niveaux emboîtés, ouverts et contrôlés par Euler.')
if __name__=='__main__':
    main()

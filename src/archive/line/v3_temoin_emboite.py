#!/usr/bin/env python3
"""Rejoue les 468 fenêtres de la V3 sur un terrain de même effectif et à sommets emboîtés.

Le terrain contient la grille de N=45·2^t intervalles et le milieu de S-N
cellules réparties sur celle-ci, S étant le nombre d'intervalles de Farey.
Les milieux ajoutés au niveau t appartiennent à la grille de base en t+1.
Python 3.9+, bibliothèque standard. Lancer après v3_controle_terrain.py.
"""
from fractions import Fraction
from pathlib import Path
import json
from ligne1d_banc import Centre
from v3_controle_terrain import FIXED, floor_upper_linear
from v3_densite import farey_intervals


def has_midpoint(i, base, added):
    """La somme des indicatrices sur i=0,...,base-1 vaut exactement added."""
    return (i + 1) * added // base > i * added // base


def check_window(x, h, level, count):
    base = 45 << level
    added = count - base
    assert 0 <= added < base
    first = max(0, floor_upper_linear(x, base, -base*h)-1)
    last = min(base, floor_upper_linear(x, base, base*h)+1)
    points = []
    for i in range(first, last+1):
        left = Fraction(i, base)
        if x.compare(left-h) >= 0 and x.compare(left+h) <= 0:
            points.append(left)
        if i < base and has_midpoint(i, base, added):
            mid = Fraction(2*i+1, 2*base)
            if x.compare(mid-h) >= 0 and x.compare(mid+h) <= 0:
                points.append(mid)
    left_count = sum(x.compare(point) >= 0 for point in points)
    right_count = sum(x.compare(point) <= 0 for point in points)
    edges = list(zip(points,points[1:]))
    for left,right in edges:
        assert 0 < right-left <= Fraction(1,base)
    assert len(points) - len(edges) == bool(points)
    return {'ouvert':left_count>=2 and right_count>=2,'V':len(points),'E':len(edges)}


def run():
    source = json.loads(Path('v3_controle_terrain.json').read_text())
    factories = dict(FIXED)
    output = []
    for series in source['series']:
        rows = []
        center = factories[series['axe']]() if series['axe'] in factories else None
        for row in series['niveaux']:
            x=center if center is not None else Centre(rational=Fraction(row['centre']))
            count=farey_intervals(row['Q'])
            assert count == row['D_apparie']
            r=check_window(x,Fraction(row['h']),row['t'],count)
            assert r['ouvert'] == (series['B']==10)
            rows.append({'t':row['t'],**r})
        output.append({'axe':series['axe'],'B':series['B'],'ouverts':sum(z['ouvert'] for z in rows),'niveaux':rows})
    result={'base':'45*2^t','effectif':'S(Q)+1 = effectif de Farey','budget_suffisant_2M_sur_base':'80/9','etats_avec_Euler':sum(len(z['niveaux']) for z in output),'series':output}
    Path('v3_temoin_emboite.json').write_text(json.dumps(result,indent=1,ensure_ascii=False)+'\n',encoding='utf-8')
    print(result['etats_avec_Euler'], 'états vérifiés')
    for b in (2,10):
        print(b,sum(z['ouverts'] for z in output if z['B']==b))
if __name__=='__main__':
    run()

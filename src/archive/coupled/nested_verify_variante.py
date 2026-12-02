#!/usr/bin/env python3
"""Reconstruit le trajet mixte du départ 15 vers le centre final enregistré.

Son centre a été trouvé en explorant les centres accessibles puis en cherchant
un préfixe avec un quotient ≥ 3 à partir de a3. Pour reproduire le témoin,
cette version n'a besoin que de l'indice du centre final. Elle vérifie aussi
par triangulation tous les états conservés. Aucune graine ni code compilé.
"""
from fractions import Fraction
import json
from pathlib import Path

import nested_verify as v

START_INDEX = 15
FINAL = -262584057091
T = 36


def main():
    data=json.loads(Path('nested_walk_iso_W4.json').read_text())
    row=data['starts'][START_INDEX-1]
    start=Fraction(row['start_deg'])
    frontier={0}
    ancestors=[]
    for level in range(1,T+1):
        # Indices en n/2^t, la portée maximale des pas restants vaut
        # 32*(2^(T-t)-1) en indices terminaux.
        weight=1<<(T-level)
        reach=32*(weight-1)
        lo=-((reach-FINAL)//weight)
        hi=(FINAL+reach)//weight
        available={}
        for z in range(lo,hi+1):
            parent=next((n for n in range(z//2-16,z//2+17)
                         if abs(z-2*n)<=32 and n in frontier),None)
            if parent is not None and v.triangulate(start,level,z)[0]:
                available[z]=parent
        if not available:
            raise AssertionError(f'Arrêt au niveau {level}')
        ancestors.append(available)
        frontier=set(available)
    assert FINAL in frontier
    coord=FINAL
    probes=[]
    for history in reversed(ancestors):
        parent=history[coord]
        probes.append(coord-2*parent)
        coord=parent
    assert coord==0
    row['signed_probes']=list(reversed(probes))
    prefix=v.common_prefix(start,T,FINAL)
    assert prefix[17]==3
    data['W']='libre'
    data['offline']=True
    data['observation']='Variante de faisabilité. Seul le trajet 15 a été remplacé par une recherche dans les centres accessibles. Les trajets des autres départs reprennent les témoins W4.'
    Path('nested_verify_autre_candidat.json').write_text(json.dumps(data,ensure_ascii=False))
    print(START_INDEX, FINAL, prefix)


if __name__=='__main__':
    main()

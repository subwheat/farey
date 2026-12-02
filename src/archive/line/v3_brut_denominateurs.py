#!/usr/bin/env python3
"""Vérifie tous les dénominateurs de toutes les fenêtres Farey du contrôle 1D.

Usage : python3 v3_brut_denominateurs.py ; nécessite g++ avec __int128.
Les résultats attendus ne sont lus qu'après le balayage indépendant.
"""
import json
from fractions import Fraction
from itertools import repeat
from math import isqrt
from pathlib import Path
import subprocess
import tempfile

from ligne1d_banc import Centre
from v3_controle_terrain import FIXED

S = 1 << 96


def describe(x, shift):
    if x.rational is not None:
        exact = x.rational + shift
        if max(exact.numerator,exact.denominator).bit_length() > 96:
            raise ValueError('Dépassement potentiel du domaine 128 bits')
        lo = (exact*S).__floor__()
        hi = (exact*S).__ceil__()
        return (lo,hi,exact.numerator,exact.denominator)
    while True:
        lo = ((x.lo+shift)*S).__floor__()
        hi = ((x.hi+shift)*S).__ceil__()
        if hi-lo==1:
            return (lo,hi,0,0)
        x.refine()


def encode(x, budget, level):
    cap=200<<level
    r=Fraction(budget,cap)
    fields=[isqrt(cap)]
    for delta in (-r,0,r):
        fields.extend(describe(x,delta))
    return ' '.join(map(str,fields))


def main():
    pilot=json.loads(Path('ligne1d_pilotage.json').read_text())
    entries=[]
    for b in (2,10):
        entries.extend((slug,b,repeat(factory())) for slug,factory in FIXED)
    entries.append(('pilotage_de_5_sur_8_vers_or',10,(Centre(rational=Fraction(s['centre'])) for s in pilot['niveaux'])))
    payload=[]
    tags=[]
    for slug,b,centers in entries:
        for level in range(1,37):
            payload.append(encode(next(centers),b,level))
            tags.append((slug,b,level))
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'verification'
        subprocess.run(['g++','-O3','-std=c++17','v3_brut_denominateurs.cpp','-o',str(binary)],check=True)
        result=subprocess.run([str(binary)],input='\n'.join(payload)+'\n',text=True,capture_output=True,check=True)
    lines=result.stdout.splitlines()
    assert len(lines)==len(tags)
    original=json.loads(Path('v3_controle_terrain.json').read_text())
    expected={(a['axe'],a['B'],v['t']):v['farey'] for a in original['series'] for v in a['niveaux']}
    counts=[]
    for tag,line in zip(tags,lines):
        v,e,opened=map(int,line.split())
        checked={'V':v,'E':e,'ouvert':bool(opened)}
        assert checked==expected[tag],(tag,checked,expected[tag])
        counts.append({'axe':tag[0],'B':tag[1],'t':tag[2],**checked})
    d={'methode':'Tous les q entiers de 1 à floor(sqrt(M)). Pour chaque q, crible des numérateurs dans la fenêtre fermée par encadrements rationnels, puis pgcd, tri des fractions, vérification des voisins et des cellules pures.',
       'fenetres':len(tags),'denominateurs_testes':sum(isqrt(200<<level) for _,_,level in tags),
       'coincidences_avec_controle_principal':len(tags),'resultats':counts}
    Path('v3_brut_denominateurs.json').write_text(json.dumps(d,indent=1,ensure_ascii=False)+'\n')
    print(d['fenetres'],'fenêtres,',d['denominateurs_testes'],'dénominateurs contrôlés.')
if __name__=='__main__':
    main()

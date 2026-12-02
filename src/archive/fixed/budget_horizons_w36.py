#!/usr/bin/env python3
"""Seuils de budget pour les politiques minimax W=3..6 sur une grille de K sondes.

Usage : python3 budget_horizons_w36.py
Dépendances : controle_laser_apparie_v3.py, farey_tail_and_laser_v3.py,
controle_intervalles_v3.py, farey_note_v1_audit.py (bibliothèque standard).

Les décisions utilisent les conventions du banc V2. Le certificat recalcule
les angles réellement réalisables comme des multiples rationnels de pi et
certifie les maxima, puis la dichotomie, par intervalles à arrondi extérieur.
"""
import argparse
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path
import random

import controle_laser_apparie_v3 as terrain
import controle_intervalles_v3 as audit

v1 = audit.v1
PI, _ = v1.constants()
H0 = terrain.ref.PI_D/12
T = 36


def bracket_threshold(lo_peak, hi_peak):
    """Dichotomie sur le verdict monotone « tous les coûts sont ≤ B »."""
    lo, hi = 0, v1.S
    while hi < hi_peak:
        hi *= 2
    steps = 0
    while hi-lo > v1.S//10**12:
        midpoint = (lo+hi)//2
        if midpoint >= hi_peak:
            hi = midpoint
        elif midpoint < lo_peak:
            lo = midpoint
        else:
            # Cas théorique où la dichotomie rencontrerait l'enclos de calcul.
            lo, hi = max(lo,lo_peak-1), min(hi,hi_peak)
            break
        steps += 1
    def show(v):
        return format(Decimal(v)/Decimal(v1.S), 'f')
    return {'borne_fermee_non_suffisante': show(lo), 'borne_suffisante': show(hi),
            'iterations_apres_encadrement': steps}


@lru_cache(maxsize=50000)
def cost_interval(pi_fraction, t):
    angle = PI.scale(pi_fraction.numerator).over(pi_fraction.denominator)
    c = audit.minimal_cost(angle,200<<t)
    if c is None:
        raise ValueError(f'Aucune traversée à la résolution du niveau {t}.')
    return c.lo,c.hi


def analyze_subset(costs, first_t):
    pool = ((lo,hi,i,t) for i,seq in enumerate(costs,1)
            for t,(lo,hi) in enumerate(seq) if t>=first_t)
    all_records = list(pool)
    lo_peak,i,t = max((lo,i,t) for lo,hi,i,t in all_records)
    hi_peak = max(hi for lo,hi,i,t in all_records)
    return {'maximum_reduit': lo_peak/v1.S, 'trajet_critique_base_1':i, 'niveau_critique':t,
            'centres_au_dessus_du_plafond_noble': sum(lo / v1.S > (20+9*math.sqrt(5)) for lo,_,_,_ in all_records),
            'dichotomie': bracket_threshold(lo_peak,hi_peak)}


def evaluate(K, W, starts):
    rng = random.Random(712)
    paths=[]
    certified=[]
    for start in starts:
        center=Decimal(start)*terrain.ref.PI_D/180
        pi_part=Fraction(start)/180
        row, math_row, offsets=[],[],[]
        for t in range(T):
            M=200<<t
            f=terrain.physical_cost(M,center)
            c=cost_interval(pi_part,t)
            assert math.isclose(f,c[0]/v1.S,rel_tol=2e-14,abs_tol=1e-12)
            row.append(f); math_row.append(c)
            if t+1==T:
                break
            h=H0/(1<<t)
            candidates=[center + h*Decimal(j-K//2)/(K-1) for j in range(K)]
            scores=[]
            for cnd in candidates:
                if not h/2 < cnd < terrain.ref.PI_D/3-h/2:
                    raise ValueError('Sonde hors du domaine.')
                future=[terrain.physical_cost(M<<s,cnd) for s in range(1,W+1)]
                scores.append((max(future),sum(future)/W))
            priority=list(range(K))
            rng.shuffle(priority)
            j=min(priority,key=scores.__getitem__)
            center=candidates[j]
            pi_part+=Fraction(j-K//2,12*(K-1)*(1<<t))
            offsets.append(j)
        paths.append({'couts_par_niveau':row,'sondes_choisies_base_0':offsets})
        certified.append(math_row)
    return {'T_entier':analyze_subset(certified,0),'apres_premier_choix':analyze_subset(certified,1),
            'bloc_t12_35':analyze_subset(certified,12),'trajectoires':paths}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--json',default='budget_horizons_w36.json')
    ap.add_argument('--grilles',nargs='+',type=int,default=[9,3,5,7,17])
    args=ap.parse_args()
    if any(k<3 or k%2!=1 for k in args.grilles):
        ap.error('K doit être impair et ≥3.')
    rng = random.Random(42)
    starts=[str(rng.uniform(15,45)) for _ in range(30)]
    result={'unite':'B=C/sqrt(3), h en radians','niveau_initial':0,'nombre_niveaux':T,
            'departs_deg_exacts':starts,'tirages':
            'Même liste des 30 départs que dans le contrôle V2. Pour chaque K et W, Random(712) produit une permutation de K indices par pas et par trajectoire dans cet ordre, comme en V2 à K=9. Grille équidistante de rayon h_t/2, h_t=pi/(12*2^t).',
            'decision':'Minimiser le pire coût futur, puis sa moyenne sur W échelles au même candidat. La politique est indépendante du seuil testé et prévoit jusqu’à W pas même à la dernière décision, convention V2. Les différences éventuelles de coût des futurs candidats utilisent les règles numériques V2. Les états choisis sont certifiés au vrai centre, puis leur seuil par dichotomie à 1e-12.',
            'reconstruction':'theta_t/pi = depart_deg/180 + somme_{s<t} (sonde_s-floor(K/2))/(12*(K-1)*2^s), avec sonde base zero.',
            'resultats':{}}
    for K in args.grilles:
        result['resultats'][str(K)]={}
        for W in (3,4,5,6):
            d=evaluate(K,W,starts); result['resultats'][str(K)][str(W)]=d
            print(K,W,*[(round(d[z]['maximum_reduit'],8),d[z]['trajet_critique_base_1'],d[z]['niveau_critique'])
                         for z in ('T_entier','apres_premier_choix','bloc_t12_35')],flush=True)
        Path(args.json).write_text(json.dumps(result,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf-8')


if __name__=='__main__':
    main()

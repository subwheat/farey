#!/usr/bin/env python3
"""36 états mesurés APRÈS pointage, avec W=3, K=65, t=1..36.

Préserve à l'identique les 35 premières décisions du banc T=36 (t=0..35).
Ajoute un pas avec une permutation indépendante (graine 713). Certifie les
décisions de traversée à la borne suffisante du budget par triangulation
et l'échec à la borne inférieure au centre critique.
"""
import json
from fractions import Fraction
from decimal import Decimal
from pathlib import Path
import random

import budget_horizons_w36 as calc

K = 65
W = 3


def certified_brute(pi_part, t, budget):
    """Indicateur de traversée par triangulation + Euler, encadrements dirigés."""
    center = calc.PI.scale(pi_part.numerator).over(pi_part.denominator)
    M = 200 << t
    half_width = (calc.audit.S3*calc.audit.interval(budget)).over(M)
    mid = calc.audit.slope(calc.v1.tan_interval(center.over(2)))
    lo = calc.audit.slope(calc.v1.tan_interval((center+half_width).over(2)))
    hi = calc.audit.slope(calc.v1.tan_interval((center-half_width).over(2)))
    return calc.v1.brute(mid,lo,hi,M)


def main():
    data=json.loads(Path('budget_horizons_grilles_denses.json').read_text(encoding='utf-8'))
    paths=data['resultats'][str(K)][str(W)]['trajectoires']
    starts=data['departs_deg_exacts']
    ties=random.Random(713)
    extended, certified, angles = [], [], []
    for start,path in zip(starts,paths):
        center=Decimal(start)*calc.terrain.ref.PI_D/180
        pi_part=Fraction(start)/180
        cs,positions=[],[]
        choices=list(path['sondes_choisies_base_0'])
        for t in range(36):
            h=calc.H0/(1<<t)
            if t == 35:
                M=200<<t
                scores=[]
                for j in range(K):
                    cnd=center+h*Decimal(j-K//2)/(K-1)
                    forecast=[calc.terrain.physical_cost(M<<s,cnd) for s in range(1,W+1)]
                    scores.append((max(forecast),sum(forecast)/W))
                order=list(range(K))
                ties.shuffle(order)
                choices.append(min(order,key=scores.__getitem__))
            j=choices[t]
            center += h*Decimal(j-K//2)/(K-1)
            pi_part += Fraction(j-K//2,12*(K-1)*(1<<t))
            enclos=calc.cost_interval(pi_part,t+1)
            cs.append(enclos)
            positions.append(pi_part)
        extended.append({'sondes_base_zero':choices,
                         'couts_reduits_t1_36':[v[0]/calc.v1.S for v in cs]})
        certified.append(cs)
        angles.append(positions)
    result=calc.analyze_subset(certified,0)
    result['niveau_critique']+=1
    bracket=result['dichotomie']
    lo,hi=bracket['borne_fermee_non_suffisante'],bracket['borne_suffisante']
    assert all(certified_brute(p,t,hi) for seq in angles for t,p in enumerate(seq,1))
    wi=result['trajet_critique_base_1']-1
    wt=result['niveau_critique']
    assert not certified_brute(angles[wi][wt-1],wt,lo)
    tr=calc.audit.S3.div(calc.v1.integer(4)+calc.v1.root(5))
    noble=[calc.audit.minimal_cost_from_tangent(tr,200<<t) for t in range(1,37)]
    noble_cost,noble_t=max((c.lo/calc.v1.S,t) for t,c in enumerate(noble,1))
    output={'convention':'30 mêmes départs, t=0 préparation ; mesure de 36 niveaux t=1..36 ; grille K=65, anticipations W=3 à axe candidat fixe.',
            'departs_deg_exacts':starts,'graine_departages_du_pas_additionnel':713,
            'seuil':result,
            'comparaison_noble_memes_36':{'maximum':noble_cost,'niveau_critique':noble_t},
            'controle_independant':{'Euler_et_ouverture_a_la_borne_suffisante':1080,
                                    'Euler_et_fermeture_a_la_borne_inferieure':1},
            'trajectoires':extended}
    Path('budget_36_points_pilotes.json').write_text(json.dumps(output,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf-8')
    print(result,output['comparaison_noble_memes_36'])
    print('Réduction vs Noble sur ces 36 niveaux :',1-result['maximum_reduit']/noble_cost)
    print('Réduction vs Noble asymptotique :',1-result['maximum_reduit']/(20+9*5**0.5))

if __name__=='__main__':
    main()

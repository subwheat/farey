#!/usr/bin/env python3
"""Balayage contrôlé du budget, 40 départs communs, 30 niveaux, sept sondes.

Exécution : python3 controle_budget_v3.py
Placer farey_tail_and_laser_v3.py à côté. Les budgets réellement réalisés
sont indiqués car M0 est entier. Le cône de mobilité reste le même.
"""
import json
import math
import random
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import farey_tail_and_laser_v3 as v3

WALKS = 40
LEVELS = 30
TARGETS = (12, 15, 20, 25, 30, 35, 40, 45, 55)


def evaluate(m0, starts, ties):
    h0 = v3.PI_D / 12
    offsets = [Decimal(-1) + Decimal(2*j)/6 for j in range(7)]
    tails = []
    opened = 0
    for i, center in enumerate(starts):
        state = v3.analyze_beam_exact(m0, center, h0)
        opened += int(state[4])
        for t in range(1, LEVELS):
            h = h0/(2**t)
            m = m0*(2**t)
            best = None
            options = []
            for offset in offsets:
                candidate = center+h*offset
                if not h < candidate < v3.PI_D/3-h:
                    continue
                state = v3.analyze_beam_exact(m, candidate, h)
                faces, cross, degree = state[2], state[4], state[5]
                score = (cross, Fraction(faces, degree) if degree else Fraction(0), faces)
                if best is None or score > best:
                    best = score
                    options = []
                if score == best:
                    options.append(candidate)
            center = options[int(ties[i][t-1]*len(options))]
            opened += int(best[0])
        tails.append(v3.certified_cf_exact(center-h,center+h)[1:])
    digits = [a for seq in tails for a in seq]
    return {
        'm0':m0, 'budget_en_unites_sqrt3': float(h0*m0/v3.SQRT3_D),
        'ouverts':opened, 'etats':WALKS*LEVELS, 'chiffres_hors_a0':len(digits),
        'uns':digits.count(1), 'deux':digits.count(2),
        'G':math.exp(math.fsum(math.log(a) for a in digits)/len(digits)),
        'prefixes': tails
    }


def main():
    starts_rng = random.Random(42)
    tie_rng = random.Random(617)
    starts = [Decimal(str(starts_rng.uniform(15.,45.)))*v3.PI_D/180 for _ in range(WALKS)]
    ties = [[tie_rng.random() for _ in range(LEVELS-1)] for _ in range(WALKS)]
    out = {'walks':WALKS,'steps':LEVELS,'start_seed':42,'tie_seed':617,'budgets':[]}
    for target in TARGETS:
        m0 = int((12*v3.SQRT3_D*target/v3.PI_D).to_integral_value())
        row = evaluate(m0, starts, ties)
        row['budget_cible_en_unites_sqrt3'] = target
        out['budgets'].append(row)
        print(target,m0, round(100*row['uns']/row['chiffres_hors_a0'],2),round(row['G'],3),flush=True)
    Path('balayage_budget_v3.json').write_text(json.dumps(out, ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

if __name__ == '__main__':
    main()

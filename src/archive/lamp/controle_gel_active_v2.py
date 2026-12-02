#!/usr/bin/env python3
"""Figer le centre après t=21 et mesurer la traversée aux zooms suivants.

Placer farey_note_v1_audit.py à côté de ce fichier. Entrée : fenêtres finales
du banc, dict politique -> liste de [gauche, droite] en degrés, en double
précision non arrondie. La coordonnée binaire du centre détermine un angle
précis. Les décisions sur ce centre gelé sont certifiées par encadrements.
Usage : python3 controle_gel_active_v2.py intermediaire_fenetres_active_v2.json
"""
import argparse
import json
from pathlib import Path

import farey_note_v1_audit as exact


def shift(v, n, w):
    return v[0] + n * w[0], v[1] + n * w[1]


def seam_runs(center, maximum):
    """Scinder le chemin Stern-Brocot en séries de médiantes de même côté."""
    a, b = (1, 0), (2, 1)
    runs = []
    while exact.norm(exact.add(a, b)) <= maximum:
        from_a = exact.cmp_slope(exact.add(a, b), center) > 0
        moving, fixed = (a, b) if from_a else (b, a)

        def accepted(j):
            v = shift(moving, j, fixed)
            return (exact.norm(v) <= maximum and
                    (exact.cmp_slope(v, center) > 0) == from_a)

        last, stop = 1, 2
        while accepted(stop):
            last, stop = stop, 2 * stop
        while stop - last > 1:
            mid = (last + stop) // 2
            if accepted(mid):
                last = mid
            else:
                stop = mid
        runs.append((from_a, moving, fixed, last))
        if from_a:
            a = shift(moving, last, fixed)
        else:
            b = shift(moving, last, fixed)
    return runs


def crosses(runs, low, high, cap):
    """Un voisin pur de chaque côté, au plus M, sur la chaîne intacte."""
    found = set()
    for from_a, moving, fixed, length in runs:
        if exact.norm(exact.add(moving, fixed)) > cap:
            break
        if from_a in found:
            continue
        # L'extrémité fixe doit être dans la fenêtre. Pour l'extrémité mobile,
        # la série monotone d'approximations entre au plus une fois dans I.
        if from_a:
            fixed_fits = exact.cmp_slope(fixed, low) > 0
            def fits(i):
                return exact.cmp_slope(shift(moving, i, fixed), high) < 0
        else:
            fixed_fits = exact.cmp_slope(fixed, high) < 0
            def fits(i):
                return exact.cmp_slope(shift(moving, i, fixed), low) > 0
        if not fixed_fits or not fits(length - 1):
            continue
        left, right = -1, length - 1
        while right - left > 1:
            mid = (right + left) // 2
            if fits(mid):
                right = mid
            else:
                left = mid
        # Avant l'insertion de la (i+1)-ième médiante, le parent mobile vaut
        # moving+i*fixed. Le voisin pur le moins haut a donc pour sommet
        # 2*moving+(2i+1)*fixed. Les témoins ultérieurs sont plus hauts.
        witness = shift(exact.add(moving, moving), 2 * right + 1, fixed)
        if exact.norm(witness) <= cap:
            found.add(from_a)
            if len(found) == 2:
                return True
    return False


def exact_double(value):
    num, den = value.as_integer_ratio()
    return exact.integer(num).over(den)


def observation(theta, start, stop, m0, pi, sqrt3, tangent_halfwidths, check_at_start=False):
    unit = exact.integer(1)
    def slope(tangent):
        return (unit + sqrt3.div(tangent)).over(2)
    tan_center = exact.tan_interval((exact_double(theta) * pi).over(360))
    center = slope(tan_center)
    runs = seam_runs(center, m0 << stop)
    bits = []
    for t in range(start, stop + 1):
        th = tangent_halfwidths[t]
        low = slope((tan_center + th).div(unit - tan_center * th))
        high = slope((tan_center - th).div(unit + tan_center * th))
        bit = crosses(runs, low, high, m0 << t)
        if t == start and check_at_start:
            brute_bit = exact.brute(center, low, high, m0 << t)
            if bit != brute_bit:
                raise ArithmeticError("Désaccord entre énumération brute et chaîne.")
        bits.append(int(bit))
    return bits


def simulate(windows, start=21, stop=37, m0=200, h0=15):
    exact.S = 10**80
    pi, _ = exact.constants()
    sqrt3 = exact.root(3)
    th = {t: exact.tan_interval(pi.scale(h0).over(360 << t))
          for t in range(start, stop + 1)}
    results = {}
    halfwidth = h0 / (1 << start)
    for policy, observations in windows.items():
        series = []
        for low, high in observations:
            center = low + (high - low) / 2
            if (center - halfwidth, center + halfwidth) != (low, high):
                raise ValueError("Impossible de récupérer exactement le centre du banc.")
            series.append(observation(center, start, stop, m0, pi, sqrt3, th, check_at_start=True))
        width = stop - start + 1
        results[policy] = {
            'n': len(series),
            'open_counts_by_t': [sum(path[i] for path in series) for i in range(width)],
            'open_and_open_all_first8_future': sum(all(path[:9]) for path in series),
            'open_counts_next8': sum(sum(path[1:9]) for path in series),
            'open_counts_next8_bis': sum(sum(path[9:17]) for path in series),
            'bits_by_walk': [''.join(str(b) for b in path) for path in series],
        }
    return {
        'protocol': 'Après le niveau t=21, conserver le centre numérique et doubler M en divisant h par deux à chaque niveau.',
        't_first': start, 't_last': stop, 'm0': m0, 'h0_degrees': h0,
        'brute_cross_checks': sum(len(group) for group in windows.values()),
        'results': results
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('windows', type=Path)
    parser.add_argument('--json', type=Path, default=Path('resultats_gel_active_v2.json'))
    args = parser.parse_args()
    result = simulate(json.loads(args.windows.read_text(encoding='utf-8')))
    args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    for p, r in result['results'].items():
        print(p, 't21, t22, ..., t37 :', r['open_counts_by_t'], 't22..29 :',
              r['open_counts_next8'], 't30..37 :', r['open_counts_next8_bis'],
              't21..29 tous ouverts :', r['open_and_open_all_first8_future'])

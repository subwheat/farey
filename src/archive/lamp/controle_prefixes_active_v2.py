#!/usr/bin/env python3
"""Audit des fenêtres finales de FAREY-ACTIVE-LAMP-v2 (Python 3.9+).
Placer les scripts farey_active_lamp_v2.py et farey_note_v1_audit.py à côté de
ce fichier. Exécuter python3 controle_prefixes_active_v2.py --run-both dans
un dossier de travail pour reproduire les deux JSON et le journal de fenêtres.
Seuls les modes et les paramètres par défaut de la v2 sont audités.
"""
import argparse
import json
import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

import farey_note_v1_audit as iv


FENETRES = Path('intermediaire_fenetres_active_v2.json')
AUDIT = Path('resultats_controle_prefixes_v2.json')
PRINCIPAL = Path('certificat_active_lamp_v2.json')
POLITIQUES = [
    'passive', 'max_F', 'cross_only', 'F_over_deg_only',
    'cross_and_F_over_deg', 'min_F_seeker', 'cross_and_F_over_deg_random',
]
# Marge d'angle en degrés pour la seconde vérification.
MARGE = Fraction(1, 10**12)


def enregistre_v2():
    import farey_active_lamp_v2 as v2
    original = v2.certified_continued_fraction
    appels = []

    def temoin(lo_deg, hi_deg, max_terms=40):
        chiffres = original(lo_deg, hi_deg, max_terms)
        appels.append([lo_deg, hi_deg])
        return chiffres

    args = ['farey_active_lamp_v2.py', '--walks', '150', '--steps', '22',
            '--probes', '7', '--json', str(PRINCIPAL)]
    with patch.object(v2, 'certified_continued_fraction', temoin), patch.object(sys, 'argv', args):
        v2.main()
    if len(appels) != 150*len(POLITIQUES):
        raise ValueError('Nombre inattendu de fenêtres finales.')
    series = {nom: appels[150*i:150*(i+1)] for i, nom in enumerate(POLITIQUES)}
    FENETRES.write_text(json.dumps(series, ensure_ascii=False, indent=1)+'\n', encoding='utf-8')
    return series


def temoins_chiffres(lo, hi, pi, racine3):
    """Préfixe maximal partagé ; preuve que le chiffre suivant diffère.

    Les angles lo et hi sont exacts, exprimés en degrés rationnels. Chaque
    extrémité de la plage des pentes est d'abord encadrée par deux rationnels,
    trigonométrie incluse. On sépare les deux extrémités jusqu'à ce que
    leurs parties entières diffèrent avec certitude.
    """
    if not 0 < lo < hi < 60:
        raise ValueError('La fenêtre doit être intérieure au secteur.')

    def pente(angle):
        demi = pi.scale(angle.numerator).over(360*angle.denominator)
        return (iv.integer(1)+racine3.div(iv.tan_interval(demi))).over(2)

    gauche, droite = pente(hi), pente(lo)
    chiffres = []
    while True:
        a, b = gauche.lo//iv.S, droite.lo//iv.S
        if gauche.hi//iv.S != a or droite.hi//iv.S != b:
            raise ArithmeticError('Précision insuffisante pour certifier un quotient.')
        if a != b:
            return chiffres
        chiffres.append(a)
        restant_a, restant_b = gauche-iv.integer(a), droite-iv.integer(b)
        if min(restant_a.lo, restant_b.lo) <= 0:
            raise ArithmeticError('Une extrémité est trop proche du bord du cylindre.')
        gauche, droite = iv.integer(1).div(restant_b), iv.integer(1).div(restant_a)


def stats(chiffres):
    if not chiffres:
        return {'nombre': 0}
    return {
        'nombre': len(chiffres),
        'egaux_a_1': chiffres.count(1),
        'au_plus_2': sum(a <= 2 for a in chiffres),
        'au_moins_5': sum(a >= 5 for a in chiffres),
        'moyenne_geometrique': math.exp(math.fsum(math.log(a) for a in chiffres)/len(chiffres)),
    }


def bilan(series):
    import farey_active_lamp_v2 as v2

    iv.S = 10**80
    pi, _ = iv.constants()
    racine3 = iv.root(3)
    resultats = {}
    for nom, fenetres in series.items():
        comptes_par_rang = {}
        fins = []
        inchanges = 0
        certifies = 0
        for i, (lo, hi) in enumerate(fenetres):
            # Fraction(float) récupère exactement la valeur binaire enregistrée.
            gauche, droite = Fraction(lo), Fraction(hi)
            attendu = v2.certified_continued_fraction(lo, hi)
            exact = temoins_chiffres(gauche, droite, pi, racine3)
            large = temoins_chiffres(gauche-MARGE, droite+MARGE, pi, racine3)
            if attendu != exact:
                raise AssertionError((nom, i, attendu, exact))
            certifies += 1
            inchanges += large == exact
            fins.append(exact[1:])
        somme_par_rang = max(map(len, fins), default=0)
        for n in range(1, somme_par_rang+1):
            comptes_par_rang[str(n)] = stats([seq[n-1] for seq in fins if len(seq) >= n])
        longueurs = Counter(map(len, fins))
        resultats[nom] = {
            'fenetres_controlees': certifies,
            'prefixes_encore_identiques_avec_marge': inchanges,
            'histogramme_longueurs_hors_a0': dict(sorted(longueurs.items())),
            'tous_rangs_hors_a0': stats([a for seq in fins for a in seq]),
            'rangs_depuis_n3': stats([a for seq in fins for a in seq[2:]]),
            'trajectoires_avec_n3': sum(len(seq) >= 3 for seq in fins),
            'rangs': comptes_par_rang,
        }
    return {
        'methode': 'Les deux extrémités de la fenêtre finale sont prises comme rationnels binaires exacts. Les pentes sont encadrées à 80 décimales par calcul rationnel à arrondi extérieur. Le premier chiffre en désaccord entre ces deux extrémités est aussi certifié.',
        'marge_degrees': str(MARGE),
        'portee': 'Comparaison des préfixes de toutes les fenêtres finales effectivement produites en double précision. Les choix géométriques, les ex aequo et les scores intermédiaires ne sont pas recertifiés par ce calcul.',
        'series': resultats,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-both', action='store_true', help='rejouer aussi le banc V2 complet')
    args = parser.parse_args()
    if args.run_both:
        fenetres = enregistre_v2()
    else:
        fenetres = json.loads(FENETRES.read_text(encoding='utf-8'))
    audit = bilan(fenetres)
    AUDIT.write_text(json.dumps(audit, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
    for nom, details in audit['series'].items():
        print(nom, ':', details['fenetres_controlees'], 'fenêtres certifiées,',
              details['prefixes_encore_identiques_avec_marge'], 'après élargissement.')


if __name__ == '__main__':
    main()

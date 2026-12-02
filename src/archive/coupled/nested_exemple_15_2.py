"""Contre-épreuve à 15,2 unités de √3 sur un départ extérieur au banc de 30.

Le pilote W=4, à 65 sondes, a produit les 36 déplacements ci-dessous. Ce
script autonome vis-à-vis du moteur C++ les vérifie sur la triangulation.
"""
from fractions import Fraction
from pathlib import Path
import json
import nested_verify as cert

B = Fraction(76, 5)
START = Fraction('44.93682676844487')
ROUTE = [30, 4, 32, -26, 29, -3, -32, -24, 32, 4, -32, 25, -28, 3, 32, 24,
         -32, -5, 32, -25, 28, -3, -32, -22, 32, 5, -32, 27, -28, 1, 32,
         23, -32, -2, 32, -26]

def main():
    assert len(ROUTE) == 36 and all(-32 <= k <= 32 for k in ROUTE)
    cert.B = cert.audit.interval(B)
    cert.H = cert.mul_fraction(cert.audit.S3, B / 200)
    coord = 0
    triplets = []
    for level, probe in enumerate(ROUTE, 1):
        coord = 2 * coord + probe
        opened, v, e, f = cert.triangulate(START, level, coord)
        assert opened
        triplets.append([v, e, f])
    d = {'depart_degres': '44.93682676844487', 'budget_reduit': '76/5',
         'M0': 200, 'K': 65, 'W': 4, 'ouvertures_et_controles_Euler': len(triplets),
         'sondes_signees': ROUTE, 'VEF': triplets,
         'prefixe_avec_a0': cert.common_prefix(START, 36, coord)}
    Path('nested_exemple_15_2.json').write_text(json.dumps(d, indent=1)+'\n')
    print(d['ouvertures_et_controles_Euler'], d['prefixe_avec_a0'])
if __name__ == '__main__':
    main()

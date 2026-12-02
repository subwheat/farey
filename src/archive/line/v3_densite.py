#!/usr/bin/env python3
"""Grille uniforme sur [0,1] de cardinal exactement égal à celui de Farey.

Pour l'ordre Q, Farey possède S(Q)+1 sommets, où S(Q) = somme_{d=1}^Q phi(d)
avec phi(1)=1. La grille témoin a pour sommets j/S(Q), 0 ≤ j ≤ S(Q).
Le calcul utilise la bibliothèque standard Python 3.9+.

La maille 1/S nécessite un rayon d'au plus 2/S pour une cellule de chaque
côté si le centre appartient à [1/S, 1−1/S]. Ce contrôle vaut à tout niveau
M≥400 pour B=10. En effet, parmi les Q² couples entiers de [1,Q]², la part
non copremière est majorée par la somme des 1/p² sur les premiers. Celle-ci
est < 1/4 + somme_{k≥1} 1/[4k(k+1)] = 1/2 en majorant tous les p impairs
par la série sur les impairs (2k+1). Il y a 2S−1 couples copremiers, donc
S > Q²/4 et 2M/S < 8(1+1/Q)² ≤ 8,82 pour Q=floor(sqrt(M))≥20.
"""
from fractions import Fraction
from functools import lru_cache
from math import isqrt
import json


@lru_cache(maxsize=None)
def farey_intervals(order):
    """Nombre exact d'intervalles consécutifs de la suite de Farey d'ordre order."""
    if order < 1:
        raise ValueError("L'ordre de Farey doit être au moins 1.")
    # Somme_{k=1}^Q S(floor(Q/k)) = Q(Q+1)/2. Grouper les quotients égaux.
    total = order * (order + 1) // 2
    first = 2
    while first <= order:
        quotient = order // first
        last = order // quotient
        total -= (last - first + 1) * farey_intervals(quotient)
        first = last + 1
    return total


def dyadic_rows():
    rows = []
    for level in range(1, 37):
        resolution = 200 << level
        order = isqrt(resolution)
        intervals = farey_intervals(order)
        upper_budget = Fraction(2 * resolution, intervals)
        rows.append({"t": level, "M": resolution, "Q": order, "S": intervals,
                     "sommets": intervals + 1, "budget_suffisant_2M_sur_S": str(upper_budget)})
    return rows


def verify_independent_sieve(rows):
    """Recoupe chaque cardinal par un crible indépendant, phi(1)=1."""
    from array import array

    maximum = rows[-1]["Q"]
    phi = array("I", range(maximum + 1))
    for prime in range(2, maximum + 1):
        if phi[prime] == prime:
            for n in range(prime, maximum + 1, prime):
                phi[n] -= phi[n] // prime
    first = 1
    cumulative = 0
    for row in rows:
        stop = row["Q"] + 1
        cumulative += sum(phi[first:stop])
        first = stop
        if cumulative != row["S"]:
            raise ArithmeticError(f"Discordance des deux calculs à Q={row['Q']}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verifier-crible", action="store_true", help="Recoupe toutes les sommes par un crible indépendant.")
    args = parser.parse_args()
    levels = dyadic_rows()
    if args.verifier_crible:
        verify_independent_sieve(levels)
    print(json.dumps(levels, indent=2))

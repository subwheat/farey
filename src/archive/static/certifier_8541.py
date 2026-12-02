#!/usr/bin/env python3
"""Certifie, pour M0=100, le premier écart au bloc dyadique R2..R20.

Python 3.9+, bibliothèque standard. Aucun calcul flottant.
Repose sur le seuil géométrique M_n=N(H^n(5,1)) de la note.
On choisit la dernière marche accessible au budget, puis on teste sa
demi-ouverture par sin(h_n) = 1/A_n, A_n = 2N(H^n(1,0)).
Les suites M_n et A_n vérifient u[n+2]=14*u[n+1]-u[n].
"""
from collections import deque

PI_SCALE = 10**20
PI_FLOOR = 314159265358979323846   # PI_FLOOR/PI_SCALE < π < (PI_FLOOR+1)/PI_SCALE


def verdict(k, angular_factor):
    if k == 1:
        return angular_factor >= 2  # sin(π/6)=1/2
    b = 6 << (k-1)
    # sin(π/b) < π/b
    if angular_factor * (PI_FLOOR+1) <= PI_SCALE*b:
        return False
    # sin(x) > x*(1-x²/6), π < 4
    if angular_factor * PI_FLOOR * (6*b*b-16) >= 6*PI_SCALE*b**3:
        return True
    raise ArithmeticError(f"Encadrement insuffisant à R{k}")


def main():
    threshold, next_threshold = 21, 291
    angular, next_angular = 2, 26
    history = deque(maxlen=19)
    block = []
    for k in range(1, 10001):
        budget = 100 << (k-1)
        while next_threshold <= budget:
            threshold, next_threshold = next_threshold, 14*next_threshold-threshold
            angular, next_angular = next_angular, 14*next_angular-angular
        bit = verdict(k, angular)
        if 2 <= k <= 20:
            block.append(str(int(bit)))
        if k >= 21 and bit != history[0]:
            reference_level = 2+(k-2)%19
            print("R2..R20 =", ''.join(block))
            print(f"Première discordance : R{k-19}={int(history[0])}, R{k}={int(bit)}.")
            print(f"Position correspondante du bloc de référence : R{reference_level}.")
            assert k == 8541 and reference_level == 10 and bit
            return
        history.append(bit)
    raise AssertionError("Aucune discordance certifiée jusqu'au dernier niveau testé.")


if __name__ == "__main__":
    main()

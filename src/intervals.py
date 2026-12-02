"""Outward rational intervals at Q=10**80. Arithmetic from the static certificate.
Endpoints lo,hi denote lo/Q,hi/Q. Standalone original verifiers remain in src/archive.
"""
import argparse
import math
from dataclasses import dataclass
from decimal import Decimal, localcontext
from itertools import groupby
from fractions import Fraction

Q = 10**80
S = Q  # fixed outward-rounding scale


def up(n, d):
    return -((-n)//d)


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __add__(self, b):
        return I(self.lo+b.lo, self.hi+b.hi)

    def __sub__(self, b):
        return I(self.lo-b.hi, self.hi-b.lo)

    def __mul__(self, b):
        corners = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(corners)//S, up(max(corners), S))

    def div(self, b):
        if b.lo <= 0:
            raise ArithmeticError("La division exige un dénominateur strictement positif.")
        return self*I(S*S//b.hi, up(S*S, b.lo))

    def over(self, n):
        return I(self.lo//n, up(self.hi, n))

    def scale(self, n):
        if n < 0:
            raise ValueError("Le multiplicateur entier doit être positif ou nul.")
        return I(n*self.lo, n*self.hi)


def integer(n):
    return I(n*S, n*S)


def root(n):
    v = math.isqrt(n*S*S)
    return I(v, v+(v*v < n*S*S))


def atan_inv(d):
    """Série alternée de atan(1/d), reste borné par le premier terme omis."""
    x = integer(1).over(d)
    x2, power, acc, k = x*x, x, integer(0), 0
    while True:
        term = power.over(2*k+1)
        if term.hi <= 1:
            return I(acc.lo-term.hi, acc.hi+term.hi)
        acc = acc+term if k%2 == 0 else acc-term
        power, k = power*x2, k+1


def constants():
    pi = atan_inv(5).scale(16)-atan_inv(239).scale(4)
    # Somme de 1/k!, avec le reste strictement inférieur à 2/k!
    # lorsque k est le premier indice omis et k >= 2.
    term, total, k = integer(1), integer(1), 0
    while True:
        k += 1
        term = term.over(k)
        if term.hi <= 1:
            break
        total = total+term
    return pi, I(total.lo, total.hi+2*term.hi)


def tan_interval(x):
    """Les arguments de ce laboratoire sont dans [0,1] radian."""
    if not 0 <= x.lo <= x.hi <= S:
        raise ValueError("Argument hors du domaine certifié du développement.")
    sin_term, cos_term = x, integer(1)
    sine, cosine, x2, k = x, cos_term, x*x, 0
    while True:
        k += 1
        sin_term = (sin_term*x2).over((2*k)*(2*k+1))
        cos_term = (cos_term*x2).over((2*k-1)*(2*k))
        if max(sin_term.hi, cos_term.hi) <= 1:
            sine = I(sine.lo-sin_term.hi, sine.hi+sin_term.hi)
            cosine = I(cosine.lo-cos_term.hi, cosine.hi+cos_term.hi)
            return sine.div(cosine)
        sine = sine-sin_term if k%2 else sine+sin_term
        cosine = cosine-cos_term if k%2 else cosine+cos_term



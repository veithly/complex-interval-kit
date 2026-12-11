"""Integer-rounded enclosures for square roots and complex roots of unity."""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import factorial, gcd, isqrt

SCALE = 10**24

def _ceil(n, d):
    return -(-n // d)

@dataclass(frozen=True)
class Interval:
    """Closed interval with endpoints lo/SCALE and hi/SCALE."""
    lo: int
    hi: int

    def __post_init__(self):
        if type(self.lo) is not int or type(self.hi) is not int or self.lo > self.hi:
            raise ValueError("ordered integer endpoints required")

    @classmethod
    def rational(cls, x):
        x = Fraction(x) * SCALE
        return cls(x.numerator // x.denominator, _ceil(x.numerator, x.denominator))

    def __add__(self, rhs):
        return Interval(self.lo + rhs.lo, self.hi + rhs.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, rhs):
        return self + -rhs

    def __mul__(self, rhs):
        p = (self.lo * rhs.lo, self.lo * rhs.hi, self.hi * rhs.lo, self.hi * rhs.hi)
        return Interval(min(p) // SCALE, _ceil(max(p), SCALE))

    def reciprocal(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains zero")
        return Interval(SCALE * SCALE // self.hi, _ceil(SCALE * SCALE, self.lo))

    def abs_lower(self):
        return Fraction(max(0, self.lo, -self.hi), SCALE)

    def contains(self, x):
        return self.lo <= Fraction(x) * SCALE <= self.hi

@lru_cache(maxsize=2048)
def sqrt_int(n):
    if type(n) is not int or n < 0:
        raise ValueError("nonnegative integer required")
    u = n * SCALE * SCALE
    a = isqrt(u)
    return Interval(a, a + (a*a != u))

def _arctan(x):
    s = sum(((-1)**j * x**(2*j+1) / (2*j+1) for j in range(20)), Fraction(0))
    return Interval(Interval.rational(s).lo, Interval.rational(s + x**41/41).hi)

PI = (Interval.rational(16) * _arctan(Fraction(1, 5)) -
      Interval.rational(4) * _arctan(Fraction(1, 239)))

def root_of_unity(order, exponent):
    """Return (real, imaginary) enclosures of exp(2*pi*i*exponent/order)."""
    if type(order) is not int or order < 1 or type(exponent) is not int:
        raise ValueError("positive integer order and integer exponent required")
    j = exponent % order
    j = j - order if j > order // 2 else j
    return _root_reduced(order, j)

@lru_cache(maxsize=4096)
def _root_reduced(order, j):
    angle = PI * Interval.rational(Fraction(2*j, order))
    if max(abs(angle.lo), abs(angle.hi)) >= 4*SCALE:
        raise ArithmeticError("Taylor remainder envelope exceeded")
    cos = sin = Interval.rational(0)
    power = Interval.rational(1)
    for n in range(41):
        term = power * Interval.rational(Fraction((-1)**(n//2), factorial(n)))
        if n % 2:
            sin = sin + term
        else:
            cos = cos + term
        power = power * angle
    err = _ceil(4**41 * SCALE, factorial(41))
    error = Interval(-err, err)
    return cos + error, sin + error

def unit_characters(modulus):
    """Return (units, exponent rows) for every character of (Z/mZ)^*.

    Each row, ordered like units, lists exponents modulo len(units).
    Values off the group of units are not returned.
    """
    if type(modulus) is not int or modulus < 1:
        raise ValueError("positive integer modulus required")
    units = tuple(a for a in range(modulus) if gcd(a, modulus) == 1)
    order = len(units)
    identity = 1 % modulus
    subgroup, rows = {identity}, [{identity: 0}]
    while len(subgroup) != order:
        generator = min(set(units) - subgroup)
        reps, x = [], identity
        while not reps or x not in subgroup:
            reps.append(x)
            x = (x * generator) % modulus
        new_rows = []
        for row in rows:
            for image in range(order):
                if (len(reps)*image - row[x]) % order != 0:
                    continue
                new_rows.append({(r*h) % modulus: (j*image + row[h]) % order
                                 for j, r in enumerate(reps) for h in subgroup})
        subgroup = {(r*h) % modulus for r in reps for h in subgroup}
        rows = new_rows
    return units, tuple(sorted(tuple(row[a] for a in units) for row in rows))

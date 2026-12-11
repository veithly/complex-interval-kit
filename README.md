# Complex Interval Kit

Small dependency-free Python library for outward-rounded arithmetic, integer square roots, complex roots of unity, and exact character tables of finite unit groups.

```python
from fractions import Fraction
from intervalkit import root_of_unity, sqrt_int, unit_characters

re, im = root_of_unity(3, 1)
assert re.contains(Fraction(-1, 2))
assert im.abs_lower() > Fraction(4, 5)
assert sqrt_int(2).hi - sqrt_int(2).lo == 1
units, rows = unit_characters(8)  # roots are encoded by exponents mod len(units)
```

Endpoints use integer multiples of `10^-24`. Operations round outward; square roots use integer square root. The pi interval uses Machin's identity with alternating arctangent remainder bounds. The trigonometric enclosures use Taylor's theorem with a remainder of at most `4^41/41!`. Because that remainder is larger than the grid size, root intervals are not promises of 24 accurate decimal digits. Multiplication does not track dependencies between repeated intervals.

Character enumeration extends exact homomorphisms one finite subgroup at a time. It lists every character, including the trivial one, and is intended for modest moduli. It is not a constant-time implementation for secret data or cryptography.

Test with Python 3.9+:

```sh
python -B -m unittest -v
```

MIT license.

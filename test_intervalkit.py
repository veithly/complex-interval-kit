from decimal import Decimal, localcontext
from fractions import Fraction
from random import Random
import unittest

from intervalkit import Interval, PI, SCALE, root_of_unity, sqrt_int, unit_characters

class Tests(unittest.TestCase):
    def test_exact_rational_operations(self):
        rand = Random(1729)
        for _ in range(1000):
            a = Fraction(rand.randint(-100000, 100000), rand.randrange(1, 1000))
            b = Fraction(rand.randint(-100000, 100000), rand.randrange(1, 1000))
            x, y = Interval.rational(a), Interval.rational(b)
            self.assertTrue((x + y).contains(a + b))
            self.assertTrue((x - y).contains(a - b))
            self.assertTrue((x * y).contains(a * b))
            if b:
                self.assertTrue(y.reciprocal().contains(1/b))

    def test_integer_square_roots(self):
        rand = Random(42)
        for n in [0, 1, 2, 49, 10**200] + [rand.randrange(10**100) for _ in range(300)]:
            r = sqrt_int(n)
            self.assertLessEqual(r.lo*r.lo, n*SCALE*SCALE)
            self.assertGreaterEqual(r.hi*r.hi, n*SCALE*SCALE)
            self.assertLessEqual(r.hi-r.lo, 1)

    def test_special_roots(self):
        for n, j, re, im in [(1,0,1,0), (2,1,-1,0), (4,-1,0,-1), (4,1,0,1),
                             (3,1,Fraction(-1,2),None), (6,1,Fraction(1,2),None)]:
            a,b = root_of_unity(n,j)
            self.assertTrue(a.contains(re))
            if im is not None:
                self.assertTrue(b.contains(im))
            self.assertEqual((a,b),root_of_unity(n,j+17*n))
        with localcontext() as ctx:
            ctx.prec = 65
            im = Decimal(3).sqrt()/2
            self.assertTrue(root_of_unity(3,1)[1].contains(im))
            self.assertTrue(PI.contains(Decimal("3.1415926535897932384626433832795028841971693993751")))

    def test_all_roots_have_unit_norm(self):
        for order in range(1, 33):
            for j in range(order):
                x, y = root_of_unity(order, j)
                self.assertTrue((x*x+y*y).contains(1))

    def test_character_tables(self):
        for m in range(1, 65):
            units, table = unit_characters(m)
            s = len(units)
            self.assertEqual(len(set(table)), s)
            by_unit = {u:i for i,u in enumerate(units)}
            for row in table:
                for a in units:
                    for b in units:
                        self.assertEqual((row[by_unit[a]]+row[by_unit[b]]) % s,
                                         row[by_unit[(a*b) % m]])
        self.assertEqual(unit_characters(8), ((1,3,5,7), ((0,0,0,0),(0,0,2,2),(0,2,0,2),(0,2,2,0))))

    def test_invalid_arguments(self):
        for f in (lambda: Interval(2,1), lambda: sqrt_int(-1),
                  lambda: root_of_unity(0,1), lambda: unit_characters(0)):
            with self.assertRaises(ValueError):
                f()
        with self.assertRaises(ZeroDivisionError):
            Interval(-1,1).reciprocal()

if __name__ == "__main__":
    unittest.main()

"""Rigorous signs of the maximal minors in Appendix B at r=1.
Integers throughout. Each interval endpoint is a multiple of 1/S.
The transcendental bounds use explicit absolutely convergent series.
"""
from functools import cache
from fractions import Fraction
from math import isqrt, factorial
from pathlib import Path
from collections import Counter
from hot import rectangle, RADICANDS, ONE, W

S = 10**140


def ceil_ratio(a, b):
    return -((-a) // b)


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def sign(self):
        if self.lo > 0:
            return 1
        if self.hi < 0:
            return -1
        raise ArithmeticError("Unresolved sign")

    def __add__(a, b):
        b = interval(b)
        return Box(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return Box(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-b)

    def __mul__(a, b):
        b = interval(b)
        p = (a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi)
        return Box(min(p)//S, ceil_ratio(max(p), S))

    __rmul__ = __mul__

    def inverse(a):
        a.sign()
        return Box(S*S//a.hi, ceil_ratio(S*S, a.lo))

    def __truediv__(a, b):
        return a * interval(b).inverse()


def interval(q):
    if isinstance(q, Box):
        return q
    a, b = q.numerator*S, q.denominator
    return Box(a//b, ceil_ratio(a, b))


roots = [Box(isqrt(n*S*S), isqrt(n*S*S)+1) for n in RADICANDS]


def evaluate(a):
    return sum(root*q for root, q in zip(roots, a))


def negative_exp(z):
    # For 0 <= u=z/256 <= 1, the tail after degree 100 is < 3/101!.
    u = z/256
    assert 0 <= u.lo <= u.hi <= S and 3*S < factorial(101)
    p = interval(1)
    for k in range(100, 0, -1):
        p = 1 + (u*p)/k
    p = (p+Box(0, 1)).inverse()
    for _ in range(8):
        p = p*p
    return p


def log_one_plus(d):
    # log(1+d) = 2 atanh(d/(2+d)); ratio <= 1/3 for the exact d.
    q = d/(2+d)
    assert 0 <= q.lo and 3*q.hi <= S
    qq = q*q
    p = interval(0)
    for i in range(159, -1, -1):
        p = interval(Fraction(1, 2*i+1)) + qq*p
    assert 3*S < 3**321
    return 2*q*p + Box(0, 1)


def matrix(edges, t):
    vertices = sorted({q for _, x, _, z, _ in edges for q in (x, z)})

    @cache
    def state(a):
        z = evaluate(a)*t
        d = negative_exp(z)
        q = d/(1+d)
        return d, q, log_one_plus(d)+z*q

    rows = []
    for _, x, y, z, _ in edges:
        dx, qx, fx = state(x)
        dy = state(y)[0]
        dz, qz, fz = state(z)
        rho = dy*(1+dz)/(1+dx+dy*(1+dz))
        factor = (1+dx)*rho*(fz-fx)
        row = [interval(0) for _ in vertices]
        row[vertices.index(x)] = interval(1)
        row[vertices.index(z)] = dy
        row.extend(factor*(qz*c+b-qx*a) for a, b, c in zip(x, y, z))
        rows.append(row)
    assert len(rows) == 22 and len(vertices) == 17
    return rows


def minor_signs(rows, rank_only=False):
    # Solve J^T h=0, h_last = -1. The first 21 columns of J^T
    # give the last-row deletion. Cramer's rule supplies all others.
    a = [list(col) for col in zip(*rows)]
    sign = 1
    for i in range(21):
        p = max(range(i, 21), key=lambda j: abs(a[j][i].lo+a[j][i].hi))
        if p != i:
            a[p], a[i] = a[i], a[p]
            sign *= -1
        pivot = a[i][i]
        sign *= pivot.sign()
        inv = pivot.inverse()
        for j in range(i+1, 21):
            if a[j][i].lo == a[j][i].hi == 0:
                continue
            b = a[j][i]*inv
            for k in range(i+1, 22):
                a[j][k] = a[j][k]-b*a[i][k]
    if rank_only:
        return sign
    h = [interval(0) for _ in range(21)]
    for i in range(20, -1, -1):
        h[i] = (a[i][21]-sum(a[i][j]*h[j] for j in range(i+1, 21)))/a[i][i]
    # Moving the replacement column to the last position takes 20-i swaps.
    return [sign*(-1)**i*x.sign() for i, x in enumerate(h)] + [sign]


def main():
    data = Path(__file__).with_name('brackets.txt').read_text(encoding="ascii")
    delta = Fraction(1, 10**44)
    for family, lower, upper in (("A", (2, 2), (1, 3)), ("B", (3, 1), (2, 2))):
        edges = list(rectangle(ONE, *lower)) + list(rectangle(W, *upper))
        counts = Counter()
        previous = Fraction(1, 100)
        total = 0
        for line in data.splitlines():
            name, number, *indices = line.split()
            if name != family:
                continue
            center = Fraction(number)
            lo, hi = center-delta, center+delta
            assert previous < lo < hi < 5
            previous = hi
            left = minor_signs(matrix(edges, lo))
            right = minor_signs(matrix(edges, hi))
            crossing = [i for i in range(22) if left[i] != right[i]]
            assert crossing and crossing == list(map(int, indices)), (name, number, crossing)
            counts.update(crossing)
            domain = Box(interval(lo).lo, interval(hi).hi)
            rows = matrix(edges, domain)
            for i in range(21, -1, -1):
                if i in crossing:
                    continue
                try:
                    minor_signs(rows[:i]+rows[i+1:]+[rows[i]], rank_only=True)
                    break
                except ArithmeticError:
                    pass
            else:
                raise ArithmeticError(f"Unresolved rank at {number}")
            total += 1
        assert total == (46 if family=="A" else 63)
        assert all(counts[i] >= 2 for i in range(22))
        print(family, "disjoint brackets with full rank", total)
        print("Certified crossings by deleted row:", *(counts[i] for i in range(22)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

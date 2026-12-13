"""Exterior ranks for fixed linear observations and varying strip-end planes.

The rank witnesses use ordinary positive integral torus points, evaluated
modulo a prime. The interval tests use the same enclosures as crossings.py.
"""
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path

from crossings import Box, evaluate, interval, negative_exp
from hot import ONE, W, rectangle


P = 1000003


def echelon(rows):
    """Return normalized pivots in insertion order over the prime field."""
    pivots = {}
    for row in rows:
        for i, basis in pivots.items():
            if row[i]:
                row = [(x-row[i]*y) % P for x, y in zip(row, basis)]
        if any(row):
            i = next(i for i, x in enumerate(row) if x)
            inv = pow(row[i], -1, P)
            pivots[i] = [x*inv % P for x in row]
    return pivots


def stresses(edges, point):
    """Basis of ker M^T, omitting the final coordinate fixed by zero sum."""
    def monomial(a):
        d = 1
        for x, c in zip(point, a):
            assert (432*c).denominator == 1
            d = d*pow(x, int(432*c), P) % P
        return d

    n = len(edges)
    columns = {q: [0]*n for _, x, _, z, _ in edges for q in (x, z)}
    for i, (_, x, y, z, _) in enumerate(edges):
        a = 1+monomial(x)
        b = monomial(y)*(1+monomial(z))
        inv = pow(a+b, -1, P)
        columns[x][i], columns[z][i] = a*inv % P, b*inv % P
    pivots = echelon(columns.values())
    assert len(pivots) == len(columns)
    basis = []
    for j in range(n):
        if j in pivots:
            continue
        v = [0]*n
        v[j] = 1
        for i in reversed(pivots):
            v[i] = -sum(a*b for a, b in zip(v, pivots[i])) % P
        assert sum(v) % P == 0
        assert all(sum(a*b for a, b in zip(v, col)) % P == 0
                   for col in columns.values())
        basis.append(v[:-1])
    return basis


def wedges(basis):
    for u, v in combinations(basis, 2):
        yield [(u[i]*v[j]-u[j]*v[i]) % P
               for i, j in combinations(range(len(u)), 2)]


def ranks(name, square, strip):
    within_square, within_strip, mixed = [], [], []
    for k in range(1, 51):
        point = (k+3, k+20, k+43, k+67)
        a, b = stresses(square, point), stresses(strip, point)
        assert len(a) == 3 and len(b) == 2
        within_square.extend(wedges(a))
        within_strip.extend(wedges(b))
        mixed.extend([x*y % P for x in u for y in v] for u in a for v in b)
    result = tuple(len(echelon(rows)) for rows in (within_square, within_strip, mixed))
    assert result == (51, 30, 99)
    print(name, "square, strip and mixed ranks", *result)


def ratios(name, edges, i, j, bounds):
    # The common endpoint q has just these two incident rows. Its column
    # line is the intersection of the end plane with the (i,j) plane.
    q, = set(edges[i][1:4:2]) & set(edges[j][1:4:2])
    assert {h for h, row in enumerate(edges) if q in row[1:4:2]} == {i, j}
    centers = []
    data = Path(__file__).with_name("brackets.txt").read_text(encoding="ascii")
    for line in data.splitlines():
        family, center, *rows = line.split()
        if family == name and str(i) in rows:
            assert str(j) in rows
            centers.append(Fraction(center))
    assert len(centers) >= 2 and len(bounds) == 4
    lo, hi, low, high = map(Fraction, bounds)
    assert hi < low or high < lo
    radius = Fraction(1, 10**44)
    for c, left, right in zip(centers[:2], (lo, low), (hi, high)):
        t = Box(interval(c-radius).lo, interval(c+radius).hi)

        def entry(h):
            _, x, y, z, _ = edges[h]
            a, b, d = (negative_exp(t*evaluate(label)) for label in (x, y, z))
            return (1+a if q == x else b*(1+d))/(1+a+b*(1+d))

        ratio = entry(i)/entry(j)
        assert interval(left).hi < ratio.lo <= ratio.hi < interval(right).lo
    print(name, "rows", i, j, "disjoint ratio bounds", *bounds)


def main():
    assert all(P % d for d in range(2, isqrt(P)+1))
    square = list(rectangle(ONE, 2, 2))
    strip = list(rectangle(W, 1, 3))
    ranks("A", square, strip)
    ratios("A", square+strip, 12, 16, ("1.089", "1.090", "1.097", "1.098"))
    ratios("A", square+strip, 15, 18, (35, 36, 429, 430))
    square = list(rectangle(W, 2, 2))
    strip = list(rectangle(ONE, 3, 1))
    ranks("B", square, strip)
    ratios("B", strip+square, 6, 0, ("0.985", "0.986", "0.906", "0.907"))
    ratios("B", strip+square, 9, 4, (2, 3, 93, 94))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

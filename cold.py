"""Verify the low-temperature exponents for A and B uniformly for P/Q >= 1.

Run with Python 3.9 or later, without third-party packages or data files.
Every label and cost is twelve times its coordinate vector in the ordered
basis (1, sqrt(6), sqrt(10), sqrt(15)). Edge numbers start at zero.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt


RADICANDS = (1, 6, 10, 15)
SCALE = 10 ** 12
FLOORS = tuple(isqrt(d * SCALE ** 2) for d in RADICANDS)
ZERO = (0, 0, 0, 0)
ONE = (12, 0, 0, 0)
U = (12, 0, 6, 0)
V = (12, 0, 0, 4)
W = (0, 6, 0, 0)
ALPHA = (0, 4, 0, 0)


@cache
def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def multiply(a, b):
    out = [0] * 4
    for r, x in zip(RADICANDS, a):
        for t, y in zip(RADICANDS, b):
            common = gcd(r, t)
            index = RADICANDS.index((r * t) // (common * common))
            out[index] += common * x * y
    return tuple(Fraction(x, 12) for x in out)


def integral(a):
    if any(int(q) != q for q in a):
        raise ArithmeticError("Insufficient coordinate denominator")
    return tuple(map(int, a))


@cache
def compare(a, b):
    """Compare exact real costs. An unresolved interval aborts the check."""
    if a == b:
        return 0
    delta = tuple(x - y for x, y in zip(a, b))
    center = sum(n * f for n, f in zip(delta, FLOORS))
    error = sum(map(abs, delta))
    if abs(center) <= error:
        raise ArithmeticError(f"Refine the radical enclosure for {a} versus {b}")
    return 1 if center > 0 else -1


def independent(rows):
    """Expand a four-by-four determinant along the first two rows."""
    def minors(a, b):
        return [a[i] * b[j] - a[j] * b[i] for i, j in combinations(range(4), 2)]

    p = minors(rows[0], rows[1])
    q = minors(rows[2], rows[3])
    return sum(s * x * y for s, x, y in zip((1, -1, 1, 1, -1, 1), p, q[::-1])) != 0


def rectangle(root, m, n):
    labels = {}
    for i in range(m + 1):
        x = root if i == 0 else multiply(labels[i - 1, 0], U)
        for j in range(n + 1):
            labels[i, j] = integral(x)
            x = multiply(x, V)
    if len(set(labels.values())) != (m + 1) * (n + 1):
        raise ArithmeticError("Coincident vertices")
    for di, dj, ratio in ((1, 0, W), (0, 1, ALPHA)):
        for i in range(m + 1 - di):
            for j in range(n + 1 - dj):
                x = labels[i, j]
                yield x, integral(multiply(x, ratio)), labels[i + di, j + dj]


def assignments(edges, indices):
    """All assignments of vertices to distinct incident rows.

    Repeated costs are retained. Even two different assignments of the
    same cost within a single minor must count separately for uniqueness.
    """
    incident = {}
    for i in indices:
        x, y, z = edges[i]
        incident.setdefault(x, []).append((i, ZERO))
        incident.setdefault(z, []).append((i, y))
    choices = sorted(incident.values(), key=len)
    result = []

    def visit(j, unused, cost):
        if j == len(choices):
            result.append((tuple(sorted(unused)), cost))
            return
        for i, weight in choices[j]:
            if i in unused:
                visit(j + 1, unused - {i}, add(cost, weight))

    visit(0, set(indices), ZERO)
    return result


def check_costs(edges, split, lower, upper, k, certificates):
    """Certify the minimum for all r >= 1 by affine comparison.

    The first two entries of each certificate are C(1) and the slope of
    C(r). A partial cost larger at 1 and no smaller in slope can be
    discarded, since all remaining addends have both entries nonnegative.
    """
    odds = {(a, i >= split) for i, (x, y, z) in enumerate(edges)
            for a in (x, y, add(y, z))}
    completions = [(a, b, [a]) for a, b in sorted(odds)] if k == 3 else [(ZERO, False, [])]
    matches = []

    def dominated(cost, slope):
        return any(compare(cost, c) > 0 and compare(slope, s) >= 0
                   for c, s, *_ in certificates)

    @cache
    def derivative_data(chosen):
        cost = slope = ZERO
        choices = []
        for i in chosen:
            x, y, z = edges[i]
            cost = add(cost, add(x, y))
            if i >= split:
                slope = add(slope, add(x, y))
            # The sign of the [x] term does not affect independence.
            choices.append(((ZERO, y), (x, x), (z, z)))
        return cost, slope, choices

    for (lo, lc), (hi, hc) in product(lower, upper):
        unused = lo + hi
        if len(unused) != 5:
            raise ArithmeticError("Incorrect number of unused rows")
        for chosen in combinations(unused, k):
            c, s, choices = derivative_data(chosen)
            base = add(add(lc, hc), c)
            upper_base = add(hc, s)
            if dominated(base, upper_base):
                continue
            for selection in product(*choices):
                cost, slope = base, upper_base
                vectors = []
                for i, (extra, direction) in zip(chosen, selection):
                    cost = add(cost, extra)
                    if i >= split:
                        slope = add(slope, extra)
                    vectors.append(direction)
                if dominated(cost, slope):
                    continue
                for a, is_upper, final in completions:
                    full = add(cost, a)
                    rate = add(slope, a) if is_upper else slope
                    if dominated(full, rate) or not independent(vectors + final):
                        continue
                    if not any(full == c and compare(rate, s) >= 0
                               for c, s, *_ in certificates):
                        raise ArithmeticError(f"Uncovered cost {(full, rate)}")
                    deleted = tuple(i for i in unused if i not in chosen)
                    # Mark every direction other than [y] by its edge number
                    # and the exponent of the selected correction term.
                    corrections = tuple((i, e) for i, (e, _) in zip(chosen, selection) if e != ZERO)
                    matches.append((full, rate, deleted, a, is_upper, chosen, corrections))

    # Each certificate uses a different minor, including at a crossing.
    # Of all terms not strictly dominated, exactly one must occur there.
    for cert in certificates:
        cost, slope, deleted, a, is_upper, chosen, corrections = cert
        selected = [term for term in matches if term[2:5] == cert[2:5]]
        if selected != [cert]:
            raise ArithmeticError(f"Failed uniqueness check for {cert}: {selected}")
        print(f"k={k}, C(1)={cost}, slope={slope}, unique in D={deleted}, a={a}")


def check_slopes(edges, upper, expected):
    """Lower bounds ignoring independence. Each extra upper row costs more."""
    minima = [None] * len(expected)
    for unused, cost in upper:
        for j in range(len(unused) + 1):
            for chosen in combinations(unused, j):
                total = cost
                for i in chosen:
                    total = add(total, add(*edges[i][:2]))
                if minima[j] is None or compare(total, minima[j]) < 0:
                    minima[j] = total
    if tuple(minima) != expected or any(compare(a, b) >= 0 for a, b in zip(minima, minima[1:])):
        raise ArithmeticError(f"Incorrect upper slope bounds {minima}")
    print(f"Minimum upper costs in order of increasing j: {minima}")


def verify(family, shapes, denominator, numerator, slopes):
    print(f"Family {family}")
    lo = list(rectangle(ONE, *shapes[0]))
    hi = list(rectangle(W, *shapes[1]))
    edges = lo + hi
    if len(edges) != 22 or len({q for x, _, z in edges for q in (x, z)}) != 17:
        raise ArithmeticError("Unexpected sample dimensions")
    lower = assignments(edges, range(len(lo)))
    upper = assignments(edges, range(len(lo), len(edges)))
    check_slopes(edges, upper, slopes)
    for k, certificates in ((4, denominator), (3, numerator)):
        check_costs(edges, len(lo), lower, upper, k, certificates)
        j0 = k - len(lower[0][0])
        if not any(cert[1] == slopes[j0] for cert in certificates):
            raise ArithmeticError("No witness of the minimum slope")
        # An upper odds row costs a strictly positive slope increment.
        # Every j > j0 is also strictly more costly by check_slopes.
        for cert in certificates:
            if cert[1] != slopes[j0]:
                continue
            if cert[4] or sum(i >= len(lo) for i in cert[5]) != j0:
                raise ArithmeticError("Incorrect power of r in a witness")

    # For A the exponent is the maximum of the two differences, since
    # only the numerator has two branches. For B it is their minimum.
    differences = [(subtract(d[0], n[0]), subtract(d[1], n[1]))
                   for d, n in product(denominator, numerator)]
    if family == "A":
        expected = [(U, ZERO), (W, add(ONE, W))]
    else:
        wu = integral(multiply(W, U))
        expected = [(wu, add(U, wu)), (add(W, add(U, subtract(V, ONE))),) * 2]
    if differences != expected:
        raise ArithmeticError(f"Incorrect exponent branches {differences}")
    print("All dominance, uniqueness, slope gap and exponent checks passed.")


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def main():
    # Cost at one, slope, deleted rows, odds exponent, upper odds flag,
    # derivative rows, and corrections to the default [y] directions.
    verify("A", ((2, 2), (1, 3)),
           [((198, 58, 46, 42), (92, 26, 16, 20), (13,), ZERO, False, (6, 7, 8, 16), ())],
           [((186, 58, 40, 42), (92, 26, 16, 20), (3, 13), integral(multiply(ALPHA, U)),
             False, (6, 7, 16), ()),
            ((198, 52, 46, 42), (80, 20, 16, 20), (12, 13), ONE, False, (6, 7, 8), ())],
           ((80, 20, 16, 20), (92, 26, 16, 20), (104, 32, 22, 24)))
    verify("B", ((3, 1), (2, 2)),
           [((108, 110, 33, 64), (84, 47, 27, 26), (11,), ZERO, False, (6, 7, 16, 18), ()),
            ((120, 110, 39, 62), (84, 47, 27, 24), (13,), ZERO, False, (6, 7, 16, 17), ((7, U),))],
           [((108, 104, 33, 58), (72, 41, 21, 20), (11, 13), U, False, (6, 7, 16), ())],
           ((60, 35, 21, 20), (72, 41, 21, 20), (84, 47, 27, 24), (96, 53, 33, 30)))


if __name__ == "__main__":
    main()

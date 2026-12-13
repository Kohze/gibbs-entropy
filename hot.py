"""Certify rank in the high-temperature limit of both two-rectangle maps.

Run with Python 3.9 or later. No inputs or third-party packages are needed.
Coordinates in the ordered basis (1, sqrt(6), sqrt(10), sqrt(15)) are
rational. Only scalar field entries are evaluated at the modular roots.
In particular, the four derivative columns stay separate.
"""

from fractions import Fraction
from math import gcd, isqrt


RADICANDS = (1, 6, 10, 15)
PRIME = 241
ROOTS = (1, 27, 97, 225)
ONE = (1, 0, 0, 0)
U = (1, 0, Fraction(1, 2), 0)
V = (1, 0, 0, Fraction(1, 3))
W = (0, Fraction(1, 2), 0, 0)
INV_W = (0, Fraction(1, 3), 0, 0)


def product(a, b):
    """Multiply two field labels in radical coordinates."""
    out = [0] * 4
    for r, x in zip(RADICANDS, a):
        for t, y in zip(RADICANDS, b):
            common = gcd(r, t)
            index = RADICANDS.index((r * t) // (common * common))
            out[index] += common * x * y
    return tuple(out)


def reduce_rational(q):
    return q.numerator * pow(q.denominator, -1, PRIME) % PRIME


def specialize(a):
    return sum(reduce_rational(q) * r for q, r in zip(a, ROOTS)) % PRIME


def verify_specialization():
    if any(PRIME % i == 0 for i in range(2, isqrt(PRIME) + 1)):
        raise ArithmeticError("Composite modulus")
    basis = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    for a in basis:
        for b in basis:
            if specialize(product(a, b)) != specialize(a) * specialize(b) % PRIME:
                raise ArithmeticError("Inconsistent radical images")
    if specialize(ONE) != 1 or product(W, INV_W) != ONE:
        raise ArithmeticError("Invalid unit or field ratio")


def rectangle(root, m, n):
    """Yield root, start, other field, endpoint and start parity sign."""
    labels = {}
    for i in range(m + 1):
        x = root if i == 0 else product(labels[i - 1, 0], U)
        for j in range(n + 1):
            labels[i, j] = x
            x = product(x, V)
    for di, dj, ratio in ((1, 0, W), (0, 1, INV_W)):
        for i in range(m + 1 - di):
            for j in range(n + 1 - dj):
                x = labels[i, j]
                z = labels[i + di, j + dj]
                yield root, x, product(x, ratio), z, (-1) ** (i + j)


def limit_matrix(lower, upper):
    edges = list(rectangle(ONE, *lower)) + list(rectangle(W, *upper))
    vertices = sorted({q for _, x, _, z, _ in edges for q in (x, z)})
    if (len(edges), len(vertices)) != (22, 17):
        raise ArithmeticError("Unexpected rectangle sizes")
    matrix = []
    for root, x, y, z, sign in edges:
        c = tuple(2 * b + d - a for a, b, d in zip(x, y, z))
        # Replace the two lower-left columns in place. The other block's
        # replacement column vanishes on this edge.
        row = [int(q in (x, z)) for q in vertices]
        row[vertices.index(root)] = sign * specialize(c) % PRIME
        factor = specialize(x) ** 2 - specialize(z) ** 2
        row.extend(factor * reduce_rational(q) % PRIME for q in c)
        matrix.append(row)
    return matrix


def determinant(matrix):
    """Gaussian elimination in the prime field, including row-swap signs."""
    rows = [row[:] for row in matrix]
    n = len(rows)
    if any(len(row) != n for row in rows):
        raise ValueError("Expected a square minor")
    result = 1
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            result = -result
        result = result * rows[j][j] % PRIME
        inverse = pow(rows[j][j], -1, PRIME)
        for i in range(j + 1, n):
            scale = rows[i][j] * inverse % PRIME
            rows[i] = [(a - scale * b) % PRIME for a, b in zip(rows[i], rows[j])]
    return result % PRIME


def main():
    verify_specialization()
    for family, lower, upper, expected in (
        ("A", (2, 2), (1, 3), 27),
        ("B", (3, 1), (2, 2), 71),
    ):
        matrix = limit_matrix(lower, upper)
        minors = [determinant(matrix[:j] + matrix[j + 1:]) for j in range(22)]
        if minors[0] != expected or 0 in minors:
            raise ArithmeticError(f"Failed rank certificate for {family}: {minors}")
        print(f"{family}: first-row deletion determinant {minors[0]} modulo {PRIME}")
        print(f"{family}: all 22 deleted-row determinants are nonzero")


if __name__ == "__main__":
    main()

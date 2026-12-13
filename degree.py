"""Check the two bidegree bounds by exact arithmetic in Q(sqrt(6),sqrt(10))."""
from fractions import Fraction as F
from math import gcd

basis = (1, 6, 10, 15)
zero = (0, 0, 0, 0)
one = (1, 0, 0, 0)
u = (1, 0, F(1, 2), 0)
v = (1, 0, 0, F(1, 3))
w = (0, F(1, 2), 0, 0)
inverse_w = (0, F(1, 3), 0, 0)


def mul(a, b):
    out = [0] * 4
    for p, r in zip(basis, a):
        for q, s in zip(basis, b):
            g = gcd(p, q)
            out[basis.index(p*q//(g*g))] += g*r*s
    return tuple(out)


def rectangle(scale, m, n):
    for width, height, step, ratio in ((m, n+1, u, w), (m+1, n, v, inverse_w)):
        start = scale
        for i in range(width):
            x = start
            for j in range(height):
                yield x, mul(x, ratio), mul(x, step)
                x = mul(x, v)
            start = mul(start, u)


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j * x * det([r[:j]+r[j+1:] for r in rows[1:]])
               for j, x in enumerate(rows[0]))


def check(edges, weights, bits, expected, lattice):
    def weight(x):
        return sum(a*b for a, b in zip(weights, x))

    # Each numerator is V_x + X^y V_z. Bit zero selects V_x.
    assert len(edges) == len(bits) == 22 and set(bits) == set("01")
    constraints = [(x, z, weight(y)) if bit == "0" else (z, x, -weight(y))
                   for (x, y, z), bit in zip(edges, bits)]
    h = {x: 0 for x, z, d in constraints}
    assert len(h) == 17 and set(h) == {s for x, y, z in edges for s in (x, z)}
    for _ in range(17):
        for x, z, d in constraints:
            h[x] = min(h[x], h[z] + d - F(1, 1200))
    assert all(h[x] < h[z] + d for x, z, d in constraints)

    # Eliminate the 17 independent vertex columns using their first rows.
    first, rows, pairs, delta = {}, [], [], []
    for i, ((x, y, z), bit) in enumerate(zip(edges, bits)):
        den = [zero, x, y, tuple(a+b for a, b in zip(y, z))]
        least = min(den, key=weight)
        assert sum(weight(p) == weight(least) for p in den) == 1
        vertex, exponent = (x, zero) if bit == "0" else (z, y)
        row = tuple(a-b for a, b in zip(exponent, least))
        rows.append(row)
        j = first.setdefault(vertex, i)
        if i != j:
            pairs.append((i, j))
            delta.append(tuple(a-b for a, b in zip(row, rows[j])))
    assert len(delta) == 5

    # Signed maximal minors give a left relation. Keep the common factor for the degree bound.
    matrix = [[s*x for s, x in zip(lattice, row)] for row in delta]
    assert all(x.denominator == 1 for row in matrix for x in row)
    matrix = [list(map(int, row)) for row in matrix]
    minors = [(-1)**i * det(matrix[:i]+matrix[i+1:]) for i in range(5)]
    divisor = gcd(*minors)
    assert divisor > 0
    kernel = [0] * 22
    for (i, j), a in zip(pairs, minors):
        kernel[i] += a // divisor
        kernel[j] -= a // divisor
    assert gcd(*kernel) == 1
    kernel = [x*divisor for x in kernel]
    assert all(sum(a*b for a, b in zip(kernel, col)) == 0 for col in zip(*rows))
    assert all(sum(a for a, (x, _, _) in zip(kernel, constraints) if x == t) == 0
               for t in h)
    split = next(i for i, (x, y, z) in enumerate(edges) if x == w)
    result = tuple(sum(max(0, a) for a in part)
                   for part in (kernel[:split], kernel[split:]))
    assert result == expected
    print(weights, bits, "cofactor vector", *kernel)
    print("Bidegree lower bounds", *result)
    return kernel


TESTS = [
    ("A", (1, 4, -25, -1), "010111110110", "1101001011", (108264, 17564)),
    ("A", (-4, -10, 12, -7), "010111000100", "0100111011", (2448, 56406)),
    ("A", (-10, 9, 28, -8), "110110001111", "0010111001", (14832, 15912)),
    ("A", (-4, -10, 12, -7), "010111000100", "0110111001", (27696, 39669)),
    ("B", (-1, 2, -3, 3), "0111111011", "000100010111", (54810, 4554)),
    ("B", (-8, -19, 24, -6), "0010110010", "010110110101", (21532, 59444)),
    ("B", (-4, 3, 20, -12), "1000100101", "001111110011", (2232, 3624)),
    ("B", (-1, 2, -3, 3), "0001111101", "100100010111", (21720, 31000)),
]

# Each rectangle separately generates the indicated full lattice.
# The two indexed quadruples in first-occurrence order have coprime determinants.
SHAPES = {"A": ((2, 2), (1, 3)), "B": ((3, 1), (2, 2))}
BASIS_DEN = {"A": (6, 6, 6, 6), "B": (2, 12, 4, 6)}
WITNESSES = {(2, 2): ((1, 2, 9, 10), (3, 5, 6, 8)),
             (1, 3): ((0, 1, 2, 3), (6, 8, 9, 11)),
             (3, 1): ((6, 7, 10, 11), (0, 2, 3, 5))}


def certify_lattice(scale, shape, lattice):
    edges = list(rectangle(scale, *shape))
    labels = list(dict.fromkeys(t for row in edges for t in row))
    coords = [tuple(a*b for a, b in zip(label, lattice)) for label in labels]
    assert all(x.denominator == 1 for v in coords for x in v)
    assert [abs(det([coords[j] for j in ix])) for ix in WITNESSES[shape]] == [243, 80]
    return edges


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert mul(w, inverse_w) == one
    for name, (lower, upper) in SHAPES.items():
        lattice = BASIS_DEN[name]
        lo = certify_lattice(one, lower, lattice)
        hi = certify_lattice(w, upper, lattice)
        checks = [check(lo+hi, weights, a+b, expected, lattice)
                  for k, weights, a, b, expected in TESTS if k == name]
        assert all(any(col) for col in zip(*checks))
        bounds = [max(sum(max(0, x) for x in r[sl]) for r in checks)
                  for sl in (slice(None, len(lo)), slice(len(lo), None))]
        print(name, "block bounds", *bounds, "total", sum(bounds))
        print("Individual conditional row bounds", *(max(map(abs, col)) for col in zip(*checks)))

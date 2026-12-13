"""Independent check of the two-grid exterior spans, using modular arithmetic.

The only imports are from the standard library. The grid scale is one
throughout, since multiplication by a fixed nonzero field element is an
invertible rational linear map. Full rank modulo the prime proves full
rank over Q, as the denominators are products of powers of 2, 3 and 5.
"""
from itertools import combinations, product
from math import comb, isqrt


P = 1000003


def multiply(a, b):
    # Basis 1, sqrt(10), sqrt(15), sqrt(150). The two bits of a basis
    # index record the radicals present. Common radicals give a square.
    result = [0] * 4
    for i, j in product(range(4), repeat=2):
        result[i ^ j] += a[i] * b[j] * (1, 10, 15, 150)[i & j]
    return tuple(x % P for x in result)


def subtract(a, b):
    return tuple((x - y) % P for x, y in zip(a, b))


def grid(m, n):
    u = (1, pow(2, -1, P), 0, 0)
    v = (1, 0, pow(3, -1, P), 0)
    w = (0, 0, 0, pow(10, -1, P))
    inverse_w = (0, 0, 0, pow(15, -1, P))
    zero = (0, 0, 0, 0)
    labels = {}
    for i, j in product(range(m + 1), range(n + 1)):
        x = (1, 0, 0, 0)
        for _ in range(i):
            x = multiply(x, u)
        for _ in range(j):
            x = multiply(x, v)
        labels[i, j] = x
    edges = []
    for di, dj, ratio in ((1, 0, w), (0, 1, inverse_w)):
        for start, x in labels.items():
            i, j = start
            end = (i + di, j + dj)
            if end not in labels:
                continue
            y, z = multiply(x, ratio), labels[end]
            # The negative physical weight picks y+z in the denominator.
            # A zero bit selects the start and a one bit selects the end.
            # Each option records (chosen, other, edge cost, exponent).
            cost = i * dj
            edges.append(((start, end, cost, subtract(subtract(zero, z), y)),
                          (end, start, -cost, subtract(zero, z))))
    return labels, edges


def feasible(vertices, arrows):
    # The inequality is h[chosen] < h[other] + cost. In physical weights
    # the forward cost is -y. Its counterclockwise face sum is positive.
    # Replacing costs by 0 horizontally and i vertically makes every face
    # sum +1. This preserves the sign on every simple directed cycle,
    # because the interior edge contributions cancel.
    #
    # Strict feasibility requires all simple cycle sums to be positive.
    # For integral costs this is equivalent to nonnegative cycle sums
    # after replacing each cost c by (|V|+1)c-1. Test these non-strict
    # difference constraints directly by Bellman-Ford relaxation.
    count = len(vertices)
    h = dict.fromkeys(vertices, 0)
    for _ in range(count):
        changed = False
        for chosen, other, cost, _ in arrows:
            bound = h[other] + (count + 1) * cost - 1
            if h[chosen] > bound:
                h[chosen] = bound
                changed = True
        if not changed:
            return True
    return False


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * x * determinant([r[:j] + r[j+1:] for r in matrix[1:]])
               for j, x in enumerate(matrix[0])) % P


def rank(rows):
    matrix = [list(row) for row in rows]
    if not matrix:
        return 0
    r = 0
    for j in range(len(matrix[0])):
        pivot = next((i for i in range(r, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            continue
        matrix[r], matrix[pivot] = matrix[pivot], matrix[r]
        inverse = pow(matrix[r][j], -1, P)
        for i in range(r + 1, len(matrix)):
            factor = matrix[i][j] * inverse % P
            matrix[i] = [(x - factor * y) % P
                         for x, y in zip(matrix[i], matrix[r])]
        r += 1
    return r


def check(m, n, expected):
    vertices, edges = grid(m, n)
    excess = len(edges) - len(vertices)
    # Index zero retains all edges. Index j+1 deletes edge j.
    lists = [[] for _ in range(len(edges) + 1)]
    for arrows in product(*edges):
        if len({a[0] for a in arrows}) != len(vertices):
            continue
        if not feasible(vertices, arrows):
            continue
        for case, rows in enumerate(lists):
            pivots, residual = {}, []
            for j, (chosen, _, _, exponent) in enumerate(arrows):
                if j + 1 == case:
                    continue
                if chosen in pivots:
                    residual.append(subtract(exponent, pivots[chosen]))
                else:
                    pivots[chosen] = exponent
            if len(pivots) != len(vertices):
                continue
            assert len(residual) == excess - int(case != 0)
            rows.append([determinant([[row[i] for i in cols] for row in residual])
                         for cols in combinations(range(4), len(residual))])
    ranks = [rank(rows) for rows in lists]
    print(m, n, "admissible", len(lists[0]), "rank", ranks[0],
          "deleted ranks", *ranks[1:])
    assert len(lists[0]) == expected
    assert ranks == [comb(4, excess)] + [comb(4, excess - 1)] * len(edges)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert all(P % q for q in range(2, isqrt(P) + 1))
    check(2, 2, 113)
    check(1, 3, 30)
    check(3, 1, 30)

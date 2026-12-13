"""Independent exact check of directions.csv in the original Y coordinates.

Use binomial expansion for the labels, all-pairs distances for the weights
and a four-row determinant after removing the vertex columns. No imports
from the other verification scripts.
"""
import csv
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt
from pathlib import Path


ZERO = (0, 0, 0, 0)
RAD = (1, 6, 10, 15)


def label(family, layer, i, j):
    """Expand w^layer (1+sqrt(10)/2)^i (1+sqrt(15)/3)^j."""
    denominators = (6, 6, 6, 6) if family == "A" else (2, 12, 4, 6)
    out = list(ZERO)
    for a, b in product(range(i+1), range(j+1)):
        n = 6**abs(layer) * 10**a * 15**b
        d = (3 if layer < 0 else 2)**abs(layer) * 2**a * 3**b
        k, = [k for k, r in enumerate(RAD) if r*isqrt(n//r)**2 == n]
        out[k] += Fraction(comb(i, a)*comb(j, b)*isqrt(n//RAD[k])*denominators[k], d)
    assert all(v.denominator == 1 for v in out)
    return tuple(map(int, out))


def determinant(rows):
    assert len(rows) == 4
    result = 0
    for p in permutations(range(4)):
        term = (-1)**sum(a > b for a, b in combinations(p, 2))
        for r, k in zip(rows, p):
            term *= r[k]
        result += term
    return result


def observations(family):
    shapes = ((2, 2), (1, 3)) if family == "A" else ((3, 1), (2, 2))
    edges = []
    seen = set()
    for layer, (m, n) in enumerate(shapes):
        labels = set()
        vertices = set()
        for di, dj in ((1, 0), (0, 1)):
            for i, j in product(range(m+1-di), range(n+1-dj)):
                x = label(family, layer, i, j)
                z = label(family, layer, i+di, j+dj)
                y = label(family, layer+di-dj, i, j)
                labels.update((x, y, z))
                vertices.update((x, z))
                # Each pair gives a term's vertex and its exponential exponent.
                edges.append(((x, ZERO), (x, x), (z, y), (z, tuple(map(sum, zip(y, z))))))
        assert len(vertices) == (m+1)*(n+1) and seen.isdisjoint(vertices)
        seen.update(vertices)
        index = 0
        for rows in combinations(sorted(labels), 4):
            index = gcd(index, determinant(rows))
            if index == 1:
                break
        assert index == 1
    assert len(edges) == 22 and len(seen) == 17
    return edges, sorted(seen)


def check(record, edges, vertices, square):
    i, j = int(record["i"]), int(record["j"])
    assert 0 <= i < j < 22 and (i in square) == (j in square)
    bits = record["bits"]
    assert len(bits) == 22 and set(bits) == set("01")
    weight = [18*int(record["l"+str(k)]) for k in range(4)]

    def cost(u):
        return sum(a*b for a, b in zip(weight, u))

    # Each edge is a list of the four numerator terms. The denominator
    # has the same terms with all Y variables set to one.
    chosen, rows = [], []
    for edge, bit in zip(edges, bits):
        costs = [cost(d) for _, d in edge]
        assert costs.count(min(costs)) == 1
        low = edge[costs.index(min(costs))][1]
        start = 2*int(bit)
        a = min(range(start, start+2), key=costs.__getitem__)
        chosen.append(a)
        v, d = edge[a]
        rows.append((v, tuple(u-t for u, t in zip(d, low))))
    q, d = rows[i]
    assert rows[j] == (q, d) and d == ZERO
    assert {v for v, _ in rows} == set(vertices)

    # D[u,v] bounds h(u)-h(v). Force every other output strictly
    # below h(q), and compare all four numerator terms directly.
    D = {(u, v): 0 if u == v else float("inf") for u, v in product(vertices, repeat=2)}
    for k, (edge, a, (u, diff)) in enumerate(zip(edges, chosen, rows)):
        if k not in (i, j):
            D[u, q] = min(D[u, q], -1-cost(diff))
        for b, (v, d) in enumerate(edge):
            if b != a:
                D[u, v] = min(D[u, v], cost(d)-cost(edge[a][1])-1)
    for t in vertices:
        for u, v in product(vertices, repeat=2):
            D[u, v] = min(D[u, v], D[u, t]+D[t, v])
    h = {u: D[u, q] for u in vertices}
    assert all(D[u, u] == 0 and isinstance(h[u], int) for u in vertices)
    assert h[q] == 0
    for k, (edge, a) in enumerate(zip(edges, chosen)):
        numerator = [h[v]+cost(d) for v, d in edge]
        assert numerator.count(min(numerator)) == 1 and numerator.index(min(numerator)) == a
        value = numerator[a]-min(cost(d) for _, d in edge)
        assert value == 0 if k in (i, j) else value < 0

    # Multiplying h and the exponential exponents within each block by
    # its scale preserves both the strict comparisons and the zero tie.
    # Delete one duplicate, then expand along the 17 vertex pivots.
    for deleted in (i, j):
        extra, degrees = [], []
        for u in vertices:
            indices = [k for k, (v, _) in enumerate(rows) if k != deleted and v == u]
            assert indices and len({k in square for k in indices}) == 1
            pivot = rows[indices[0]][1]
            for k in indices[1:]:
                extra.append(tuple(a-b for a, b in zip(rows[k][1], pivot)))
                degrees.append(k in square)
        assert (degrees.count(True), degrees.count(False)) == ((2, 2) if i in square else (3, 1))
        g = abs(determinant(extra))
        assert g == int(record["minor"]) and g > 1
    return i, j, g


def main():
    with Path(__file__).with_name("directions.csv").open(newline="", encoding="ascii") as f:
        records = list(csv.DictReader(f))
    assert len(records) == 40
    for family in "AB":
        edges, vertices = observations(family)
        square = set(range(12) if family == "A" else range(10, 22))
        tests = [check(r, edges, vertices, square) for r in records if r["family"] == family]
        for name, group in (("square", square), ("strip", set(range(22))-square)):
            tree = [(i, j, g) for i, j, g in tests if i in group]
            assert len(tree) == len(group)-1
            reached = {min(group)}
            for _ in group:
                for i, j, _ in tree:
                    if {i, j} & reached:
                        reached.update((i, j))
            assert reached == group
            print(family, name, len(tree), "edges, smallest minor", min(g for _, _, g in tree))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

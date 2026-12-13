"""Independent verification directly from the eight TeX certificate rows.

Use the basis (1,p,q,pq), a strict-cycle feasibility test and full integer
determinants. This file neither imports nor reads degree.py.
"""
from pathlib import Path
from fractions import Fraction as F
import re

O = (F(0),)*4
I = (F(1),)+O[1:]


def add(*args):
    return tuple(map(sum, zip(*args)))


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def shift(x, label):
    a, b, c, d = x
    if label == "p":
        return b*F(5, 2), a, d*F(5, 2), c
    if label == "q":
        return c*F(5, 3), d*F(5, 3), a, b
    # w = (3/5)pq and w^-1 = (2/5)pq
    return tuple(v * F(3 if label == "w" else 2, 5)
                 for v in shift(shift(x, "p"), "q"))


def observations(shape):
    edges = []
    times = set()
    for k, (m, n) in enumerate(shape):
        for horizontal in [True, False]:
            for i in range(m + int(not horizontal)):
                for j in range(n + int(horizontal)):
                    x = I if k == 0 else shift(I, "w")
                    for z in "p"*i+"q"*j:
                        x = add(x, shift(x, z))
                    a, b = (x, shift(x, "w")) if horizontal else (shift(x, "inv"), x)
                    J = shift(a, "p")
                    assert J == shift(b, "q") and shift(a, "w") == b
                    times.add(a)
                    # Compute all four scaled energies directly.
                    states = (O, a, b, add(a, b, J))
                    fixed = b if horizontal else a
                    edges.append((x, minus(states[3], fixed), fixed, states))
    assert len(times) == 16
    return edges


def det(rows):
    # Fraction-free elimination on each full 21 by 21 deleted-row minor.
    a = [list(r) for r in rows]
    prev = sign = 1
    for i in range(len(a)-1):
        k = next((k for k in range(i, len(a)) if a[k][i]), None)
        if k is None:
            return 0
        if k != i:
            a[i], a[k] = a[k], a[i]
            sign *= -1
        for j in range(i+1, len(a)):
            for h in range(i+1, len(a)):
                v = a[i][i]*a[j][h] - a[j][i]*a[i][h]
                assert v % prev == 0
                a[j][h] = v // prev
        prev = a[i][i]
    return sign*a[-1][-1]


def integral_coords(k, x):
    a, b, c, d = x
    values = (6*a, 3*b, 2*c, 5*d) if k == 'A' else (2*a, 2*b, 2*c, 10*d)
    assert all(v.denominator == 1 for v in values)
    return tuple(map(int, values))


def check(k, shape, weights, bits, split):
    edges = observations(shape)
    labels = sorted({v for x, z, _, _ in edges for v in (x, z)})
    assert len(edges) == len(bits) == 22 and len(labels) == 17
    def cost(x):
        a, b, c, d = x
        return sum(k*v for k, v in zip(weights, (a, 5*d/6, b/2, c/3)))
    # Difference bounds h_i - h_j <= D_ij for feasible leading terms.
    inf = float("inf")
    D = [[inf]*17 for _ in labels]
    rows = []
    for (x, z, y, states), bit in zip(edges, bits):
        i, j = labels.index(x), labels.index(z)
        val = cost(y)
        if bit:
            i, j, val = j, i, -val
        D[i][j] = min(D[i][j], val-F(1, 1200))
        ranked = sorted(states, key=cost)
        assert cost(ranked[0]) < cost(ranked[1])
        rows.append(minus(y if bit else O, ranked[0]) +
                    tuple(int(col == i) for col in range(17)))
    for col in range(17):
        for i in range(17):
            for j in range(17):
                D[i][j] = min(D[i][j], D[i][col]+D[col][j])
    assert all(D[i][i] >= 0 for i in range(17))
    rows = [integral_coords(k, row[:4])+row[4:] for row in rows]
    def cofactors(mat):
        return [(-1)**i * det(mat[:i]+mat[i+1:]) for i in range(22)]
    r = cofactors(rows)
    assert any(r)
    assert all(sum(x*y for x,y in zip(r, col)) == 0 for col in zip(*rows))
    assert sum(r[:split]) == sum(r[split:]) == 0
    for P, Q in [(2, 1), (3, 2), (9, 4), (11, 1), (11, 10), (101, 1), (101, 100)]:
        scaled = [tuple(v*(Q if i < split else P) for v in row[:4])+row[4:]
                  for i, row in enumerate(rows)]
        S, T = (Q, P) if k == "A" else (P, Q)
        assert cofactors(scaled) == [
            v*(S**2*T**2 if (i < split) == (k == "A") else S**3*T)
            for i, v in enumerate(r)]
    return r


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = {"A": ((2, 2), (1, 3)), "B": ((3, 1), (2, 2))}
    record = {"A": [], "B": []}
    cover = {"A": set(), "B": set()}
    tex = Path(__file__).with_name("gibbs_entropy.tex").read_text(encoding="utf-8")
    for line in tex.splitlines():
        if not line.startswith(("A & $(", "B & $(")):
            continue
        k = line[0]
        parts = re.findall(r"-?\d+", line)
        assert len(parts) == 8
        r = check(k, cases[k], list(map(int, parts[:4])),
                       list(map(int, parts[4]+parts[5])), len(parts[4]))
        cover[k].update(i for i,v in enumerate(r) if v)
        split = len(parts[4])
        values = tuple(sum(abs(x) for x in block)//2 for block in (r[:split],r[split:]))
        assert values == tuple(map(int, parts[6:]))
        record[k].append(values)
        print(k, "cofactor vector", *r)
        print(k, "rank 21 and bidegree bounds", *values)
    for k, results in record.items():
        assert len(results) == 4 and len(cover[k]) == 22
        total = sum(map(max, zip(*results)))
        assert total == {"A": 164670, "B": 114254}[k]
        print(k, "total degree at least", total)

"""Print exact samples and check the conditional columns using modular minors.

Use --csv to print the reproducible data table. Every row encodes t by the
four coordinates of sqrt(2)*t in the basis (1,sqrt(6),sqrt(10),sqrt(15)).
All rank calculations refer to the rational map, with no numerical logs.
"""
import csv
import sys
from math import lcm, prod
from certify import box, mul, add, h, p, pivots, inv


def aligned(first, second, factor=1, lower=1):
    w = tuple(factor*x for x in h[1])
    out = [tuple(tuple(lower*v for v in x) for x in row) for row in box(*first)]
    for triple in box(*second):
        row = tuple(mul(w, x) for x in triple)
        if row not in out:
            out.append(row)
    return out


def analyze(name, triples, writer=None):
    n = len(triples)
    L = lcm(*(x.denominator for triple in triples for vector in triple for x in vector))
    def coords(e):
        assert all((L*x).denominator == 1 for x in e)
        return tuple(int(L*x) for x in e)

    # Horizontal = H(1|2) uses H(2); vertical = H(2|1) uses H(1).
    edges = [(coords(x), coords(add(x, j)), coords(y))
             for a, b, j in triples for x, y in ((a, b), (b, a))]
    assert len(set(edges)) == 2*n
    labels = sorted({t for x, z, y in edges for t in (x, z)})
    components = {t: {t} for t in labels}
    for x, z, y in edges:
        joined = components[x] | components[z]
        for t in joined:
            components[t] = joined
    excess = {}
    for x, z, y in edges:
        root = min(components[x])
        excess[root] = excess.get(root, -len(components[x])) + 1
    active = [excess[min(components[x])] > 0 for x, z, y in edges]
    d = sum(max(0, v) for v in excess.values())
    if writer:
        assert n == 16 and d == 5 and sum(active) == 22
        for i, (a, b, j) in enumerate(triples):
            horizontal, vertical = active[2*i:2*i+2]
            assert horizontal or vertical
            writer.writerow([name, i+1, *a, int(vertical), int(horizontal), 1])
        return

    # These examples live in a single four-dimensional exponent space.
    # A nonzero minor at one admissible point certifies the lower bound.
    def D(e):
        return prod(pow(b, k, p) for b, k in zip((2, 3, 5, 7), e)) % p

    jac = []
    for x, z, y in edges:
        weight = D(y)*(1+D(z))
        rho = weight * inv(1+D(x)+weight) % p
        i, j = labels.index(x), labels.index(z)
        row = [0]*len(labels)
        row[i], row[j] = (1-rho) % p, rho
        a, b = D(x)*inv(1+D(x)), D(z)*inv(1+D(z))
        for k in range(4):
            row.append(rho*(1-rho)*(j-i)*(y[k]+b*z[k]-a*x[k]) % p)
        jac.append(row)
    linear = len(pivots([r[:-4] for r in jac])[0])
    full = len(pivots(jac)[0])
    assert linear == 2*n-d and full == min(2*n, linear+4)
    print(name, "temperatures", n, "positive excess", d,
          "incidence rank", linear, "functional rank with joint entropies", n+full)
    if d == 5:
        for i in range(len(edges)):
            reduced = jac[:i] + jac[i+1:]
            if active[i]:
                assert len(pivots(reduced)[0]) == len(reduced)
        print("  All", sum(active), "active conditional-row deletions have full row rank.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    A = aligned((2, 2), (1, 3))
    B = aligned((3, 1), (2, 2))
    if sys.argv[1:] == ["--csv"]:
        data = csv.writer(sys.stdout, lineterminator="\n")
        data.writerow(["sample", "index", "at_one", "at_sqrt6", "at_sqrt10", "at_sqrt15",
                       "uses_H1", "uses_H2", "uses_H12"])
        analyze("A", A, data)
        analyze("B", B, data)
    else:
        for shape in [(2, 1), (2, 2), (1, 5), (2, 3)]:
            analyze(str(shape), box(*shape))
        analyze("A", A)
        analyze("B", B)
        for P, Q in [(2, 1), (3, 2), (9, 4), (11, 1), (11, 10), (101, 1), (101, 100)]:
            for k, shape in [("A", ((2, 2), (1, 3))), ("B", ((3, 1), (2, 2)))]:
                rows = aligned(*shape, P, Q)
                assert len(rows) == 22
                analyze(f"{k}({P},{Q})", rows)

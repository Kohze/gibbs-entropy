"""Certify signs of all 22 deleted-row minors per family for r=1, t>=10.

Each surviving Laplace term has cost C and weight W=|det| prod(x_i),
where det uses the four direction rows multiplied by 12, as in cold.py.
For each deletion verify a unique least-cost term and
    sum_{other terms} W exp(-10(C-C_min)) < W_min/2.
No cancellation among different terms is assumed. The four-by-four
direction determinants, including their internal cancellations, are exact.
"""
from functools import cache
from itertools import combinations, product
from math import prod

from mixes import ALL as DIRECTIONS
from cold import FLOORS, SCALE, ONE, W, rectangle


@cache
def units(a):
    """Enclose 1000*a between two consecutive integers."""
    center = sum(n*f for n, f in zip(a, FLOORS))
    error = sum(abs(n) for n in a[1:])
    lower = 1000*(center-error)//(12*SCALE)
    assert 1000*(center+error) <= (lower+1)*12*SCALE
    return lower


def matchings(edges, indices):
    """Match all vertices in a block and keep their assigned row indices."""
    incident = {}
    for i in indices:
        x, y, z = edges[i]
        incident.setdefault(x, []).append((i, 0))
        incident.setdefault(z, []).append((i, units(y)))
    choices = sorted(incident.items(), key=lambda item: len(item[1]))

    def visit(j, unused, cost, assigned):
        if j == len(choices):
            yield unused, cost, assigned
            return
        x, options = choices[j]
        for i, weight in options:
            if i in unused:
                yield from visit(j+1, unused-{i}, cost+weight, assigned+[(x, i)])

    return list(visit(0, set(indices), 0, []))


@cache
def minors(a, b):
    return [a[i]*b[j]-a[j]*b[i] for i, j in combinations(range(4), 2)]


def determinant(rows):
    p = minors(*rows[:2])
    q = minors(*rows[2:])
    return sum(s*x*y for s, x, y in zip((1, -1, 1, 1, -1, 1), p, q[::-1]))


# E[n]/S >= (100/101)^n >= exp(-n/100). Capping n weakens the bound.
S = 10**40
E = [S]
for _ in range(9000):
    E.append((100*E[-1]+100)//101)


def verify(family, lower, upper):
    lo = list(rectangle(ONE, *lower))
    edges = lo+list(rectangle(W, *upper))
    assert len(edges) == 22 and len({a for x, _, z in edges for a in (x, z)}) == 17
    for x, y, z in edges:
        assert units(x) >= 1000 and units(y) >= 800
        assert 2*(units(x)+1) <= units(z) and units(z)+1 <= 3*units(x)

    @cache
    def directions(chosen):
        options = []
        for i in chosen:
            x, y, z = edges[i]
            options.append(((0, y, 1), (units(x), x, -1), (units(z), z, 1)))
        terms = []
        for selection in product(*options):
            coef = determinant([a for _, a, _ in selection])
            if coef:
                terms.append((sum(c for c, _, _ in selection),
                              coef*prod(s for _, _, s in selection)))
        return sorted(terms)

    @cache
    def total_weight(chosen):
        scale = prod(units(edges[i][0])+1 for i in chosen)
        return scale*sum(abs(coef) for _, coef in directions(chosen))

    blocks = [[] for _ in edges]
    left = matchings(edges, range(len(lo)))
    right = matchings(edges, range(len(lo), len(edges)))
    assert sorted(map(len, (left, right))) == [80, 328]
    for (a, ca, pa), (b, cb, pb) in product(left, right):
        perm = tuple(i for _, i in sorted(pa+pb))
        for d in a | b:
            chosen = tuple(sorted((a | b)-{d}))
            cost = ca+cb+sum(units(edges[i][0])+units(edges[i][1]) for i in chosen)
            blocks[d].append((cost, chosen, perm))

    signs, bounds, costs, weights = [], [], [], []
    for d, assignments in enumerate(blocks):
        # C has at most 17+4*(2+1)=29 individual label contributions.
        # A first pass finds the least lower bound. The second certifies
        # that all other terms exceed even this term's upper bound.
        best = min(c+directions(I)[0][0] for c, I, _ in assignments if directions(I))
        leading = []
        tail = 0
        for c, chosen, perm in assignments:
            # When the base already reaches the cap, all choices use E[-1].
            if c-best-29 >= 9000:
                tail += total_weight(chosen)*E[-1]
                continue
            if not directions(chosen):
                continue
            xs = [units(edges[i][0]) for i in chosen]
            subtotal = 0
            for extra, coef in directions(chosen):
                if c+extra == best:
                    p = perm+chosen
                    assert sorted(p) == [i for i in range(22) if i != d]
                    parity = sum(a > b for a, b in combinations(p, 2)) % 2
                    leading.append((-1)**parity * coef * prod(xs))
                else:
                    gap = c+extra-best-29
                    assert gap > 0
                    subtotal += abs(coef)*E[min(gap, 9000)]
            tail += prod(x+1 for x in xs)*subtotal
        assert len(leading) == 1
        weight = abs(leading[0])*S
        assert 2*tail < weight
        bounds.append((1000*tail+weight-1)//weight)
        costs.append(best)
        weights.append(abs(leading[0]))
        signs.append("+" if leading[0] > 0 else "-")

    # Each |minor|, with shared factor removed, lies between 1/5
    # and 3 times (rounded-down leading weight)*exp(-t*exact cost).
    # In the original normal there is also a factor 1 <= Z_i <= 2.
    # Other indices cannot attain the least exponential cost.
    assert {i for i,c in enumerate(costs) if c <= min(costs)+29} == (
        {13,17} if family=="A" else {11,17})
    for v in DIRECTIONS[family]:
        primary = min(v,key=lambda i: costs[i])
        assert all(i == primary or costs[i] - costs[primary] > 29 for i in v)
        assert (1 if signs[primary]=="+" else -1)*(-1)**primary*v[primary] > 0
        negative = 0
        for i,k in v.items():
            if (1 if signs[i]=="+" else -1)*(-1)**i*k < 0:
                gap = costs[i] - costs[primary] - 29
                assert gap > 0
                negative += abs(k)*weights[i]*E[min(gap,9000)]
        assert 30*negative < abs(v[primary])*weights[primary]*S
    print(f"{family}: fixed mixtures nonsingular")
    print(f"{family}: t>=10, signs in deletion order 0-21: {''.join(signs)}")
    print(f"{family}: maximum certified tail ratio <= {max(bounds)}/1000")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify("A", (2, 2), (1, 3))
    verify("B", (3, 1), (2, 2))

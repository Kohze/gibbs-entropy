"""Classify minimum-cost positive blocks of excess 1 to 4, up to scaling.

Delete leaf edges before enumerating. A deletion preserves excess and cannot
reclaim a temperature by minimality. At these costs the remaining positive
components cannot split across blocks by the cost bound. The charging
inequality excludes three or more positive components. For two, one is
directly above the other and a common start fixes their relative position.

Run with Python 3.9 or later. Uses degree.py and exterior.py.
"""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb

from degree import rectangle, one
from exterior import admissible, wedge, Span


COST = (0, 7, 10, 12, 15)


def end(edge):
    i, j, vertical = edge
    return (i+1-vertical, j+vertical)


def starts(edges, direction):
    return {(i, j) for i, j, k in edges if k == direction}


def counts(edges):
    return Counter(p for e in edges for p in (e[:2], end(e)))


@cache
def components(d, budget):
    """Minimum degree two, bounding box anchored at the origin."""
    result = []
    # Connectedness implies consecutive occupied rows and columns.
    # Their counts r,c satisfy r+c <= z-d for z vertices.
    for z in range(COST[d]-d, budget-d+1):
        for c in range(2, z-d-1):
            for r in range(2, z-d-c+1):
                grid = list(product(range(c), range(r)))
                for subset in combinations(grid, z):
                    points = set(subset)
                    if len({x for x, y in points}) != c or len({y for x, y in points}) != r:
                        continue
                    possible = [e for x, y in subset for e in ((x,y,0), (x,y,1)) if end(e) in points]
                    for edges in combinations(possible, z+d):
                        deg = counts(edges)
                        if any(deg[p] < 2 for p in points):
                            continue
                        seen = {subset[0]}
                        for _ in range(z):
                            for e in edges:
                                if e[:2] in seen or end(e) in seen:
                                    seen.update((e[:2], end(e)))
                        if seen == points:
                            result.append(edges)
    return result


def blocks(d):
    for edges in components(d, COST[d]):
        yield (edges,)
    for a in range(1, d):
        b = d-a
        for lower, upper in product(components(a, COST[d]-b-2), components(b, COST[d]-a-2)):
            hs, vs = starts(lower, 0), starts(upper, 1)
            translations = {(i-x, j-y) for i, j in hs for x, y in vs}
            for p, q in sorted(translations):
                shifted = tuple((x+p, y+q, k) for x, y, k in upper)
                common = hs & starts(shifted, 1)
                if len(lower)+len(upper)-len(common) == COST[d]:
                    yield lower, shifted


def closure(block, d):
    """One temperature (i,j,l) supplies H in layer l and V in l+1."""
    params = {(i, j, layer-k) for layer, g in enumerate(block) for i, j, k in g}
    assert len(params) == COST[d]
    for layer in range(-1, len(block)+1):
        edges = {(i, j, layer-l) for i, j, l in params if layer-l in (0, 1)}
        while edges:
            degrees = counts(edges)
            core = {e for e in edges if min(degrees[e[:2]], degrees[end(e)]) >= 2}
            if edges == core:
                break
            edges = core
        assert edges == (set(block[layer]) if 0 <= layer < len(block) else set())
    return frozenset(params)


def normalized(edges):
    # Multiplication by a common nonzero field element is invertible.
    i, j = (min(e[k] for e in edges) for k in (0, 1))
    return tuple((x-i, y-j, k) for x, y, k in edges)


def check_component(edges):
    """Test full and individual deletion spans at negative physical weight."""
    m, n = (max(end(e)[k] for e in edges) for k in (0, 1))
    vertices = sorted(counts(edges))
    pairs = [(vertices.index(e[:2]), vertices.index(end(e))) for e in edges]
    keys = [(i, j, k) for k in (0, 1) for i in range(m+k) for j in range(n+1-k)]
    lookup = dict(zip(keys, rectangle(one, m, n)))
    triples = [lookup[e] for e in edges]
    labels = {}
    choices = []
    for (i, j), (x, y, z) in zip(pairs, triples):
        assert labels.setdefault(i, x) == x and labels.setdefault(j, z) == z
        choices.append((tuple(-a-b for a, b in zip(y, z)), tuple(-b for b in z)))
    assert len(set(labels.values())) == len(vertices)
    d = len(edges)-len(vertices)
    spans = [Span(comb(4, d))] + [Span(comb(4, d-1)) for _ in edges]
    count = 0
    for bits in product(range(2), repeat=len(edges)):
        if not admissible(vertices, pairs, bits):
            continue
        count += 1
        for case, span in enumerate(spans):
            if span.full():
                continue
            first, rows = {}, []
            for i, bit in enumerate(bits):
                if case == i+1:
                    continue
                q = pairs[i][bit]
                exponent = choices[i][bit]
                if q in first:
                    rows.append([x-y for x, y in zip(exponent, first[q])])
                else:
                    first[q] = exponent
            if len(first) == len(vertices):
                assert len(rows) == d-int(case > 0)
                span.append(wedge(rows))  # Includes wedge([]) == [1].
    assert all(s.full() for s in spans), edges
    return d, len(edges), count, len(spans[0].basis), len(spans[1].basis)


def main():
    shapes = set()
    for d, expected in enumerate((2, 7, 1, 28), 1):
        candidates = list(blocks(d))
        assert len({closure(b, d) for b in candidates}) == len(candidates) == expected
        sizes = Counter(tuple(len(g) for g in b) for b in candidates)
        print(f"d={d}, {expected} blocks by ordered core edge counts: {dict(sorted(sizes.items()))}")
        shapes.update(normalized(g) for b in candidates for g in b)
    assert len(shapes) == 25
    print("excess edges admissible full-rank each-deleted-rank shapes")
    for result, number in sorted(Counter(map(check_component, shapes)).items()):
        print(*result, number)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

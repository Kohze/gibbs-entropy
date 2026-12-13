"""Check all encounters between two minimum-cost blocks at 22 temperatures.

Run with Python 3.9 or later. Coordinates (i,j,l) mean u^i v^j w^l.
A temperature is indexed by the start of its horizontal edge. Any common
vertex, including a companion vertex, determines a translation of the
second block. All other placements are disjoint copies of the two graphs.
Counts distinguish the ordered pair of shapes and the translation.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import product

from grids import blocks, closure


def translate(p, delta):
    return tuple(x+y for x, y in zip(p, delta))


@cache
def endpoints(edge):
    (i, j, layer), vertical = edge
    z = layer + vertical
    return (i, j, z), (i+1-vertical, j+vertical, z)


def shapes(d):
    for block in blocks(d):
        params = closure(block, d)
        vertices = {v for edge in product(params, (0, 1)) for v in endpoints(edge)}
        yield params, vertices


def classify(params):
    """Rebuild both rows, prune leaves, then group positive cores by sharing."""
    edges = set(product(params, (0, 1)))
    while True:
        degree = Counter(v for e in edges for v in endpoints(e))
        keep = {e for e in edges if all(degree[v] >= 2 for v in endpoints(e))}
        if keep == edges:
            break
        edges = keep

    incident = defaultdict(set)
    for e in edges:
        for v in endpoints(e):
            incident[v].add(e)
    groups = []
    unicyclic = 0
    while edges:
        todo = [edges.pop()]
        component = set()
        vertices = set()
        while todo:
            edge = todo.pop()
            component.add(edge)
            for v in endpoints(edge):
                vertices.add(v)
                new = incident[v] & edges
                edges.difference_update(new)
                todo.extend(new)
        excess = len(component) - len(vertices)
        assert excess >= 0
        if not excess:
            unicyclic += 1
            continue
        used = {p for p, direction in component}
        separate = []
        for d, other in groups:
            if used & other:
                used.update(other)
                excess += d
            else:
                separate.append((d, other))
        groups = separate + [(excess, used)]
    return sorted(groups, key=lambda group: group[0], reverse=True), unicyclic


def check(a, b):
    counts = Counter()
    for (p, v), (q, w) in product(shapes(a), shapes(b)):
        shifts = {tuple(i-j for i, j in zip(x, y)) for x in v for y in w}
        for delta in shifts:
            moved = {translate(t, delta) for t in q}
            if p & moved:
                continue  # Fewer than 22 distinct temperatures.
            groups, cycles = classify(p | moved)
            if len(groups) == 2:
                assert groups == [(a, p), (b, moved)]
                assert cycles in (0, 1)
                counts["two"] += 1
                counts["with_free_cycle"] += cycles
            else:
                assert len(groups) == 1 and groups[0][0] >= 6
                counts["one"] += 1
    return counts["two"], counts["with_free_cycle"], counts["one"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("excesses  encounters  two blocks  with free cycle*  one block")
    for a, b, expected in [(4, 1, (4748, 192, 496)), (3, 2, (616, 56, 44))]:
        two, cycles, one = check(a, b)
        assert (two, cycles, one) == expected
        print(f"{a}+{b} {two+one:16} {two:11} {cycles:17} {one:10}")
    print("* Included in the two-block count.")

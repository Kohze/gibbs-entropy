"""Exterior powers for the two-rectangle theorem, using only exact arithmetic."""
from itertools import combinations, product
from math import comb
from fractions import Fraction
from degree import rectangle, one, det


def all_arrows(m, n):
    # The vertex order agrees with the order in rectangle().
    v = list(product(range(m+1), range(n+1)))
    ed = [(v.index((i,j)), v.index((i+1,j)))
          for i in range(m) for j in range(n+1)]
    ed += [(v.index((i,j)), v.index((i,j+1)))
           for i in range(m+1) for j in range(n)]
    return v, ed


def admissible(vertices, ed, bits):
    # Bits 0 and 1 choose the initial and final vertex, respectively.
    # A directed edge points from the chosen to the other vertex.
    adj = [[] for _ in vertices]
    for (x,z), b in zip(ed, bits):
        i,j = (x,z) if not b else (z,x)
        adj[i].append(j)
    if not all(adj):
        return False

    def check_cycle(first, x, path, area):
        a,b = vertices[x]
        for j in adj[x]:
            c,d = vertices[j]
            s = area + a*d - b*c
            if j == first and s <= 0:
                return False
            if j > first and j not in path:
                if not check_cycle(first, j, path | {j}, s):
                    return False
        return True
    return all(check_cycle(x,x,{x},0) for x in range(len(vertices)))


def wedge(rows):
    return [det([[row[i] for i in idx] for row in rows])
            for idx in combinations(range(4),len(rows))]


class Span:
    def __init__(self, d):
        self.basis = {}
        self.dimension = d

    def full(self):
        return len(self.basis) == self.dimension

    def append(self, row):
        for j, v in self.basis.items():
            row = [x - row[j]*y for x,y in zip(row,v)]
        i = next((i for i,x in enumerate(row) if x),None)
        if i is not None:
            self.basis[i] = [Fraction(x,row[i]) for x in row]


def check(m,n):
    vertices, ed = all_arrows(m,n)
    triples = list(rectangle(one,m,n))
    assert len(triples) == len(ed)
    labels = {}
    for (i,j),(x,y,z) in zip(ed,triples):
        assert labels.setdefault(i,x) == x and labels.setdefault(j,z) == z
    assert len(set(labels.values())) == len(vertices)
    d = len(ed) - len(vertices)
    ranks = [Span(comb(4,d))]+[Span(comb(4,d-1)) for _ in ed]
    count = 0
    for bits in product(range(2),repeat=len(ed)):
        if not admissible(vertices, ed, bits):
            continue
        count += 1
        exps = [tuple(-c if b else -a-c for a,c in zip(y,z))
                for b,(_,y,z) in zip(bits,triples)]
        for case,span in enumerate(ranks):
            if span.full():
                continue
            first,rows = {},[]
            for i,edge in enumerate(ed):
                if case == i+1:
                    continue
                q = edge[bits[i]]
                if q in first:
                    rows.append([x-y for x,y in zip(exps[i],first[q])])
                else:
                    first[q] = exps[i]
            if len(first)==len(vertices):
                assert len(rows)==d-int(case>0)
                span.append(wedge(rows))
    got = [len(span.basis) for span in ranks]
    print(m,n,"admissible",count,"rank",got[0],"deleted ranks",*got[1:])
    assert all(span.full() for span in ranks)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for shape in ((2,2),(1,3),(3,1)):
        check(*shape)

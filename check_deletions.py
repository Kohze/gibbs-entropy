"""Finite controls for Theorem 15. Run with python -B check_deletions.py."""
from itertools import combinations
from math import comb
from simplex import table


def graph_excess(m, removed):
    # A vertex is u^i v^k w^s after dividing by a.
    adj = {}
    for i in range(m + 1):
        for j in range(m + 1 - i):
            for k in range(m + 1 - i - j):
                if j == k == 0 and i in removed:
                    continue
                s = j + k
                for a, b in [((i,k,s), (i+1,k,s)), ((i,k,s+1), (i,k+1,s+1))]:
                    adj.setdefault(a, set()).add(b)
                    adj.setdefault(b, set()).add(a)
    n = comb(m + 3, 3) - len(removed)
    assert sum(map(len, adj.values())) == 4*n
    todo = set(adj)
    excess = 0
    while todo:
        stack = [todo.pop()]
        vertices = twice_edges = 0
        while stack:
            a = stack.pop()
            vertices += 1
            twice_edges += len(adj[a])
            for b in adj[a]:
                if b in todo:
                    todo.remove(b)
                    stack.append(b)
        excess += max(0, twice_edges//2 - vertices)
    return excess


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    relaxed = table(comb(33,2)-2)
    cases = graphs = 0
    print("m h N delta rank graphs")
    for m in range(31):
        delta = comb(m+3,2)-2
        for h in range(m//3+1):
            n = comb(m+3,3)-h
            assert relaxed[delta-1][0] < n <= relaxed[delta][0]
            if m <= 10:
                tests = list(combinations(range(m+1), h))
            else:
                tests = sorted({tuple(range(h)), tuple(range(m+1-h,m+1)),
                                tuple(range(0,2*h,2))})
            for removed in tests:
                assert graph_excess(m, removed) == n-delta, (m,h,removed)
            cases += 1
            graphs += len(tests)
            print(m,h,n,delta,2*n+delta+min(4,n-delta),len(tests))
    # Negative control: at m=3 the relaxation no longer certifies delta=13 at h=2.
    # This simply tests the relaxed lower bound at its first uncovered size.
    assert relaxed[12][0] == 18
    print("Verified",cases,"sizes and",graphs,"explicit graphs.")


if __name__ == "__main__":
    main()

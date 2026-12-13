"""Cold exponents after projection along a sparse direction, r=1."""
from functools import cache, cmp_to_key
from cold import (add, compare, independent, assignments, ONE, W, ZERO, rectangle)
from itertools import product, combinations


def analyze(name, desired):
    lo, hi = ((2,2),(1,3)) if name=="A" else ((3,1),(2,2))
    E = list(rectangle(ONE, *lo))
    mid = len(E)
    E += list(rectangle(W, *hi))
    L = assignments(E, range(mid))
    R = assignments(E, range(mid, 22))
    odds = sorted({a for x,y,z in E for a in (x,y,add(y,z))},key=cmp_to_key(compare))

    @cache
    def cheapest(rows):
        """Keep all minimizers, rejecting only strictly costlier terms."""
        best = None
        witnesses = []
        opts = []
        for i in rows:
            x,y,z = E[i]
            opts.append([(add(add(x,y),c),vec) for c,vec in ((ZERO,y),(x,x),(z,z))])
        # Target exponents are distinct and sorted. For each fixed
        # direction selection the first independent target is cheapest.
        for sel in product(*opts):
            exp = ZERO
            for c,_ in sel:
                exp = add(exp,c)
            vecs = [q[1] for q in sel]
            for a in (odds if len(rows)==3 else [ZERO]):
                cost = add(exp,a)
                if best is not None and compare(cost,best)>0:
                    break
                if independent(vecs+([a] if a!=ZERO else [])):
                    if best!=cost:
                        best,witnesses=cost,[]
                    witnesses.append((a,tuple(vecs)))
                    break
        return best,witnesses

    best = {}
    witness = {}
    for (li,lc),(ri,rc) in product(L,R):
        ids=li+ri
        for i in ids:
            if i not in desired:
                continue
            for j in (None,)+ids:
                if i==j:
                    continue
                chosen=tuple(k for k in ids if k!=i and k!=j)
                val,w=cheapest(chosen)
                if val is None:
                    continue
                cost=add(val,add(lc,rc))
                key=(i,len(chosen))
                if key not in best or compare(cost,best[key]) < 0:
                    best[key]=cost
                    witness[key]=[]
                if best[key]==cost:
                    witness[key].extend((j,a,chosen,vecs) for a,vecs in w)
    return best,witness

def check(name,ids,lead,c4,c3,other):
    costs, hits = analyze(name,ids)
    for k,target in ((4,c4),(3,c3)):
        for i in ids:
            if i not in lead:
                assert compare(costs[i,k],target)>0
                continue
            assert costs[i,k]==target
            # One term at each indicated second omitted row, so no
            # other matching or choice of directions can cancel it.
            if k==4:
                assert len(hits[i,k])==1
            else:
                assert sorted(row[0] for row in hits[i,k])==other
        print(name, "k", k, "least cost x12", target, "first deletions", lead)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check("A",[0,2,6],[0,6],(198,60,52,46),(186,58,46,42),[13,17])
    check("B",[7,12,20],[7],(108,112,33,64),(108,106,33,58),[13,18])

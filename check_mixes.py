"""Check coincident deletions and rule out the other two-row supports.
All signs used for exclusion are certified by Arb or follow from crossings.
"""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
from flint import ctx, arb
from hot import rectangle, ONE, W
from regularity import evaluate_edges
from mixes import DIRECTIONS


def classes(family):
    lo, hi = ((2, 2), (1, 3)) if family=="A" else ((3, 1), (2, 2))
    E = list(rectangle(ONE, *lo)) + list(rectangle(W, *hi))
    incident = {}
    for i,(_,x,y,z,_) in enumerate(E):
        for v in (x,z):
            incident.setdefault(v,set()).add(i)
    parts = [{i} for i in range(22)]
    for pair in incident.values():
        if len(pair)==2:
            i,j = pair
            merged = parts[i] | parts[j]
            for k in merged:
                parts[k] = merged
    return parts


def surrounds(normals, i, j):
    def det(x,y):
        return x[i]*y[j]-x[j]*y[i]
    for x,y,z in combinations(normals,3):
        q = (det(x,y),det(y,z),det(z,x))
        if all(a>0 for a in q) or all(a<0 for a in q):
            return True
    return False


def rule_out(family):
    parts = classes(family)
    signs = [[1]*22]
    data = Path(__file__).with_name('brackets.txt').read_text(encoding="ascii")
    for line in data.splitlines():
        name,center,*indices = line.split()
        if name != family:
            continue
        hits = set(map(int,indices))
        assert hits == parts[min(hits)]
        signs.append([(-x if k in hits else x) for k,x in enumerate(signs[-1])])
    groups = {tuple(sorted(v)) for v in parts}
    assert len(groups) == 14
    assert all(len(set(col))==2 for col in zip(*signs))
    calc = evaluate_edges(family, normals=True)
    ticks = (1,52,68,118,151,155,172,495) if family=='A' else (1,7,129,154,169)
    samples = [calc(arb(t)/100) for t in ticks]
    same = three = 0
    survivors = set()
    for i,j in combinations(range(22),2):
        if j in parts[i]:
            same += 1
        elif surrounds(samples,i,j):
            three += 1
        else:
            survivors.add((i,j))
    print(family, "common-zero and triangle exclusions:",same,three)
    assert survivors=={tuple(sorted(v)) for v in DIRECTIONS[family] if len(v)==2}
    print(family, "admissible pairs:",sorted(survivors))


def transverse():
    # A vector preserving a positive angle to the tangent spaces at the cold
    # endpoint in family B has to use row 11 or 17. On every triple with
    # such a row the following finite normals surround the origin.
    calc = evaluate_edges("B",normals=True)
    samples = [calc(arb(t)/100) for t in (1,7,53,55,56,150,158,850)]

    def det(x,y,z):
        a,b,c=x
        d,e,f=y
        g,h,i=z
        return a*(e*i-h*f)-b*(d*i-f*g)+c*(d*h-e*g)

    def has_tetrahedron(ids):
        vs = [tuple(x[j] for j in ids) for x in samples]
        for x,y,z,t in combinations(vs,4):
            q = (det(y,z,t),-det(x,z,t),det(x,y,t),-det(x,y,z))
            if all(a>0 for a in q) or all(a<0 for a in q):
                return True
        return False

    count=0
    for ids in combinations(range(22),3):
        if 11 in ids or 17 in ids:
            assert has_tetrahedron(ids), ids
            count+=1
    print("B: excluded",count,"triples meeting a dominant cold row")


def narrow_failure():
    # The candidate 200*(-e_0+51*e_2)-e_13 is a negative control.
    f = evaluate_edges("A",normals=True)
    for t,sign in ((515,1),(517,-1),(519,1)):
        a = f(arb(t)/1000)
        assert a[13] > 0
        assert sign*(200*(-a[0]+51*a[2])-a[13]) > 0
    print("A: rejected direction has two sign changes inside (0.515,0.519)")


def displaced():
    # A finite obstruction at a different rational relative scale.
    parts = classes("A")
    calc = evaluate_edges("A",normals=True,ratio=Fraction(6,5))
    normals = [calc(arb(t)/100) for t in (1,26,47,68,94,133,285)]
    for row in zip(*normals):
        assert any(z>0 for z in row) and any(z<0 for z in row)
    for i,j in combinations(range(22),2):
        assert j in parts[i] or surrounds(normals,i,j)
    print("A at ratio 6/5: all pairs excluded")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 512
    for name in "AB":
        rule_out(name)
    displaced()
    transverse()
    narrow_failure()

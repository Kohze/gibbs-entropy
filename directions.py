"""Directional lower bounds. Only integer linear algebra is needed.

Read directions.csv as data. For each witness generate feasible vertex
weights, verify all strict monomial choices and compute a full determinant.
"""
from csv import DictReader
from pathlib import Path
from degree import SHAPES, BASIS_DEN, one, w, rectangle
from check_degree import det


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def plus(a,b):
    return tuple(i+j for i,j in zip(a,b))


def minus(a,b):
    return tuple(i-j for i,j in zip(a,b))


def data(family):
    def coords(x):
        a = [u*v for u,v in zip(x,BASIS_DEN[family])]
        assert all(q.denominator==1 for q in a)
        return tuple(map(int,a))
    lo,hi = SHAPES[family]
    edges = list(rectangle(one,*lo))+list(rectangle(w,*hi))
    return [(coords(x),coords(y),coords(z)) for x,y,z in edges]


def check(edges,weight,bits,i,j):
    zero = (0,0,0,0)
    vertices = sorted({q for x,_,z in edges for q in (x,z)})
    assert len(edges) == len(bits) == 22 and len(vertices)==17
    assert 0 <= i < j < len(edges)
    rows, selected, constraints, costs = [], [], [], []
    for (x,y,z),bit in zip(edges,bits):
        options = [zero,x,y,plus(y,z)]
        values = [dot(weight,a) for a in options]
        assert len(set(values))==4 or (
            values[0]!=values[1] and values[2]!=values[3] and values.count(min(values))==1)
        low = options[values.index(min(values))]
        charges = [minus(min(options[k:k+2],key=lambda a:dot(weight,a)),low)
                   for k in (0,2)]
        b = int(bit)
        s,t = (x,z) if b==0 else (z,x)
        delta = dot(weight,charges[1-b])-dot(weight,charges[b])
        constraints.append((s,t,16*delta-1))
        selected.append(s)
        costs.append(dot(weight,charges[b]))
        rows.append(list(charges[b])+[int(q==s) for q in vertices])

    assert rows[i]==rows[j] and costs[i]==0 and set(selected)==set(vertices)
    # Choose the selected vertex of rows i,j strictly above all others.
    q = selected[i]
    constraints.extend((p,q,-1) for p in vertices if p!=q)
    h = dict.fromkeys(vertices,0)
    for _ in vertices:
        for x,y,k in constraints:
            h[x] = min(h[x],h[y]+k)
    assert all(h[x]<=h[y]+k for x,y,k in constraints)
    output = [h[p]+16*c for p,c in zip(selected,costs)]
    assert [k for k,t in enumerate(output) if t==max(output)]==[i,j]
    g = abs(det(rows[:i]+rows[i+1:]))
    assert g>1 and g==abs(det(rows[:j]+rows[j+1:]))
    return g


def main():
    with Path(__file__).with_name("directions.csv").open(newline="",encoding="ascii") as f:
        records = list(DictReader(f))
    assert len(records)==40
    for family in "AB":
        E = data(family)
        split = 12 if family=="A" else 10
        labels = list(range(22))
        bounds = {"square":[],"strip":[]}
        for row in records:
            if row["family"]!=family:
                continue
            i,j = int(row["i"]),int(row["j"])
            weight = tuple(int(row["l"+str(k)]) for k in range(4))
            assert (i<split)==(j<split) and labels[i]!=labels[j]
            g = check(E,weight,row["bits"],i,j)
            assert g == int(row["minor"])
            group = "square" if (i<split)==(family=="A") else "strip"
            bounds[group].append(g)
            prev = labels[j]
            labels = [labels[i] if v==prev else v for v in labels]
        assert len(set(labels))==2
        for group, number in (("square",11),("strip",9)):
            assert len(bounds[group])==number
            print(family, group, "tree edges",number,"minimum minor",min(bounds[group]))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

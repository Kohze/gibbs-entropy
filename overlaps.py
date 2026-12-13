"""Check both full grids at every nonseparated scale in Section 12.
A triple (i,j,k) is a temperature u^i v^j w^k / sqrt(2), or a
gap label u^i v^j w^k when used as a vertex. Signs are exact.
"""
from collections import Counter
def box(m,n,shift=0):
    return {(i,j,shift) for i in range(m) for j in range(n+1)}|{(i,j,shift-1) for i in range(m+1) for j in range(n)}
def labels(B):
    return {(i+a,j+b,k+b0) for i,j,k in B for a,b,b0 in [(0,0,0),(1,0,0),(0,0,1),(0,1,1)]}
def info(B):
    L=labels(B)
    alias={x:{x} for x in L}
    edges=[]
    for i,j,k in B:
        for x,y in [((i,j,k),(i+1,j,k)),((i,j,k+1),(i,j+1,k+1))]:
            edges.append((x,y))
            z=alias[x]|alias[y]
            for t in z:alias[t]=z
    excess=Counter(min(alias[x]) for x,y in edges)
    pos=sorted([d-len(alias[x]) for x,d in excess.items() if d>len(alias[x])])
    return len(B),sum(pos)-4,tuple(pos)
def check(m,n,h,v):
    a=box(m,n)
    b=box(h,v,1)
    cases={(i-l,j-r,k-s) for i,j,k in labels(a) for l,r,s in labels(b)}
    out=Counter()
    bad=set()
    for i,j,k in sorted(cases):
        z=info(a|{(l+i,r+j,s+k) for l,r,s in b})
        out[z]+=1
        if z[1]<=0:
            bad.add((i,j,k))
            assert z==(15,0,(4,))
        if (i,j,k)==(0,0,1):
            assert z[0]==22 and z[1]==2
    assert bad=={(i,j,-1) for i in [0,1] for j in [-1,0]}
    print('Rectangles',m,n,h,v,'encounters',len(cases))
    print('Independent:',sorted(bad))
    print('Size, defect, individual excesses and number of shifts')
    for key,value in sorted(out.items()):
        print(key,value)
if not __debug__:
    raise RuntimeError('Enable assertions')
for args in [(2,2,1,3),(3,1,2,2)]:check(*args)

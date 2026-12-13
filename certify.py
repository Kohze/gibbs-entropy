"""Reproduce the two-site ranks using one exact finite-field evaluation.
Standard library only. All graph labels are integers in a scaled radical basis.
"""
from fractions import Fraction as F
from math import gcd, lcm, prod, isqrt

p = 1000003
assert all(p % i for i in range(2, isqrt(p)+1))
basis = (1, 6, 10, 15)
one = (1,0,0,0)
def mul(v,w):
    out = [F(0)]*4
    for i,x in zip(basis,v):
        for j,y in zip(basis,w):
            d = gcd(i,j)
            out[basis.index(i*j//(d*d))] += d*x*y
    return tuple(out)
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def power(u,k):
    ans = one
    for _ in range(k):
        ans = mul(ans,u)
    return ans

# Horizontal and vertical starts use the first or the second spin as denominator.
# Triples encode (t*a, t*b, t*J). The temperature is never rounded.
h = (one,(0,F(1,2),0,0),(0,0,F(1,2),0))
v = ((0,F(1,3),0,0),one,(0,0,0,F(1,3)))
u1,u2 = add(one,h[2]),add(one,v[2])
def box(m,n):
    triples=[]
    for base,mx,ny in [(h,m,n+1),(v,m+1,n)]:
        for i in range(mx):
            for j in range(ny):
                scalar = mul(power(u1,i),power(u2,j))
                triples.append(tuple(mul(scalar,z) for z in base))
    return triples

def inv(a):
    assert a%p
    return pow(a,-1,p)
def pivots(rows):
    a=[row[:] for row in rows]
    used=[]
    idx=list(range(len(a)))
    det=1
    for col in range(len(a[0])):
        r=len(used)
        i=next((k for k in range(r,len(a)) if a[k][col]%p),None)
        if i is None:
            continue
        a[r],a[i]=a[i],a[r]
        idx[r],idx[i]=idx[i],idx[r]
        used.append((idx[r],col))
        det = det * a[r][col] % p
        scale=inv(a[r][col])
        for k in range(r+1,len(a)):
            t=a[k][col]*scale % p
            a[k]=[(x-t*y)%p for x,y in zip(a[k],a[r])]
    # Determinant in the selected pivot order of rows and columns.
    return used,det

def verify(m,n):
    triples=box(m,n)
    size=2*m*n+m+n
    assert len({a for a,b,j in triples})==size
    L=lcm(*(x.denominator for triple in triples for vector in triple for x in vector))
    def integer(vec):
        assert all((L*x).denominator==1 for x in vec)
        return tuple(int(L*x) for x in vec)
    edges=[]
    for a,b,j in triples:
        for x,y in ((a,b),(b,a)):
            edges.append(tuple(integer(z) for z in (x,add(x,j),y)))
    labels=sorted({x for edge in edges for x in edge[:2]})
    rank_M = (m+1)*(n+1)+size
    assert len(labels)==rank_M+m+n
    def monomial(e):
        return prod(pow(z,i,p) for z,i in zip((2,3,5,7),e))%p
    def frac(e):
        return monomial(e)*inv(1+monomial(e))%p
    def Y(e):
        return 11+labels.index(e)
    rows=[]
    for x,z,y in edges:
        A=1+monomial(x)
        B=monomial(y)*(1+monomial(z))
        r=B*inv(A+B)%p
        row=[0]*len(labels)
        row[labels.index(x)]=(1-r)%p
        row[labels.index(z)]=r
        # Derivatives in the four Euler directions X_i d/dX_i.
        w=r*(1-r)*(Y(z)-Y(x))
        row.extend(w*(y[k]+frac(z)*z[k]-frac(x)*x[k])%p for k in range(4))
        rows.append(row)
    print("rectangle",m,n,"temperatures",size,"L",L,"labels",len(labels))
    for title,mat,bound in (("M",[row[:-4] for row in rows],rank_M),
                            ("Jacobian",rows,min(2*size,rank_M+4))):
        loc,d=pivots(mat)
        print(title,"rank",len(loc),"minor",d,"entropy rank assuming S",size+len(loc))
        print("pivot rows",*[i for i,j in loc])
        print("pivot cols",*[j for i,j in loc])
        assert len(loc)==bound and d!=0

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for sides in ((1,1),(1,2),(1,3),(1,4),(1,5),(2,1),(3,1),(4,1),(5,1),(2,2),(2,3),(3,2)):
        verify(*sides)

"""Independent check of the reported minors, with no import from certify.py.

Rebuild each row from the four configurations and differentiate the quotient
of their weighted sums. Compute the selected determinant over the integers
by fraction-free elimination and reduce it at the very end.
"""
from pathlib import Path
from fractions import Fraction as F
from math import lcm, prod
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
p = 1000003
# Basis here is (1,A,B,AB), A=sqrt(10)/2, B=sqrt(15)/3.
one, A, B, AB = (
    (1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))
def times(x,y):
    z=[F(0)]*4
    for i in range(4):
        for j in range(4):
            t=x[i]*y[j]
            if (i & j) & 1:
                t*=F(5,2)
            if (i & j) & 2:
                t*=F(5,3)
            z[i^j]+=t
    return tuple(z)
def plus(*terms):
    return tuple(map(sum,zip(*terms)))
def base(x):
    a,b,c,d=x
    return (F(a),d*F(5,6),b*F(1,2),c*F(1,3))

def configurations(m,n):
    # Repeated multiplication in the A,B basis, without prime-radical lists.
    u,v=plus(one,A),plus(one,B)
    w=tuple(F(3,5)*c for c in AB)
    iw=tuple(F(2,5)*c for c in AB)
    assert times(w,iw)==one
    result=[]
    for count_i,count_j,y,J in ((m,n+1,w,A),(m+1,n,iw,B)):
        left=one
        for i in range(count_i):
            x=left
            for j in range(count_j):
                pair=tuple(map(base,(x,times(x,y),times(x,J))))
                if J==B:
                    pair=(pair[1],pair[0],pair[2])
                result.extend([pair,(pair[1],pair[0],pair[2])])
                x=times(x,v)
            left=times(left,u)
    return result

def determinant(mat):
    prev=sign=1
    for i in range(len(mat)-1):
        if not mat[i][i]:
            k=next(k for k in range(i+1,len(mat)) if mat[k][i])
            mat[i],mat[k]=mat[k],mat[i]
            sign=-sign
        pivot=mat[i][i]
        for j in range(i+1,len(mat)):
            for k in range(i+1,len(mat)):
                num=pivot*mat[j][k]-mat[j][i]*mat[i][k]
                assert num%prev==0
                mat[j][k]=num//prev
        prev=pivot
    return sign*mat[-1][-1]

def matrix(m,n,L):
    triples=configurations(m,n)
    assert lcm(*(c.denominator for triple in triples for t in triple for c in t))==L
    labels=sorted({g for x,y,z in triples for g in (x,plus(x,z))})
    rows=[]
    for x,y,z in triples:
        energies=[(0,0,0,0),x,y,plus(x,y,z)]
        columns=[labels.index(x)]*2+[labels.index(plus(x,z))]*2
        e=[[int(c*L) for c in row] for row in energies]
        raw=[prod(pow(q,c,p) for q,c in zip([2,3,5,7],row))%p for row in e]
        probs=[w*pow(sum(raw),-1,p)%p for w in raw]
        outputs=[11+j for j in columns]
        mean=sum(w*y for w,y in zip(probs,outputs))%p
        r=[0]*len(labels)
        for j,w in zip(columns,probs):
            r[j]=(r[j]+w)%p
        # Derivative of expectation = covariance with exponent coordinate.
        for ell in range(4):
            r.append(sum((outputs[k]-mean)*probs[k]*e[k][ell] for k in range(4))%p)
        rows.append(r)
    return rows

original=(root/"certificate.txt").read_text(encoding="ascii").splitlines()
repeated=subprocess.check_output([sys.executable,"-B",str(root/"certify.py")],text=True)
assert repeated.splitlines()==original
tex=(root/"gibbs_entropy.tex").read_text(encoding="utf-8")
expected=[(1,1),(1,2),(1,3),(1,4),(1,5),(2,1),(3,1),(4,1),(5,1),(2,2),(2,3),(3,2)]
assert len(original)==7*len(expected)
for j,(m,n) in enumerate(expected):
    block=original[7*j:7*j+7]
    dim=block[0].split()
    assert [m,n]==list(map(int,dim[1:3]))
    L=int(dim[6])
    N=2*m*n+m+n
    R=2*N-m*n+1
    mat=matrix(m,n,L)
    assert len(mat)==2*N
    for pos,bound in ((1,R),(4,min(R+4,2*N))):
        I,J=([int(i) for i in block[pos+k].split()[2:]] for k in (1,2))
        assert len(set(I))==len(I)==len(set(J))==len(J)==bound
        assert min(I)>=0 and min(J)>=0
        if pos==1:
            assert max(J)<len(mat[0])-4
        residue=determinant([[mat[i][q] for q in J] for i in I])%p
        assert residue!=0 and residue==int(block[pos].split()[4])
        if pos==4:
            assert f"({m},{n})$ & {L} & {residue}" in tex
    print(m,n,"verified minors of sizes",R,"and",bound,"Jacobian residue",residue)
print("All 24 determinants and all 12 tabulated residues verified.")

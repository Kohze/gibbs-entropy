"""Optional independent audit of the full compact range at unit multipliers.

Direct determinants, a second construction of the edge labels and Jacobian,
Gauss-Lobatto cosine sums, and independent root counting. python-flint 0.9.0.
The binary64 system math library makes no acceptance decisions.
"""
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
from flint import arb, arb_mat, ctx, fmpq
from cold import rectangle, ONE, W

VECTORS = {"A": [{0:-1,2:51},{2:56,6:1},{0:-500,2:25500,13:-1}], "B": [{7:1,12:-18,20:112},{7:40,11:1,12:-720,20:4480}]}


def direct_eval(family):
    # Coordinates are scaled by 12 in cold.py, including the column directions.
    lo,hi = ((2,2),(1,3)) if family=="A" else ((3,1),(2,2))
    E = list(rectangle(ONE,*lo))+list(rectangle(W,*hi))
    vertices = sorted({q for e in E for q in e[::2]})
    basis = [arb(d).sqrt()/12 for d in (1,6,10,15)]
    sizes = {a:sum(u*v for u,v in zip(a,basis)) for e in E for a in e}
    assert max(abs(c) for a in sizes for c in a) < 144
    assert len(vertices)==17 and all(q>0 for q in sizes.values())

    def calculate(t):
        values = {}
        for a,b in sizes.items():
            h = t*b
            x = (-h).exp()
            # Equivalent expression minimizes cross-dependence on the
            # primary implementation. High precision absorbs cancellation.
            entropy = (1+h.exp()).log()-h/(1+x)
            values[a] = (x,entropy)
        rows=[]
        for x,y,z in E:
            X,h = values[x]
            Y,_ = values[y]
            Z,H = values[z]
            p,q = 1+X,Y*(1+Z)
            den = p+q
            row = [arb(0)]*17
            row[vertices.index(x)]=p/den
            row[vertices.index(z)]=q/den
            factor = (H-h)/(den*den)
            for i in range(4):
                dp = X*x[i]
                dq = q*y[i]+Y*Z*z[i]
                row.append(factor*(p*dq-q*dp))
            rows.append(row)
        norm = (59*t).exp()
        det = [(-1)**i*norm*arb_mat(rows[:i]+rows[i+1:]).det() for i in range(22)]
        return det+[sum(det[i]*v for i,v in b.items()) for b in VECTORS[family]]
    return calculate


@lru_cache(maxsize=3)
def transform(n):
    cs = [arb.cos_pi_fmpq(fmpq(j,n)) for j in range(2*n)]
    # Lobatto nodes include both ends, with half weights at the ends in
    # both the row and column directions.
    m = arb_mat([[cs[(i*j)%(2*n)] for j in range(n+1)] for i in range(n+1)])
    return cs[:n+1],m


def poly(c,x):
    # Clenshaw evaluation.
    a,b = arb(0),arb(0)
    for j in range(len(c)-1,0,-1):
        a,b = c[j]+2*x*a-b,a
    return c[0]+x*a-b


def deriv(c):
    d = [arb(0)]*(len(c)+1)
    for j in range(len(c)-1,0,-1):
        d[j-1] = 2*j*c[j]+d[j+1]
    d[0] /= 2
    return d[:len(c)-1]


def roots(c,r,s):
    if abs(c[0])>sum(abs(a) for a in c[1:])+r:
        return 0
    # Discard high modes, charging the worst possible value and derivative
    # on the entire real interval. T_j' is bounded by j^2.
    for j in range(len(c)-1,47,-1):
        w = abs(c.pop())
        r += w
        s += w*j*j
    first = deriv(c)
    second = sum(abs(v) for v in deriv(first))

    def sg(x):
        z = poly(c,x)
        if z>r:
            return 1
        if z < -r:
            return -1
        raise ArithmeticError("Endpoint uncertainty")

    def isolate(a,b,sa,sb,level):
        if level>55:
            raise ArithmeticError("Inconclusive cell")
        x,h = (a+b)/2,(b-a)/2
        d = poly(first,x)
        if abs(d)>s+second*h:
            return int(sa!=sb)
        if sa==sb and abs(poly(c,x))>r+h*(abs(d)+s+second*h/2):
            return 0
        sx=sg(x)
        return isolate(a,x,sa,sx,level+1)+isolate(x,b,sx,sb,level+1)
    return isolate(arb(-1),arb(1),sg(arb(-1)),sg(arb(1)),0)


def verify_cell(a,b,n,calc):
    center = arb((a+b).numerator)/(2*(a+b).denominator)
    width = arb((b-a).numerator)/(2*(b-a).denominator)
    q = 2*width/center
    assert 0<q<1
    # On the same complex disk used in the paper the unscaled vertex
    # entries are <=8. Derivative entries, with the factor 12, are
    # <= 8^2 * 8 * (12*44) < 3*10^5. Include the mixture l1 norm.
    assert 51090942171709440000 * 8**17 * (3*10**5)**4 * 30000 < 10**62
    M = (89*center).exp()*arb(10)**62
    remainder = M*q**(n+1)/(1-q)
    err = (1+2*(n+1))*remainder
    err_der = (n+1+q/(1-q)+2*(n+1)**3)*remainder
    z,C = transform(n)
    rows = [calc(center+width*node) for node in z]
    for j in (0,n):
        rows[j] = [w/2 for w in rows[j]]
    D = C*arb_mat(rows)
    out = []
    for i in range(D.ncols()):
        coeff = [D[j,i]*(1 if j in (0,n) else 2)/n for j in range(n+1)]
        out.append(roots(coeff,err,err_der))
    return out


def plan():
    x = Fraction(1,10**7)
    while x<1:
        y = min(Fraction(3,2)*x, Fraction(1))
        for j in range(3):
            yield x+(y-x)*j/3,x+(y-x)*(j+1)/3,224
        x=y
    for j in range(5,50):
        yield Fraction(j,5),Fraction(j+1,5),448


def main():
    ctx.prec = 1152
    for name in "AB":
        assert all(sum(map(abs,v.values()))<=30000 for v in VECTORS[name])
        calc = direct_eval(name)
        d = [0]*(22+len(VECTORS[name]))
        e = d.copy()
        for row in Path(__file__).with_name("brackets.txt").read_text(encoding="ascii").splitlines():
            group,t,*indices = row.split()
            if group==name:
                for i in indices:
                    e[int(i)]+=1
        last=Fraction(1,10**7)
        for k,(a,b,n) in enumerate(plan(),1):
            assert last==a<b
            z = verify_cell(a,b,n,calc)
            assert len(z)==len(d)
            d = [x+y for x,y in zip(d,z)]
            last=b
        assert last==10 and d==e
        print(name,k,"cells, deleted rows then mixtures:", *d,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

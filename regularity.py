"""Compact-interval certificate for the 44 maximal Jacobian minors.

Requires python-flint 0.9.0. All acceptance tests use Arb ball enclosures.
The grid, degree, and precision are conveniences. Errors are bounded
independently on each cell by Cauchy's inequality.
"""
from functools import lru_cache
from fractions import Fraction
from flint import arb, arb_mat, ctx, fmpq
from pathlib import Path
from mixes import ALL as DIRECTIONS
from hot import ONE, W, RADICANDS, rectangle


def real(a):
    return arb(a.numerator)/int(a.denominator)


def evaluate_edges(family, normals=False, ratio=Fraction(1)):
    shapes = ((2, 2), (1, 3)) if family == "A" else ((3, 1), (2, 2))
    upper = tuple(ratio*a for a in W)
    edges = list(rectangle(ONE, *shapes[0])) + list(rectangle(upper, *shapes[1]))
    vertices = sorted({q for _, x, _, z, _ in edges for q in (x, z)})
    labels = vertices + sorted({y for _, _, y, _, _ in edges}-set(vertices))
    roots = [arb(d).sqrt() for d in RADICANDS]
    cols = [[real(a) for a in v] for v in labels]
    if not normals:
        assert ratio == 1 and all(abs(q) < 12 for v in cols for q in v)
    values = [sum(a*b for a, b in zip(v, roots)) for v in cols]
    assert len(edges) == 22 and len(vertices) == 17 and all(v > 0 for v in values)
    triples = [tuple(labels.index(q) for q in (x, y, z)) for _, x, y, z, _ in edges]

    def evaluate(t):
        s = [t*v for v in values]
        d = [(-e).exp() for e in s]
        q = [a/(1+a) for a in d]
        f = [d[i].log1p()+s[i]*q[i] for i in range(17)]
        rows = []
        for x, y, z in triples:
            weight = (1+d[x])*d[y]*(1+d[z])/(1+d[x]+d[y]*(1+d[z]))
            factor = weight*(f[z]-f[x])
            row = [0]*17
            row[x], row[z] = 1, d[y]
            row.extend(factor*(b + q[z]*c - q[x]*a)
                       for a, b, c in zip(cols[x], cols[y], cols[z]))
            rows.append(row)
        basis = arb_mat(rows[:21])
        det = basis.det()
        if not det.is_finite() or det.contains(0):
            raise ArithmeticError("Unresolved base determinant")
        sol = basis.transpose().solve(arb_mat([rows[-1]]).transpose())
        # Coefficients of the omitted row in the row basis
        # are signed ratios of deleted-row determinants.
        minors = [(-1)**i * det * sol[i, 0] for i in range(21)] + [det]
        # Cofactors of the original Jacobian require the row multipliers Z_i.
        def normal(i):
            x,y,z = triples[i]
            return (-1)**i * minors[i] * (1+d[x]+d[y]*(1+d[z]))
        if normals:
            return [normal(i) for i in range(22)]
        extra = [sum(a*normal(i) for i,a in v.items())
                 for v in DIRECTIONS[family]]
        return minors + extra

    return evaluate



@lru_cache(maxsize=6)
def transform(n):
    # First-kind Chebyshev nodes and the orthonormal discrete cosine transform.
    nodes = [arb.cos_pi_fmpq(fmpq(2*j+1, 2*n)) for j in range(n)]
    return nodes, arb_mat.dct(n)


def sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ArithmeticError("Unresolved endpoint sign")


def count(coeff, error, gradient_error):
    # Uniformly enclose the interpolant and derivative. Terms of order
    # j>30 may be absorbed into the residual using |T'_j| <= j^2.
    if abs(coeff[0]) > error + sum(abs(x) for x in coeff[1:]):
        return 0
    while len(coeff)>31:
        j = len(coeff)-1
        e = abs(coeff.pop())
        error += e
        gradient_error += j*j*e
    # Evaluate a short series on a subinterval by a Chebyshev recurrence
    # and enclose its derivative using T'_j = j U_{j-1}.
    def value(x):
        a,b = arb(1), x
        y = coeff[0]+coeff[1]*x
        for c in coeff[2:]:
            a,b = b,2*x*b-a
            y += c*b
        return y

    def endpoint(x):
        y = value(x)
        if not abs(y) > error:
            raise ArithmeticError("Unresolved endpoint")
        return sign(y)

    def visit(x, h, left, right, depth=0):
        if depth >= 48:
            raise ArithmeticError("Unresolved subdivision")
        # Range by an order-one Taylor enclosure with second derivative bound.
        a, b = arb(0), arb(1)
        slope = arb(0)
        for j,c in enumerate(coeff[1:], 1):
            slope += j*c*b
            a,b = b, 2*x*b-a
        if abs(slope) > gradient_error + h*s2:
            return int(left != right)
        if abs(value(x)) > error + h*(abs(slope)+gradient_error + h*s2):
            assert left == right
            return 0
        mid = endpoint(x)
        return (visit(x-h/2, h/2, left, mid, depth+1)
                + visit(x+h/2, h/2, mid, right, depth+1))

    s2 = sum(j**4*abs(c) for j,c in enumerate(coeff))
    return visit(arb(0), arb(1), endpoint(arb(-1)), endpoint(arb(1)))


def cell(calc, a, b, n):
    center, h = real((a+b)/2), real((b-a)/2)
    q = 2*h/center
    assert 0 < q < 1
    majorant = arb(10)**42*(90*center).exp()
    rem = majorant*(q**n)/(1-q)
    err = (1+2*n)*rem
    err1 = (n+q/(1-q)+2*n**3)*rem
    nodes,T = transform(n)
    rows = []
    for z in nodes:
        t = center+h*z
        norm = (60*t).exp()
        rows.append([norm*v for v in calc(t)])
    m = T * arb_mat(rows)
    scale = (arb(2)/n).sqrt()
    dc = arb(n).sqrt()
    result = []
    for j in range(m.ncols()):
        coeff = [m[0,j]/dc]+[m[i,j]*scale for i in range(1,n)]
        result.append(count(coeff,err,err1))
    return result


def cells():
    a = Fraction(1,10**7)
    while a < 1:
        b = min(a*2, Fraction(1))
        for i in range(4):
            yield a+(b-a)*i/4, a+(b-a)*(i+1)/4, 192
        a = b
    for i in range(4,40):
        yield Fraction(i,4),Fraction(i+1,4), 512


def main():
    ctx.prec = 640
    for family in "AB":
        assert all(sum(abs(a) for a in v.values()) <= 30000 for v in DIRECTIONS[family])
        calc = evaluate_edges(family)
        total = [0]*(22+len(DIRECTIONS[family]))
        expected = [0]*len(total)
        for line in Path(__file__).with_name('brackets.txt').read_text(encoding='ascii').splitlines():
            name,center,*indices = line.split()
            if name == family:
                for i in indices:
                    expected[int(i)] += 1
        prev = Fraction(1,10**7)
        for j,(a,b,n) in enumerate(cells()):
            assert a==prev < b
            try:
                ans = cell(calc,a,b,n)
            except Exception:
                print("Error", family,j,a,b,n,flush=True)
                raise
            total = [p+q for p,q in zip(total,ans)]
            prev = b
            assert len(ans) == len(expected)
        assert prev == 10
        print(family, "simple roots for each deletion:",*total[:22],flush=True)
        print(family, "roots for fixed mixtures:", *total[22:],flush=True)
        assert j+1 == 132 and total == expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

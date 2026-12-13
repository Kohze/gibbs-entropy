"""Certify all 44 maximal minors for r=1 and 0 < t <= 10^-7.

Use the positive row and column scalings of crossings.py. In each
rectangle replace its root vertex column by the alternating sum of
its vertex columns divided by t, then multiply the last four columns
by 16/t^2. These operations preserve all determinant signs.
"""
from crossings import Box, S, evaluate, interval
from mixes import ALL as DIRECTIONS
from hot import ONE, W, rectangle


def enclosure(edges):
    vertices = sorted({q for _, x, _, z, _ in edges for q in (x, z)})
    assert len(edges) == 22 and len(vertices) == 17 and S % 10**7 == 0
    t = Box(0, S // 10**7)
    one = interval(1)
    rows = []
    for root, x, y, z, sign in edges:
        X, Y, Z = map(evaluate, (x, y, z))
        p, q, r = t*X, t*Y, t*Z
        assert 0 < X.lo and X.hi < Z.lo and Y.lo > 0 and (q+r).hi < S
        row = [interval(0) for _ in vertices]
        row[vertices.index(x)] = one
        row[vertices.index(z)] = one-q  # exp(-ty) in [1-ty,1]
        # (1-exp(-ty))/t is the integral of exp(-ts) over 0 <= s <= y.
        row[vertices.index(root)] = sign*Y*(one-q/2)

        # (1+D_x) rho = ab/(a+b), a=1+D_x, b=D_y+D_{y+z}.
        # Both a,b lie between 2(1-t(y+z)) and 2.
        # The normalized entropy difference 8(f(tz)-f(tx))/(t^2(x^2-z^2))
        # averages sech^2(s/2) in [1-(tz)^2/4,1] with weight s on [tx,tz].
        factor = (X*X-Z*Z)*(one-(q+r))*(one-r*r/4)
        # In 2A_e the logistic factors satisfy 2/(1+exp(s)) in [1-s/2,1].
        row.extend(factor*(2*interval(b)+(one-r/2)*c-(one-p/2)*a)
                   for a, b, c in zip(x, y, z))
        rows.append(row)
    return rows


def inverse_guess(rows):
    """Unverified Gauss-Jordan estimate at the box midpoint, scaled by S."""
    n = len(rows)
    a = [[(b.lo+b.hi)//2 for b in row] + [S*int(i == j) for j in range(n)]
         for i, row in enumerate(rows)]
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(a[i][j]))
        a[j], a[k] = a[k], a[j]
        pivot = a[j][j]
        a[j] = [x*S//pivot for x in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                m = a[i][j]
                a[i] = [x-m*y//S for x, y in zip(a[i], a[j])]
    return [row[n:] for row in a]


def certify(rows):
    # For every enclosed matrix H, bound |H R - I| entrywise by E.
    # R is the candidate inverse. Only this residual check needs rigor.
    columns = list(zip(*inverse_guess(rows)))
    E = []
    for i, row in enumerate(rows):
        bounds = []
        for j, col in enumerate(columns):
            lo = hi = -S*S*int(i == j)
            for b, c in zip(row, col):
                if c >= 0:
                    lo += b.lo*c
                    hi += b.hi*c
                else:
                    lo += b.hi*c
                    hi += b.lo*c
            bounds.append(max(-lo, hi))
        E.append(bounds)  # scaled by S^2
    # ||(H R - I)^2||_infinity <= max(E E 1) < 4/5 rules out singular H.
    sums = list(map(sum, E))
    for row in E:
        assert 5*sum(a*b for a, b in zip(row, sums)) < 4*S**4


def main():
    for family, lower, upper in (("A", (2, 2), (1, 3)), ("B", (3, 1), (2, 2))):
        edges = list(rectangle(ONE, *lower)) + list(rectangle(W, *upper))
        rows = enclosure(edges)
        for i in range(22):
            certify(rows[:i]+rows[i+1:])
        for v in DIRECTIONS[family]:
            augmented = []
            for i,(_,x,y,z,_) in enumerate(edges):
                # 4 - t(x+2y+z) <= Z <= 4.
                w = interval(4)-Box(0, S//10**7)*(evaluate(x)+2*evaluate(y)+evaluate(z))
                augmented.append(rows[i]+[w*v.get(i,0)])
            certify(augmented)
        print(f"{family}: augmented matrices nonsingular")
        print(f"{family}: all 22 deleted-row determinants nonzero for 0 < t <= 10^-7")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

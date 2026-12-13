"""Certify fold nondegeneracy at every critical point in the brackets."""
from fractions import Fraction
from pathlib import Path
from flint import arb, arb_mat, ctx
from hot import ONE, W, RADICANDS, rectangle
from regularity import real


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def local_data(family,t):
    shapes = ((2, 2), (1, 3)) if family == "A" else ((3, 1), (2, 2))
    edges = list(rectangle(ONE, *shapes[0])) + list(rectangle(W, *shapes[1]))
    vs = sorted({q for _, x, _, z, _ in edges for q in (x, z)})
    roots = [arb(d).sqrt() for d in RADICANDS]
    cols = {a: [real(x) for x in a] for _,x,y,z,_ in edges for a in (x,y,z)}
    exps = {a: t*dot(row,roots) for a,row in cols.items()}
    d = {a:(-u).exp() for a,u in exps.items()}
    q = {a:v/(1+v) for a,v in d.items()}
    entropy = {a:d[a].log1p()+exps[a]*q[a] for a in vs}
    rows, data = [], []
    for _,x,y,z,_ in edges:
        p = d[y]*(1+d[z])/(1+d[x]+d[y]*(1+d[z]))
        g = p*(1-p)
        diff = entropy[z]-entropy[x]
        A = [b+c*q[z]-a*q[x] for a,b,c in zip(cols[x],cols[y],cols[z])]
        row = [arb(0)]*17
        i,j = vs.index(x),vs.index(z)
        row[i], row[j] = 1-p,p
        row.extend(g*diff*a for a in A)
        rows.append(row)
        data.append((i,j,x,z,p,g,diff,A))

    def hessian(v):
        b = v[17:]
        h = []
        for i,j,x,z,p,g,diff,A in data:
            u = dot(A,b)
            r = (q[z]*(1-q[z])*dot(cols[z],b)**2
                 - q[x]*(1-q[x])*dot(cols[x],b)**2)
            h.append(g*(diff*((1-2*p)*u**2+r)+2*u*(v[j]-v[i])))
        return h

    return rows,hessian


def certify(family,center,indices):
    t = real(Fraction(center))+arb(0,arb(1)/10**44)
    rows,hessian = local_data(family,t)
    for j in range(21,-1,-1):
        if j in indices:
            continue
        try:
            inverse = arb_mat(rows[:j]+rows[j+1:]).inv()
        except ZeroDivisionError:
            continue
        covector = (arb_mat([rows[j]])*inverse).entries()
        covector.insert(j,-arb(1))
        margins = []
        for i in indices:
            v = [inverse[k,i-int(i>j)] for k in range(21)]
            margins.append(dot(covector,hessian(v)))
        if all(x>0 or x<0 for x in margins):
            return j, margins
    raise ArithmeticError(f"Unresolved fold at {family} {center} for {indices}")


def main():
    ctx.prec = 512
    data = Path(__file__).with_name('brackets.txt').read_text(encoding="ascii")
    for group in "AB":
        count=total=0
        for line in data.splitlines():
            family,center,*indices = line.split()
            if family != group:
                continue
            j,margins = certify(family,center,list(map(int,indices)))
            count += 1
            total += len(margins)
        print(f"{group}: {total} folds verified in {count} brackets")


if __name__ == "__main__":
    main()

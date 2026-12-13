"""Finite certificate for simplex sample sizes in Section 8.

Bound the number of temperatures at each value of delta. This provides
an extra check of the first 31 simplex sizes, independent of the affine
potential argument. Write a for a layer size, p for the previous size,
d for the transition excess and q=a-d for the increase in delta.
The product inequality (*) implies (q-1)(p-d) >= a whenever d>0.
Hence p >= a-q+ceil(a/(q-1)) in that case, with 2 <= q < a.
Also a <= p+q, so every final size is bounded by the prefix budget.

The recurrence permits every possible sequence of layer sizes and may
also permit sequences whose excesses cannot be attained together.
"""
from math import comb


def table(budget):
    # U[k][h] bounds total mass at cost at most k, with last layer >= h.
    # A nonempty layer costs >= 1. Its size cannot exceed prefix cost.
    U = [[0]]
    for k in range(1, budget+1):
        row = [0]*(k+1)
        for a in range(1,k+1):
            # Zero excess costs a, regardless of preceding layer size.
            best = U[k-a][0]
            for q in range(2,a):
                need = a-q+(a+q-2)//(q-1)
                if need <= k-q:
                    best = max(best,U[k-q][need])
            row[a] = a+best
        for h in range(k-1,-1,-1):
            row[h] = max(row[h],row[h+1])
        U.append(row)
    return U


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    U = table(comb(33,2)-2)
    print("m N delta U(delta-1,0) U(delta,0) minimum_functional_rank")
    for m in range(31):
        n = comb(m+3,3)
        delta = comb(m+3,2)-2
        before,at = U[delta-1][0],U[delta][0]
        assert before < n == at, (m,n,before,at)
        print(m,n,delta,before,at,2*n+delta+min(4,n-delta))


if __name__=="__main__":
    main()

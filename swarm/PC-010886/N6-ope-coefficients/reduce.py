"""A more economical version of the triangular transform."""
from math import gcd

def inner_change(L,G,H,pairs):
    # Transform m>=n, m+n<=L. Only j<=n can contribute to this element.
    a=[gcd(*r) or 1 for r in G]
    reduced=[[(i,c//t) for i,c in enumerate(r) if c] for t,r in zip(a,G)]
    X={(m,j):sum(c*H[i,j] for i,c in row)
       for m,row in enumerate(reduced) for j in range(min(m,L-m)+1)}
    return [(a[m]*a[n])*sum(c*X[m,j] for j,c in reduced[n]) for m,n in pairs]

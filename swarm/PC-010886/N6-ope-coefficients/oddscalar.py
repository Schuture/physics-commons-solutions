"""Lower controls for the isolated sigma term using positivity of D, z, h.
This ignores any upper value in this term, which enters only t^2."""
from compact import down
from radial import require
from positive import UNIT
from paired import table
def lower_sigma(L,ko,od):
    # Jets already give ordinary and alternating sums in the table,
    # so contract with C' and F respectively.
    G=[]
    for a,b in zip(*od):
        row=[x+y for x,y in zip(a,b)]+[x-y for x,y in zip(a,b)]
        require(all(x%2==0 for x in row),'leg combinations')
        G.append([x//2 for x in row])
    fac,W=table(L,ko,0)
    # A single shifted leg matrix, with exact monomial coefficients.
    Y=down((G,[[0]*len(G[0])]),W)
    return fac,[[v//UNIT for v in row] for row in Y]

"""C5 sign certificate by exact tensor interpolation. No CAS or repair scripts."""
from fractions import Fraction as F
from math import factorial, comb
from sys import argv
import csv
assert __debug__

def site(b,y):
    # P=t exp(z/2), Q=t exp(-z/2). Differentiate before substitution.
    den=1+2*b+y
    P,Q=F(2*b+y,den), F(y,den)
    G=1/((1-P)*(1-Q))
    Z=G-4/(2-P-Q)+1
    i,j=(s*(G/(1-s)-4/(2-P-Q)**2)/Z for s in (P,Q))
    N,X=(i+j)/2,(i-j)/2
    D=(1+b)*(1+2*b)*((1+b)*(b+y)**2+(1+3*b+2*y)*b**2)
    T,V=N*D,X*D
    assert T.denominator==V.denominator==1
    T,V=int(T),int(V)
    # Verify the degree-six factorizations of T +/- V at these points.
    assert T+V==(1+2*b)*(2*b+y)*den*(2*b**3+b*b*y+5*b*b+2*b*y+2*b+y)
    assert T-V==y*den*(2*b**3+b*b*y+b*b+2*b*y+y)
    u=X/N; p=(N-1)/N; w=(N-1)*(N+2)/(N*(N+1))
    assert 0<p<w<1 and 0<u<1
    def side(sign):
        # Cleared exp(2 derivative) in normalized variables.
        result=(b+y+sign*b)**2*T**7*(T+D)*(1+sign*p*u)**2*(1-sign*u)*(1-sign*w*u)
        assert result.denominator==1 and result>0
        return int(result)
    return side(1),side(-1)

def interpolate(a):
    """Values at 1,...,d+1 to ascending power coefficients by Newton differences."""
    m=len(a)
    ans=[0]*m
    basis=[1]
    for i in range(m):
        coeff,r=divmod(a[0],factorial(i))
        assert r==0
        for k,h in enumerate(basis):
            ans[k]+=coeff*h
        a=[q-p for p,q in zip(a,a[1:])]
        basis=[p-(i+1)*q for p,q in zip([0]+basis,basis+[0])]
    return ans

def coeff(a):
    # Preserve row direction for B, columns for y.
    return list(zip(*(interpolate(c) for c in zip(*(interpolate(r) for r in a)))))

def run():
    # D deg <=5, T,V deg <=6 imply side deg <=2+24+6+18=50.
    nodes=range(1,52)
    pairs=[[site(b,y) for y in nodes] for b in nodes]
    plus=coeff([[p for p,q in row] for row in pairs])
    diff=coeff([[p-q for p,q in row] for row in pairs])
    assert all(plus[0][j]==2*comb(7,j-18)+comb(7,j-19) if j>=19
               else plus[0][j]==(2 if j==18 else 0) for j in range(51))
    def c4(j): return comb(4,j) if j>=0 else 0
    assert all(diff[3][j]==4*(c4(j-16)+4*c4(j-17)+2*c4(j-18)) for j in range(51))
    terms=[(i,j,v) for i,row in enumerate(diff) for j,v in enumerate(row) if v]
    assert min(i for i,j,v in terms)==3
    co=[v for i,j,v in terms]
    stats=len(terms), max(i+j for i,j,v in terms), min(co), max(co), sum(co)
    assert min(co)>0
    print("nonzero total_degree minimum maximum sum")
    print(*stats)
    print("B^0 of positive side, B^{0,1,2,3} of difference: exact pass")
    assert stats==(637,47,4,63180258621935104,2265159627984863232)
    if len(argv)>1:
        with open(argv[1],"w",newline="") as output:
            table=csv.writer(output,lineterminator="\n")
            table.writerow(["B_degree","y_degree","coefficient"])
            table.writerows(terms)
if __name__=="__main__":
    run()

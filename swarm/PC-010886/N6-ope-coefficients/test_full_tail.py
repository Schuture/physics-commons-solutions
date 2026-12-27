"""Small checks of the absolute tail estimate in FULL_TAIL.md."""
from full_tail import *
from test_blocks import evaluated
from math import sqrt,cos,sin,pi
from sample import block,dec
from decimal import Decimal as Decimal

def main():
    n=0
    for D,l,d in [(F(1),0,F(0)),(F(5,2),0,Y-X),(F(4),2,F(0)),
                  (F('.5001'),0,F('1.37')),(F(3),2,F(0))]:
        C=envelope(D,l,d)
        levels=evaluated(D,l,16,d,mixed=bool(d))
        for k in range(17):
            v=[(j,a) for (i,j),a in levels.items() if i==k]
            q=sum((b*b/(2*j+1) for j,b in v),F(0))
            l1=sum((abs(b) for j,b in v),F(0))
            require(q<=(C*2**k)**2 and l1**2<=(l+k+1)**2*q,'majorization')
            n+=1
    print('PASS angular L2 and l1 bounds through level 16,',n,'checks')
    # Numerical comparisons of Chebyshev multiplier norms and the rho disk.
    for i in range(1,201):
        z=pi*i/201
        a=complex(cos(2*z),sin(2*z))/10
        w=(1+a)/2
        rho=w/(1+(1-w)**.5)**2
        require(abs(rho)<.2,'rho')
        u,v=0.,1.
        for k in range(1,70):
            require(abs(sin(z)*v)<1.000000000001,'U')
            u,v=v,2*cos(z)*v-u
    print('PASS numerical Chebyshev and rho bound comparisons')
    rows=read('base_e.json')
    for mode,p in rows.items():
        L=p[4][0]
        scale=max(abs(x) for v in p[5] for x in v)
        cols=[[Decimal(x)/scale for x in v] for v in p[5]]
        for D,l,odd in [(F(1),0,False),(F(5,2),0,True),(F(4),2,False)]:
            i=3 if odd else 2
            val=block(L,cols,dec(X),dec(Y),D,l,50,odd)[i]
            a,b,e=value(p,D,l,odd,20)
            require(dec(a)<val<dec(b) and val<0,'longer numerical series')
    print('PASS six longer numerical sums in the absolute error enclosures')

if __name__=='__main__':main()

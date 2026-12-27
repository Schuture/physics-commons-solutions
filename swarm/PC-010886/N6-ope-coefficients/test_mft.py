"""Check the mixed spinning blocks on two distinct independent Gaussian fields.

See Karateev, Kravchuk and Simmons-Duffin, arXiv:1809.05111,
(2.18) and (3.119)-(3.122). This test is separate from the proof.
"""
from test_blocks import F, evaluated, rising, fact, project, two_point, require
import sys

def coefficient(a,b,m,j):
    """Includes 4**(2*m+j) from factoring out the leading power (4r)**(a+b).
    The angular normalization cancels 2**j and j! in (3.119).
    """
    h=F(3,2)
    s=a+b
    n=2*m+j
    return (4**n * rising(a-h+1,m)*rising(b-h+1,m)*rising(a,m+j)*rising(b,m+j)
            / (fact(m)*rising(h-1,j)*rising(j+h,m)*rising(s+m-2*h+1,m)
               *rising(s+2*m+j-1,j)*rising(s+m+j-h,m)))


def check(a,b,K):
    """ZZ and XX contractions in the order Z X X Z, then X Z X Z."""
    s=a+b
    d=a-b
    require(a>F(1,2) and b>F(1,2),'avoid shortening')
    g={}
    count=0
    for n in range(K+1):
        for j in range(n%2,n+1,2):
            v=coefficient(a,b,(n-j)//2,j)
            require(v>0,'negative product')
            data=evaluated(s+n,j,K-n,d,True)
            for (k,l),w in data.items():
                require(w>=0,'negative radial state')
                require((k+j-l)%2==0,'parity')
                g[n+k,l]=g.get((n+k,l),0)+v*w
                count+=1
    for n in range(K+1):
        term=two_point(s,n)
        for j in range(n+1):
            value=g.get((n,j),0)
            require(value==project(term,j),'reflected ordering')
            require((-1)**j*value==project([(-1)**k*w for k,w in enumerate(term)],j),
                    'alternating ordering')
    print('PASS unequal-field product',a,b,'through order',K,'families',len(g),
          'state coefficients',count,flush=True)


if __name__=='__main__':
    K=int(sys.argv[1]) if len(sys.argv)>1 else 20
    for a,b in [(F(7,5),F(9,10)),(F(51,100),F(13,10)),
                (F(518149,10**6),F(1412625,10**6)),(F(5,2),F(3,4))]:
        check(a,b,K)

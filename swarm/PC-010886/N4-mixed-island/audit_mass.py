"""Small checks on the compact interpolation and lower-eigenvalue test."""
from mass import denominators,compact,eigen_lower,decimal,Q,A,Mat,require
from audit_fourier import denominator
from flint import ctx
from fractions import Fraction

def test_secant():
    """Compact matrix with affine external parameters, including the origin."""
    from types import SimpleNamespace
    from audit_weights import extended
    from mass import interval_bound,P
    count=0
    X=P([0,1])
    den=denominators(2,1,True)
    require(den==X+5)
    # M = [[3+x+u/4,(1+v/3)/2],[(1+v/3)/2,2+x^2]]
    # where u,v are any points of [-1,1]^2. The two extra columns
    # encode v and u, respectively.
    def coeff(*cols):
        return Mat([[(g*den)[i] for g in cols] for i in range(5)])
    zero=P([0])
    H=[coeff(X+3,zero,P([Q(1,4)])),
       coeff(P([1]),P([Q(1,3)]),zero),
       coeff(2+X**2,zero,zero)]
    model=SimpleNamespace(K=5,L=3,scalar_shift=None,even={2:None})
    p=SimpleNamespace(box=SimpleNamespace(t=1),mod=model,even=lambda r:H)
    for lo,hi in [(Q(0),Q(1,100)),(Q(1,100),Q(1)),(Q(0),Q(2))]:
        iv=['even',2,str(3+lo),str(3+hi)]
        for parts in [1,4]:
            bound=interval_bound(p,iv,parts,physical=True)
            require(bound>0)
            for i in range(11):
                z=lo+(hi-lo)*i/10
                f=extended(3+z)
                for u in [-1,0,1]:
                    for v in [-1,0,1]:
                        a=(3+z+Q(u,4))*f.a-bound
                        b=(1+Q(v,3))*f.b
                        c=(2+z*z)*f.a-bound
                        require(a>0 and c>0 and 4*a*c>b*b)
                        count+=1
    H[2]=coeff(1-X,zero,zero)
    try:interval_bound(p,['even',2,'3','5'],2,physical=True)
    except ValueError:pass
    else:raise AssertionError('indefinite example')
    print('Secant passed',count,'rational interval checks and a required rejection')


def test_orthogonal():
    from types import SimpleNamespace
    from mass import orthogonal
    box=SimpleNamespace(sc=Q(13,25),sw=Q(1,50),ec=Q(7,5),ew=Q(1,10))
    count=0
    for a,b,c in [(1,0,1),(2,3,2),(7,-11,5),(5,-17,15),(4,1,1)]:
        q=orthogonal([A(a),A(b),A(c)],box)
        require(q>0)
        for i in range(-8,9):
            for j in range(-8,9):
                s=box.sc+box.sw*i/8
                e=box.ec+box.ew*j/8
                v=q/(s*s+e*e)
                x,y,z=a-v*e*e,b+2*v*e*s,c-v*s*s
                require(x>=0 and z>=0 and 4*x*z>=y*y)
                count+=1
    print('Directional test passed',count,'rational matrix checks')


def run():
    ctx.prec=160
    ctx.threads=1
    n=0
    for ell in [0,1,2,4,9]:
        u=ell+1 if ell else 3
        for N in [4,12]:
            for even in [False,True]:
                for x in [Q(1,10),Q(9,2),Q(1)]:
                    d=denominators(ell,N,even)
                    z=denominator(x+u,ell,N)
                    require(d(x)==z/(x if even and ell else 1))
                    n+=1
                if ell and even:require(d(Q(0))==denominator(Q(u),ell,N))
                if ell and not even:require(d(Q(0))==0)
    for m in [0,1,2,7,14,28]:
        for l,h in [(Q(0),Q(5,3)),(Q(1,9),Q(3,7)),(Q(4,5),Q(2))]:
            S=compact(m,l,h)
            for j in range(m+1):
                for a,b in [(0,1),(1,0),(1,2),(5,2),(17,3)]:
                    # Evaluate the homogeneous representation, both endpoints included.
                    z=((a*h+b*l)**j)*(a+b)**(m-j)
                    y=sum(a**i*b**(m-i)*S[i,j] for i in range(m+1))
                    require(abs(z-y.mid().fmpq())<=y.rad().fmpq())
                    n+=1
    for a in range(-5,6):
        for b in range(-5,6):
            for c in range(-4,5):
                h=eigen_lower([A(a),A(b),A(c)])
                require(a>=h and c>=h and 4*(a-h)*(c-h)>=b*b)
                n+=1
    for x in [Q(1,16),Q(23,10),Q(13,10**18)]:
        require(Fraction(decimal(x))<=Fraction(str(x))<=Fraction(decimal(x,upper=True)))
    test_secant()
    test_orthogonal()
    print('MASS TEST PASSED',n,'denominator, compact interval and eigenvalue checks')
if __name__=='__main__':run()

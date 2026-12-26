"""Direct and scalar checks of the dyadic Hölder split in XL."""
import numpy as np
from scipy.linalg import eigh,expm
from scipy.special import comb
from math import sin,cos,log,pi
from opposite_checks import h

def slabs(d):
    j=int(np.floor(np.log2(.125/d)))
    w=[(0,1,.5/d)]+[(2**i,2**i,(1+i)/(2**(i+1)*d)) for i in range(j)]
    assert 1/16-1.e-12<=2**j*d<=1/8+1.e-12
    assert all(1<=r and r*d<=1+1.e-14 for x,s,r in w)
    a=sum(1/r for x,s,r in w)
    assert a<=2*d*2**j+1.e-14 and a<=.25+1.e-14
    return j,w,1/(1-a)

def probe(n,b,k,d):
    z,H=h(b,n)
    e,V=eigh(H);E=e-e[0]
    H-=e[0]*np.eye(len(H))
    y=V[:,0]*np.sign(V[0,0])
    a=np.sqrt(np.prod(comb(b,z),axis=1));a/=a@y
    q=2*pi*k/n
    f=d*np.cos(q*np.arange(n))/(2*sin(q/2))
    Y=(b/2-z)@f
    J,w,s=slabs(d)
    u=2**J/b
    D=(V*np.exp(-E/b))@V.T
    lhs=log((a*y)@np.exp(Y))
    assert lhs>=(a*y)@(Y**2)/3-1.e-9
    avg=log(a@expm(-u*H+s*np.diag(Y))@y)/s
    assert avg<=s*n/(16*u*cos(q/2)**2)+1.e-9
    avg_disc=log(a@np.linalg.matrix_power(np.exp(s*Y/2**J)[:,None]*D,2**J)@y)/s
    total=0.;cost=0.
    for x,m,r in w:
        old=(V@(np.exp(-x/b*E)*(V.T@a)))
        norm=log(np.linalg.norm(old))
        cap=min(n*b*log(2)/2,1.5*n*b/x*(1+log(1+2*x))**2) if x else n*b*log(2)/2
        assert norm<=cap+1.e-9
        for j in range(x,x+m):
            tilt=r*(2**J-1-j)/2**J
            old=old@(D*np.exp(tilt*(Y[:,None]-Y[None,:])))
        t=log(old@y)/r
        p=(norm+.3*n*b/2*(b/2+1)*m/b*r*r*d*d)/r
        assert t<=p+1.e-9
        total+=t;cost+=p
    assert lhs<=avg_disc+total+1.e-9
    assert cost<=32*b*n*d*(1+J)**2
    print("n,b,k,d",n,b,k,d,"lhs, average, discrete average, jumps, bounds",lhs,avg,avg_disc,total,cost)

def margins():
    for d in np.r_[np.geomspace(1.e-16,.125,100),np.exp2(-np.arange(3,56))]:
        J,w,s=slabs(d)
        su=0.
        for a,m,r in w:
            if a:
                j=int(np.log2(a))
                p=1.5/a*(1+log(1+2*a))**2
                assert p<=14*(1+j)**2/a
                assert p/r+.225*m*r*d*d<=29*(1+j)*d
            else:
                p=log(2)/2
                assert p/r+.225*m*r*d*d<=d
            su+=p/r+.225*m*r*d*d
        field=s/(16*2**J*(1-d*d/4))
        assert field<=4*d
        assert su+field<=32*d*(1+J)**2
        assert 24*(su+field)<=1800*d*(1+abs(log(d)))**2
    print("scalar bounds passed")
if __name__=="__main__":
    margins()
    for n,b,k in [(4,1,1),(6,1,1),(6,1,2),(8,1,1),(8,1,3),(6,2,1),(4,3,1)]:
        for d in [.125,.046,.019,.004,.001]:
            probe(n,b,k,d)


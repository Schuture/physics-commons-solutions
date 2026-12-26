"""Two-circumference local regularizations used in I.6. Floating-point checks."""
import numpy as np
from math import pi
from spin import ground, reduce, randmat

def bump(x,r):
    return np.exp(1-1/np.maximum(1-(x/r)**2,1.e-15))

def pullback():
    print("d   scalar phase difference   Weyl parameter errors on the two rings")
    size=1<<15
    x=np.arange(size)/size-.5
    norm=bump(x,.15).mean()
    field=lambda u:bump(u,.15)/norm
    def coeff(f):
        return np.fft.rfft(f)/len(f)
    def data(a,d):
        s=1/(d*a)
        z=coeff(field(a*x))
        assert abs(z[0]/s-d)<1.e-10
        w=np.arange(1,len(z))*2*pi
        v=abs(z[1:])**2
        angle=-pi/s**2*(s*z[0].real**2+2*v@(np.sin(w*s)/w))
        # Errors in nonconstant position and momentum coefficients of (32).
        q=2*pi*(np.cos(w*s)-1)/s
        p=np.sinc(w*s/pi)-1
        err=np.sqrt(2*v@(q*q/(4*pi*w)+p*p*pi*w))
        return angle,err
    prev=np.full(2,np.inf)
    for d in [25,100,400,1600]:
        A,X=data(1,d)
        B,Y=data(2,d)
        print(d,"%.5e %.5e %.5e"%(abs(A-B),X,Y))
        assert abs(A-B)<1.e-8 and max(X/prev[0],Y/prev[1])<.45
        prev=np.array([X,Y])
    # Identical spatial rotations and cell-integral height coefficients.
    for n in [8,16,128]:
        a,b=field(np.arange(-n//2,n//2)/n),field(2*np.arange(-n,n)/(2*n))
        assert np.linalg.norm(a-b[n//2:3*n//2])<1.e-12
        y=(np.arange(-n//2,n//2)[:,None]+np.arange(100)/100)/n
        d=37
        c1=2*pi*d*field(y).mean(axis=1)/n
        c2=2*pi*(2*d)*field(2*(y/2)).mean(axis=1)/(2*n)
        assert np.linalg.norm(c1-c2)<1.e-12
    print("width  averaged mixed field vector norms, errors to point (single, double)")
    def mix(a,r):
        t=bump(x,.035/a)
        w=coeff(t/t.mean())
        p=np.arange(1,700)
        base=np.sqrt(.75*p[:,None]*p)*w[p[:,None]+p]
        g=bump(a*x,r)
        z=coeff(np.fft.ifftshift(g/g.mean()/a))[p]
        matrix=base*z[:,None]*z
        target=base/a**2
        assert np.linalg.norm(matrix)<=np.linalg.norm(target)*(1+1.e-11)
        return np.linalg.norm(matrix),np.linalg.norm(matrix-target)
    prev2=np.full(2,np.inf)
    for r in [.02,.01,.005,.0025,.00125]:
        A,X=mix(1,r)
        B,Y=mix(2,r)
        print("%.6f %.6g %.6g %.6g %.6g"%(r,A,B,X,Y))
        assert X<prev2[0] and Y<prev2[1]
        prev2=np.array([X,Y])

def transfer():
    print("smaller ring, largest ratio for expectation after projection")
    rng=np.random.default_rng(124835)
    for n in (4,6,8):
        m=n//2
        a,b=[reduce(ground(k)[1],k,range(m)) for k in (n,2*n)]
        ratios=[]
        for _ in range(20):
            X=randmat(rng,1<<m,1<<m)
            X+=X.conj().T.copy()
            X-=np.eye(len(a))*np.trace(a@X)
            e,V=np.linalg.eigh(X)
            for y in (.01,.5,2.,8.):
                sel=V[:,abs(e)>y]
                p,q=[np.trace(sel.conj().T@z@sel).real for z in (a,b)]
                aa,bb=[np.trace(z@X@X).real for z in (a,b)]
                assert p<=aa/y**2+1.e-10
                val=abs(np.trace(b@X))
                upper=y+np.sqrt(max(0.,q*bb))
                assert val<=upper+1.e-10
                ratios.append(val/upper)
        print(n,"%.6g"%max(ratios))

if __name__=='__main__':
    pullback()
    transfer()
    print("PASS")


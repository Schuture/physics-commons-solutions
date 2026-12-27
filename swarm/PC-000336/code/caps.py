"""Check a short vertical design by direct multiplication of physical 2x2 transfers.
The large constants are varied in the proof, not fixed by this numerical test."""
from math import pi,cos,sin,sqrt,log,ceil,atan2
from fractions import Fraction as Q
import numpy as np
from numpy.linalg import norm,matrix_power as power
step=1e-7
Ncoef=48
def layer(t,p,ell,c,noise=0.0):
    # c=0 (rotated gradient), 1 (gradient). Angle uses u,r before perturbation.
    a=t if c else 1.
    b=(p/t-1) if c else p-t
    u=a+noise*sin(t+p)
    r=b+noise*cos(t-p)
    k=sqrt(-u*r)
    v=u/k
    x=cos(k*ell)
    y=sin(k*ell)
    return np.array([[x,v*y],[-y/v,x]])
def form(t,q):
    return pi/(2*sqrt(t-q))
def normal(pair,qs,q0,count,ell,c,p,shift,grain=0.,noise=0.):
    x,y=pair
    def rounded(x):
        return grain*round(x/grain) if grain else x
    def one(a,b,e):
        return (layer(b,p,rounded(form(b,e)),c,noise)@
                layer(a,p,rounded(form(a,e)),c,noise))
    M=layer(x,p,rounded(ell),c,noise)@power(one(x,y,qs),count)
    G=power(one(x,q0,0.),shift)
    return G@M,M,G
def scale(p,x,c):
    z=(x if c else 1.)/sqrt(x-p)
    return np.array([[1,1/z],[z,1]])
def trial(d,q,c):
    x,g=2+d,2+d/2
    s=max(d,abs(q-1))
    A=x-q
    near=abs(q-1)<=.25
    def z(t):
        return (t if c else 1)/sqrt(t-q)
    la,y=max((abs(log(z(x)/z(t))),t) for t in [2+d/3,2+2*d/3])
    k=ceil(Ncoef/d)
    m=ceil((min(6.,100*s) if near else 6.)/la)
    V=scale(q,x,c)
    G=normal((x,y),q,g,m,0,c,q,k)[2]*V
    leaf=(layer(y,q,form(y,q),c)@layer(x,q,form(x,q),c))*V
    cand=[]
    for n in [m] if near else [m,2*m]:
        B=power(leaf,n)@G
        cand.append((norm(B,2),n,B))
    amp,n,B=max(cand,key=lambda v:v[0])
    assert amp>=(1+2*s if near else 19.95), (amp,d,q,c)
    phi=atan2(B[1,0]-B[0,1],B[0,0]+B[1,1])%pi
    lengths=[(phi+i*pi)/sqrt(A) for i in [1,2]] if near else (
            (phi+pi+np.linspace(-pi/4,pi/4,41))/sqrt(A))
    def strength(ell):
        a=normal((x,y),q,g,n,ell,0,0,0)[1] * scale(0,2,0)
        return abs(a[0,0])/norm(a[:,0])
    best,ell=max((strength(ell),ell) for ell in lengths)
    assert best>.12, (best,q,c)
    # Targeted oblique response over a neighborhood with phase perturbations and rounding.
    gap=[]
    corn=[]
    for e in [-1,0,1]:
        p=q+e*step*d*s*sqrt(A)
        noise=e*.01*d**4
        grain=2*pi*d**4/1024
        T=normal((x,y),q,g,n,ell,c,p,k,grain,noise)[0]
        gap.append((abs(np.trace(T))-2)/(s*s))
        for c2 in [0,1]:
            p=e*1e-6*d
            T=normal((x,y),q,g,n,ell,c2,p,k,grain,noise)[0]
            if c2:
                # Undo gradient ordering (x,y)=(v,-u)
                T=np.array([[T[1,1],-T[1,0]],[-T[0,1],T[0,0]]])
            T*=scale(0,2,0)
            # test at both extreme rays on the real cone
            for ray in [-.01,.01]:
                out=T@np.array([1.,ray])
                corn.append((abs(out[0]),abs(out[1]/out[0])))
    assert min(gap)>.5, (min(gap),q,c,d,amp)
    expansion,slopes=zip(*corn)
    return (la*A/(d*s),best,min(gap),min(expansion),max(slopes),n*d*s/A)
def identities():
    rng=np.random.default_rng(962)
    for _ in range(100):
        def sample():
            a=rng.standard_normal((2,2))
            a[0]*=np.sign(np.linalg.det(a))
            return a/sqrt(np.linalg.det(a))
        a,b=sample(),sample()
        assert max(norm(a@b,2),norm(a@a@b,2))>=sqrt(norm(a,2))-1e-9
        t=atan2(a[1,0]-a[0,1],a[0,0]+a[1,1])
        w=np.array([[cos(t),sin(t)],[-sin(t),cos(t)]])@a
        assert abs(w[1,0]-w[0,1])<1e-9
        assert abs(np.trace(w)-(norm(a,2)+1/norm(a,2)))<1e-9
        A,B,C,D=a.ravel()
        assert abs((A+D)**2-4-((A-D)**2+(B+C)**2-(B-C)**2))<1e-8
    for M in [1,2,7,100]:
        x=Q(1,32*M)
        L=Q(17,2)+7*x
        beta=20+32*x
        J=24/x
        assert 7<2*(4+3*x)+Q(1,2)<L<beta*Q(97,200)
        assert 3+2*L<20+16*x<20+18*x<beta<24
        assert 120<beta*Q(1201,200)
        assert 20*Q(1,6)>3
        c=1/(32*M*(20+16*x))
        assert c<=Q(1,656) and Q(103,200)+26*c<Q(56,100)
        assert J*x>beta
    print("rotation, determinant, norm alternative and design powers passed")
if __name__=='__main__':
    identities()
    for d in 2.**-np.arange(6,13,2):
        qq=np.unique(np.hstack([np.linspace(0.,2.,37),1+d*np.arange(-8,9),
                               d*np.arange(11),2-d*np.arange(13)]))
        out=np.array([trial(d,q,c) for q in qq for c in [0,1]])
        print("rho",d,"tests",len(out))
        print("minima log-gain coefficient, input cosine, scaled excess trace, expansion")
        print(out.min(axis=0)[:4])
        print("maxima cone slopes, scaled repetition count",out.max(axis=0)[4:])
        assert np.min(out[:,0])>1.e-4 and np.max(out[:,5])<5000
        assert np.min(out[:,3])>2 and np.max(out[:,4])<.01
    print("two-polarization supercell tests passed")

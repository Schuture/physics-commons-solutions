"""Small test for Section 4H. Physical dielectric with two dimers per variable.
Uses an auxiliary frequency circle and a finite numerical variant of the inverse
in check_control.py. No high-volume or rigorous infinite-volume inference here.
"""
import numpy as np
from scipy.optimize import brentq
from stealth import lattice,cutoff,cells,Bzero,moment,structure,monodromy
from check_control import inverse,norm,project
import math

n=12
m=768
H=200
s=.015
b=.01
lam=120.
g=b*lam/(1+2*b*lam)
mm=np.sqrt(1+2*b*lam)
t=np.fft.fftfreq(m)*2*np.pi
ch=cutoff(1.+2.*np.maximum(0.,np.abs(t)-1.16)/0.735)
# Smooth common factor and extension of an approximate control response.
# Easing uses the same bump primitive in the physical correction and the cutoff.
u=np.clip((abs(t)-1.9)/1.16,0.,1.)
hi=1.-cutoff(1.+2*u)
rho=(1-hi)*1j*g*g*(t/4)**3+hi*.05
rho2=abs(rho)**2
obase=-(1-4*s)*np.exp(.75j*(1-hi)*t)
D=np.exp(.5j*t)
ix=np.where((ch>0)&(t>0))[0]

def pair(x,p,shift=0.):
    return cells(x,shift,b,(p/mm)**2,-g*p**2,p)

def disp(z):
    return np.arccos(np.clip(pair(s,z).real[0,0],-1.,1.))*4

p=np.array([brentq(lambda z:disp(z)-q,1.e-4,.55) for q in t[ix]])[:,None]
pr=p.astype(np.longdouble)
W=-np.longdouble(g)*pr**2
# Form the conjugation including (2.5) on all positive physical frequencies at once.
r=np.exp(2j*p)
f=np.sinc(p*b/np.pi)
e=np.exp(-1j*p)
tt=2*np.pi*np.fft.fftfreq(2*n)[None,:]
rr=np.exp(1j*tt)
const=2*e*(f-np.sinc(p/np.pi))/(2j*p)*r/(1-r)
weights={}
for j in range(2,12):
    den=rr-r
    x=(2*p)**(j-1)-cutoff(tt)*tt**(j-1)
    z=x/np.where(abs(den)>1.e-10,den,1.)
    z=np.where(abs(den)>1.e-10,z,-(j-1)*(2*p)**(j-2)/(1j*r))
    weights[j]=-2*e*f*r*((-1j)**(j-1))*z/math.factorial(j)

def layer(z,h):
    a=np.sqrt(z)
    C=np.cos(a*h);S=np.sin(a*h)
    return np.stack([np.stack([C,pr*S/a],-1),np.stack([-a*S/pr,C],-1)],-2)

E=pr**2*(1-2*np.longdouble(g))
inc=layer(E-W/b,np.array(b,dtype=np.longdouble))
C=np.array([[1.,1.],[1j,-1j]],dtype=np.clongdouble)
Ci=C.conj().T/2
def eu(x):
    a=abs(x)
    b=x*np.sinh(a)/np.where(a==0,1.,a)
    c=np.cosh(a)
    return np.stack([np.stack([c,b],-1),np.stack([b.conj(),c],-1)],-2)

def initial(a,c):
    h=0.
    for j,d in weights.items():
        h += d*np.fft.fft(moment(c,a,j))
    z=W*(const+np.fft.ifft(h))
    r0=np.longdouble(.5)-np.longdouble(b)/2-a.astype(np.longdouble)
    A=layer(E,r0-c)@inc@layer(E,2*a.astype(np.longdouble)-b)@inc@layer(E,r0+c)
    return eu(-np.roll(z,-1,axis=1))@Ci@A@C@eu(z)
s0=np.full(2*n,s)
M0=initial(s0,np.zeros(2*n))[:,:1]
z=-M0[:,:,0,1]/(M0[:,:,0,0]-np.exp(-.25j*t[ix,None]))
def scale(x):
    return np.stack([np.stack([x*0+1,x],-1),np.stack([x.conj(),x*0+1],-1)],-2)/np.sqrt(1-abs(x)**2)[...,None,None]
S=scale(z)
Sinv=scale(-z)

def controls(B,A):
    a=s+np.stack([B,A],-1).ravel()
    c=lattice(a)
    M=initial(a,c)
    R=Sinv@M[:,1::2]@M[:,::2]@S
    f=R[...,0,1].T/rho[ix]
    d=R[...,0,0].T/D[ix]
    v=np.zeros((n,m),complex)
    h=np.zeros_like(v)
    # log of near-identity D^-1 M has imaginary diagonal i*h and normalized offdiagonal v
    y=d.real-1.
    fac=1.-y/3.+2.*y*y/15.
    h[:,ix]=d.imag*fac
    v[:,ix]=f/D[ix]*fac
    h[:,-ix]=-h[:,ix]
    v[:,-ix]=v[:,ix].conj()
    V=Bzero(a,c,b)
    v[:,0]=.5*(V[1::2]+V[::2]-2*Bzero(s,0.,b))
    h=ch*h
    v=ch*v+(1.-ch)*obase*B[:,None]/D**2
    arg=np.sqrt(rho2*abs(v)**2-h*h+0j)
    sc=np.sinc(1j*arg/np.pi)
    return np.stack([D*(np.cosh(arg)+1j*h*sc),D*v*sc])

def mul(X,Y):
    a,x=X
    d,y=Y
    return np.stack([a*d+rho2*x*y.conj(),a*y+x*d.conj()])
def inv(X):
    return np.stack([X[0].conj(),-X[1]])
def Vary(M,Q):
    return mul(inv(np.roll(Q,-1,axis=1)),mul(M,Q))

def correction(B,A,Q,H=H):
    T=Vary(controls(B,A),Q)
    a=T[0]/T[0].conj()
    f=T[1]/T[0].conj()
    h=3.e-5
    Hf=np.array([Vary((controls(B+h*x,A)-controls(B-h*x,A))/(2*h),Q)[1]/T[0].conj() for x in np.eye(n)])
    o,x=inverse(a,np.concatenate([f[None],Hf]),H)
    mat=o[1:].real.T
    db=np.linalg.solve(mat,-o[0].real)
    y=-x[0]-np.tensordot(db,x[1:],axes=1)
    err=norm(f+np.tensordot(db,Hf,axes=1)+a*y-np.roll(y,-1,axis=0))
    return db,y,norm(f),np.linalg.cond(mat),err

def trace(A,B,idx):
    a=s+np.stack([B,A],-1).ravel()
    c=lattice(a)
    p0=brentq(lambda u:disp(u)-2*np.pi*idx/n,1.e-5,.42)
    def val(p):
        z=monodromy(pair(a,p,c))
        return z.trace().real/2
    # Maximize absolute trace locally to include the shift of the center.
    from scipy.optimize import minimize_scalar
    pt=minimize_scalar(lambda p:-abs(val(p)),method='bounded',
            bounds=(p0-.01,p0+.01),options={'xatol':1.e-15}).x
    # Verify residual stop bands with high precision for the rounded geometry.
    import mpmath as mp
    mp.mp.dps=60
    bm=mp.mpf(b)
    m2=1+2*bm*lam
    y=[]
    for aa,cc in zip(a,c):
        ll=mp.mpf('.5')-mp.mpf(float(aa))-bm/2
        y.extend([(ll+float(cc),1),(bm,1+lam),(2*mp.mpf(float(aa))-bm,1),
                  (bm,1+lam),(ll-float(cc),1)])
    def tr(r):
        A=F=mp.mpf(1)
        B=C=mp.mpf(0)
        k=r/mp.sqrt(m2)
        for width,re in y:
            p=k*mp.sqrt(re)
            co=mp.cos(p*width)
            v=mp.sin(p*width)
            u=v/p
            v=-v*p
            A,B,C,F=co*A+u*C,co*B+u*F,v*A+co*C,v*B+co*F
        return (A+F)/2
    peak=mp.findroot(lambda r:mp.diff(tr,r), (pt-1.e-6,pt+1.e-6))
    dif=abs(tr(peak))-1
    return tuple(mp.nstr(num,14) for num in (peak,dif,mp.acosh(1+dif)/(2*n)))

def main():
    rng=np.random.default_rng(501)
    A=rng.uniform(-.0025,.0025,n)
    B=np.zeros_like(A)
    Q=np.zeros((2,n,m),complex)
    Q[0]=1.
    print('test n, t grid, b, lambda, g',n,m,b,lam,g)
    print('zero normalized derivative predicted',-1+4*s)
    h=1.e-4
    v=np.eye(n)[0]
    d=(controls(h*v,B)-controls(-h*v,B))[1]/(2*h*D.conj())
    print('active response at t=0 and nearest t',d[0,:2], 'other sites at t=0',norm(d[1:,0]))
    assert abs(d[0,0]+1-4*s)<1.e-9
    for j,L in enumerate([26,51,95,160,200]):
        db,y,r,cond,err=correction(B,A,Q)
        print('step, |r|, control condition, linear residual, smoothing tail',j,r,cond,err,norm(project(y,L)-y))
        assert cond<5 and err<2.e-5
        y=project(y,L)
        a=abs(rho*y)
        B+=db
        Q=mul(Q,np.stack([np.cosh(a),y*np.sinc(1j*a/np.pi)]))
    T=Vary(controls(B,A),Q)
    err=norm(T[1])
    print('final maximum normalized reflection, actual',err,norm(T[1]*rho))
    print('max |B|, |A|, |Q12|',norm(B),norm(A),norm(Q[1]*rho))
    print('free half-separation changes',A)
    print('solved half-separation changes',B)
    assert err<2.e-6 and norm(B)<.005
    a=s+np.stack([B,A],-1).ravel()
    print('max forbidden Fourier amplitude',norm(np.array(structure(a,lattice(a),[(i,) for i in range(1,1+int(2*n/(2*np.pi)))]))))
    for j in (1,2):
        print('resonance',j,'uncorrected peak p,|tr/2|-1,gamma',trace(A,np.zeros_like(B),j))
        print('resonance',j,'corrected peak p,|tr/2|-1,gamma',trace(A,B,j))
    print('Tiny residual gaps are expected for a truncated rule with numerical controls.')
if __name__=='__main__':main()

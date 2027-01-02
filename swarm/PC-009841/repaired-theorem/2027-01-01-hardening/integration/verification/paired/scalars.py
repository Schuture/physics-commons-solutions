"""Independent referee checks. No imports from the study.
Use exact rational interpolation for F1. The rest uses double precision.
"""
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.optimize import brentq
from scipy.special import xlogy
from scipy.stats import binom, hypergeom, nbinom

def coeff(vals):
    # Newton interpolation at consecutive nonnegative integers.
    ans = [F(0)] * len(vals)
    basis = [F(1)]
    while vals:
        for j,c in enumerate(basis):
            ans[j] += c*vals[0]
        n = len(basis)
        basis = [(a-(n-1)*b)/n for a,b in zip([0]+basis,basis+[0])]
        vals = [b-a for a,b in zip(vals, vals[1:])]
    return ans

def rectangle(X,Y):
    q = F(X,1+X)
    x = q+Y
    a,b = 1+x, 2+x-q
    lower = (1-2*q-x)/a**3 + q*q/a + (1-q)*(x+q)*(1/(a*b*b) + 4/b**4)
    return (1+X)**5*a**3*b**4*lower

def sign():
    # Degree <= 5 in X and <= 6 in Y after clearing denominators.
    mat = [coeff(list(row)) for row in zip(*[coeff([rectangle(x,y) for y in range(7)]) for x in range(6)])]
    assert all(c.denominator==1 for row in mat for c in row)
    neg = [(i,j,c) for i,row in enumerate(mat) for j,c in enumerate(row) if c<0]
    assert neg==[(5,1,-1)] and 4*mat[4][0]*mat[6][2]>1 and mat[0][0]>0
    print('F1 exact table by interpolation')
    for row in mat:
        print(' '.join(map(str,row)))

def point(alpha,nu,f=1.,g=0.):
    rho=alpha*nu
    d=1/(1+rho)
    p=1-d
    lam=np.sqrt(nu/(1+nu))
    frac=np.array([alpha/2,alpha/2,1-alpha])
    C=d/(1-np.array([lam,-lam,0]))
    def E(fun):
        return quad(lambda s: np.exp(-s)*fun(s),0,90,epsabs=3e-14,epsrel=3e-14)[0]
    # Find the nontrivial zero of the input trace using the integral for z.
    def calc(q):
        T=q/(1-q)
        z=g+f*E(lambda s: s*T/((1-q)*np.exp(T*s)/d-1))
        L=(C-1+q)/(z*C+(1-z)*(1-q))
        return z,L
    q=brentq(lambda q: frac@calc(q)[1],p*1e-5,p*(1-1e-5),xtol=1e-15)
    z,L=calc(q)
    ga=1-q
    t=d/ga
    a=1-t
    x=(1-z)*a/t
    def ent(b,x):
        return (b+x)*np.log(b+x)-xlogy(b,b)-xlogy(x,x)
    def bit(s):
        R=t*np.exp(-s*q/ga)
        return xlogy(R,R/d)+xlogy(1-R,(1-R)/p)
    K=-z*np.log(d)-alpha*np.log1p(nu)/2+ent(alpha,x)/2+x*np.log(lam)+ent(1-z,x)-ent(1,x)
    info=K+(z-g)*np.log(ga)+f*E(bit)
    print('alpha nu f g   q z F',alpha,nu,f,g,*('%.12g'%b for b in (q,z,info)))
    if f!=1: return
    # Numerical integrals of the site laws themselves. e1 and e2 are unit
    # radial coordinates in the limiting empirical inner product.
    def site(s):
        T=s*q/ga
        R=t*np.exp(-T)
        h=R/(1-R)
        A=np.sqrt(T/t)
        e1=A*np.sqrt(d/q)
        e2=A*np.sqrt(t/z)
        # dark and click, integrated separately with fixed central probabilities
        wt=np.array([R,1-R])
        B=np.array([[e1,-e2],[e1,e2*h]])
        def evaluate(v,Y):
            r=(1-v)*np.exp(-(1-v)*Y**2)
            M=Y/(1-r)
            n=v/(1-v)*(1-(1-v)*Y**2*r/(1-r))/(1-r)
            return np.array([M,n])
        eps=1e-20
        M,n=evaluate(a,A)
        Mr,nr=evaluate(a,A+1j*eps).imag/eps
        Ms,ns=evaluate(a*np.exp(1j*eps),A).imag/eps
        Mt=1/(1-R)
        D=np.array([-(1-z),Mr-(1-z)])
        Dt=np.array([-(1-z),Mt-(1-z)])
        rmat=B.T@np.diag(wt*D)@B
        tmat=B.T@np.diag(wt*Dt)@B
        si=-a*A**2*R/(1-R)**2
        return np.exp(-s)*np.r_[rmat.ravel(),tmat.ravel(),wt@(D*D+Dt*Dt)/2,
            wt@(D+Dt)/2,(1-R)*Ms*B[1],(1-R)*nr*B[1],(1-R)*ns,
            (1-R)*(n+n*n+si*si),T*T*h,T*T*h*h,(1-R)*n]
    y,err=quad_vec(site,0,90,epsabs=2.e-12,epsrel=2.e-13)
    Dr,Dt=y[:4].reshape(2,2),y[4:8].reshape(2,2)
    d2,meanD=y[8:10]
    Ms,nr=y[10:12],y[12:14]
    ns,Cplus,K1,K2,xx=y[14:]
    assert abs(x-xx)<1e-11 and abs(meanD)<1e-11
    # Construct the 3d input representation directly from sector lengths.
    h=np.sqrt(frac*z*(z*C+(1-z)*ga)/d)
    A=L*h
    N=h-z*A
    b1,b2=A/np.linalg.norm(A),N/np.linalg.norm(N)
    B=np.column_stack([b1,b2,np.cross(b1,b2)])
    assert np.max(abs(B.T@B-np.eye(3)))<1e-11
    det=[]
    for filter_,D in ((L,Dr),(L[[1,0,2]],Dt)):
        H=B.T@np.diag(filter_)@B
        det.append(np.linalg.det(np.eye(2)-H[:2,:2]@D))
    # Differentiate the *uncentered* three-dimensional equation
    # (K-vI)M(v,A)=(1-v)A. The independent third mode has mean slope 1-z.
    K=B.T@np.diag([lam,-lam,0])@B
    op=K-a*np.eye(3)
    Mprime=(1-z)*np.eye(3)
    Mprime[:2,:2]+=Dr
    Adot=np.linalg.solve(t*np.eye(3)-op@Mprime,op@np.r_[Ms,0]-a*B.T@N)
    xp=ns+nr@Adot[:2]
    l2=frac@(L*L)
    G=1/l2-d2
    r0=(K1+K2)*K2/K1
    claimed=Cplus+(a/t)**2*r0*G/(G+2*r0)
    D0=1/(x*(1+x))-alpha/(2*x*(alpha+x))
    assert G>0 and min(det)>0 and 1-D0*xp>0
    assert abs(1/D0-Cplus-(a/t)**2*G)<1e-11 and abs(xp-claimed)<1e-11
    edge_x=brentq(lambda y: 1/(alpha+y)+2/(p+y)-1/y-2/(1+y),1e-10,rho)
    b=lambda y: (alpha+y)*(p+y)**2/(y*(1+y)**2)
    assert x<edge_x<rho
    print('  chi det_r det_t xprime slope b* b+ |dx| quad_err',*('%.12g'%b0 for b0 in
          (l2*d2,*det,xp,1-D0*xp,b(edge_x),b(rho),abs(xp-claimed),err)))
    return q,z,a,L

def cap():
    # C1 and direct upper tail for the number of clicks.
    N=np.arange(1,121)
    k=8
    tail=nbinom.pmf(N,k/2,1/1.8)@hypergeom.sf(18,399+2*N,400,2*N)
    print('m=400 P(h>18) through n=240, omitted mass, expected hits, P(>=35)',
          tail,nbinom.sf(N[-1],k/2,1/1.8),1200*tail,binom.sf(34,1200,tail))

if __name__=='__main__':
    sign()
    point(.1,1,.2,.3)
    for spec in [(.1,1),(.2,2),(.5,1),(.1,4),(.02,.8)]:
        point(*spec)
    cap()

"""Independent tests for the localized count comparison in proof/implant.md."""
import sympy as sp
import numpy as np
import scipy.linalg as la
from math import pi,log2
rng=np.random.default_rng(271726)
x,y,z=sp.symbols('x y z')
v=[(y-x)**-3,(z-y)**-3,(z-x)**-3]
col=[]
for i in range(3):
    w=v[i]*v[(i+1)%3]
    col.append(sp.diff(w,x,y,y,z).subs({x:0,y:1,z:2}))
assert 4*sum(col)==-414
print('scalar derivative contributions before normalization',col)
print('normalized kernel derivative',-414/(4*pi)**2)
assert 9*4*2**(-128)*120*2**20*128**5<1.
# Directional fourth difference over truncated spheres near unit spacing.
def K(x):
    r=la.norm(x)
    return (np.eye(3)-3*np.outer(x,x)/r**2)/(4*pi*r**3)
def T(a,b,c):
    v=[K(b-a),K(c-a),K(c-b)]
    return 2/3*sum(np.trace(v[i]@v[(i+1)%3]) for i in range(3))
e=np.array([1.,0,0])
def diff(a,b,c,h):
    return sum(i*k*g*T(a+i*h*e,b+j*h*e,c+k*h*e)
            for i in (-1,1) for j,g in [(-1,1),(0,-2),(1,1)] for k in (-1,1))/(4*h**4)
for S in (128,512,2048):
    y=[]
    for j in range(60):
        arr=[i*e+rng.uniform(-2,2,3)/S for i in range(3)]
        y.append(diff(*arr,.003))
    print('S, range of normalized centered derivative',S,min(y),max(y))
    assert max(y)<-1.
alpha=2**(-16)/200
s=2**128
b=2**(-48)/(20*(12*s)**3)*(4*pi*(1/20)**3/3)**3*(4*pi*(1/32)**3/3)**3
# S^10 exceeds double range. Work in logs.
print('log2 lower scalar difference coefficient',log2(b)+1+4*log2(alpha/4)-10*128)
# Frequency-dependent local Schur comparison using real symmetric matrices
# coupled to different exteriors by a weak link. No claim of localization.
def n(A):
    return sum(la.eigvalsh(A)<0)
def test(n0,n1):
    H=la.qr(rng.normal(size=(n0,n0)))[0]
    z=np.linspace(-1.,1.,n0);z[0]=.00001
    A=np.eye(n0)+(H*z)@H.T
    B=la.block_diag(A,2*np.eye(n1))
    b=rng.normal(size=(n0,n1))*1.e-6
    B[:n0,n0:]=b;B[n0:,:n0]=b.T
    C=H[:,:2]
    d=C@np.diag([.001,-.002])@C.T
    X=np.eye(n0)
    V=np.r_[X,np.zeros((n1,n0))]
    def G(A,C,f=1):
        return C.T@la.solve(A-f*np.eye(len(A)),C)
    ga=G(A,X)
    gb=G(B,V)
    assert la.norm(ga-gb,2)*la.norm(d,2)*la.norm(la.inv(X-ga@d),2)<.1
    out=[]
    for Q,Z in ((A,X),(B,V)):
        t0=n(Q-np.eye(len(Q)))
        t1=n(Q-np.eye(len(Q))-Z@d@Z.T)
        assert t1>t0
        out.append(int(t1-t0))
    def H(G,t):
        return np.block([[-G,X],[X,-t*d]])
    for q in np.linspace(0.,1.,11):
        g=q*ga+(1-q)*gb
        assert n(H(g,1))-n(H(g,0))==out[0]==out[1]
    t=.01
    phi=C[:,0]
    a=(t*d@phi)
    v=np.r_[a,phi]
    assert la.norm(H(ga,t)@v)<1.e-9
    # Evaluate the normalized derivative in f at frequency 1.
    assert abs(-(la.norm(ga@a)**2+t*phi@d@phi)+1+t*.001)<1.e-8
    print('local and extended count shifts, compression difference',out,la.norm(ga-gb,2))
for n0,n1 in ((6,10),(32,20),(50,70)): test(n0,n1)
# Small finite analogue of energy tests against transverse projection
n=84
P=la.qr(rng.normal(size=(n,n)))[0]
e=1.+.2*rng.random(n)
grad=P[:,:21]
curl=P[:,21:52]
p=P[:,52:]@rng.normal(size=n-52)
v=p+curl@rng.normal(size=31)
def minimum(p,e,L):
    T=L.T*e
    return p-L@la.solve(T@L,T@p)
g=minimum(p,e,grad)
s=minimum(p,1./e,curl)
assert abs(v@g-p@p)<1.e-10 and (p@p)**2<=(v/e@v)*(g*e@g)
assert s/e@s<=p/e@p and abs(g@s-p@p)<1.e-10
print('dual test ratio',(p@p)**2/((v/e@v)*(g*e@g)))
for n in [10000,20000,2000000]: # log2 scale
    assert 100 +3*.125*n+.25*n-2*n<-.125*n
    assert 9+3*(.485+3)*n<13*n
    assert 3*(3+331)*n+100<1004*n
    assert .485*n-26-45>log2(10**9*n)
    assert (1/32-3/200)*n>50
    assert .475*n-60>log2(1.e9*n)
print('PASS')

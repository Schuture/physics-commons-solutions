"""Small-case stress tests for the Fourier power and gap count supplement.
The analytic proof makes no use of floating point assertions.
"""
import numpy as np
from numpy.linalg import norm, eigh, solve
rng = np.random.default_rng(192807)
print('Power and number of gaps')
eta = .001
theta = .5-eta
alpha = eta/4
lam = alpha/10
thetac = theta+lam
assert lam < alpha*(.5-2*eta)
assert (1-lam/10)*thetac > theta
# Costs of the terms that are absorbed by high energy tests.
for H in 2.**np.arange(0,91,5):
    for R in H*2.**np.arange(0,91,5):
        W = H**alpha
        assert (H/R)**thetac*R**lam/W**(.5-2*eta) <= 1.00001*(H/R)**theta*H**(lam-alpha*(.5-2*eta))
        assert W**2*R**(thetac-1) <= 1.00001*R**(-.49)
        for J,L in [(H,R),(R,H),(H,1.),(1.,1.)]:
            T=max(J,L)
            for P in [1.,R,T**(2/3),4*H]:
                assert (J*L)**eta*min(P**(-.25), (P/T)**.5)<=1.00001*P**(-.1)*T**(-.08)
print('high test and antipodal powers pass')
for sig in 2.**(-np.arange(5,23)):
    s=sig**2
    U=1/sig
    for k in [1.,1.73,2.]:
        h=k*sig
        delta=h**1.5
        r=sig**.75
        assert np.sqrt(U)*(s+delta)/r <= 4*sig**.25
        assert sig*delta/s <=3*np.sqrt(sig)
        assert s**(-3)/U*sig*s*delta**2/sig <=8.0001
        for J,L in [(1.,1.),(1.,U),(U,U)]:
            for d in [sig,.21,1.8]:
                assert s**(-3)*(J*L)**(-2*theta)*d*d*s*s*J*L*delta**2/(d*d) <=8.0001*sig**(1-4*eta)
        for P in [1.,4.,8.]:
            for M in [40.,1e3,1e6]:
                t=1/(M*s)
                phase=delta/s*np.sqrt((t/sig+sig*t*t+(P*sig)**2*sig*t**3)*sig*P*delta**2)
                assert phase <=8.0001*np.sqrt((2+P**2)*P/M)
                assert (t*sig**2*P)**2*sig*s*delta**2/s**3 <=8.0001*(P/M)**2
print('normalized commutator powers pass')
for N in [137,439,925]:
    sig=2*np.pi/N
    p=np.exp(1j*sig*np.arange(N))
    worst=near=0
    for d in [.1,.251,.5,.87,1.3,1.8,1.99,2.03]:
        for phi in [.1,.58,2.09]:
            q=d*np.exp(1j*phi)
            r=sig**.75
            count=np.count_nonzero(abs(abs(p+q)-1)<2*r)
            near=max(near,count/(1+np.sqrt(r/.1)/sig))
            u,v=np.where(abs(p[:,None]-p[None,:]-q)<8*sig)
            r0=abs(p[u]-p[v])
            z=abs(p[u]+p[v])
            keep=(z>.4)&(r0>20*sig)
            assert (abs((p[u[keep]]*np.conj(p[v[keep]])).imag) >= .2*r0[keep]-1e-12).all()
            worst=max(worst,d*keep.sum())
    assert worst<10000 and near<50
    print('angular multiplicities, scaled',N,'%.4f %.4f'%(worst,near))
# Varying direction e by a bin, k by a full octave
for k in [1.,1.41,2.]:
    for h in [.01,.004,.002]:
        sig=h/k
        for P in [1.,2.,4.]:
            m=np.exp(1j*.7*P*sig)
            l=-np.exp(-1j*P*sig)
            e=(m-l)/abs(m-l)*np.exp(1j*.6*h)
            shift=2*np.real((m-l)*np.conj(e))
            assert abs(4-shift) <= 8*P**2*h*h
            # check exact sign and dilation of the projection
            for B in [0,h**1.5,-h**1.5]:
                for q in [k*(m-l),k*(m-l)+.01*e]:
                    freq=2*np.real(q*np.conj(e))+2*k*B
                    assert abs(freq/k-2*np.real(q/k*np.conj(e))-2*B)<2e-14
                    if abs(freq/k-shift)<50*sig**2:
                        assert abs(freq-4*k)<(50+16*P**2)*h*h
print('projection center, scaling and bin error pass')
# A one-dimensional compression of the transport in each angular bin
for h in [.017,.01]:
    C=2.
    delta=h**1.5
    p=np.arange(1.87,4.13,h*.75)
    d=np.diag(2*p)
    B=np.diag(.25*delta*np.ones(len(p)-1),1)
    B+=B.T.copy()
    B+=np.eye(len(p))*.33*delta
    ks=p[30:37]/(2-.33*delta)
    eye=np.eye(len(p))
    projections=[]
    for k in ks:
        eig,U=eigh(d+2*k*B-4*k*eye)
        X=U[:,abs(eig)<C*h*h]
        P=X@X.T
        assert norm(P[abs(p-2*k)>5*delta,:],2)<=(C*h*h+2*k*norm(B,2))/(10*delta)+1e-11
        for j,Q in projections:
            assert norm(P@Q,2)<=(2*C*h*h/abs(k-j)+2*norm(B,2))/4+1e-11
        projections.append((k,P))
    cross=max(norm(P@Q,2) for k,P in projections for j,Q in projections if k>j)
    tot=sum(P for k,P in projections)
    assert cross>0 and norm(tot,2)>.99
    assert norm(tot,2)<=1+(len(ks)-1)*cross+1e-11
    print('overlap and Gram norm h=%.3f'%(h,), '%.8f %.8f'%(cross,norm(tot,2)))
# The shifted fiber identity in a small Hermitian matrix
n=81
p=np.column_stack((np.linspace(-1.2,1.2,n),rng.normal(size=n)*.08))
R=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
V=(R+R.conj().T)*.001
H=V+np.diag((p*p).sum(axis=1)-1)
s=.012
u,U=eigh(H)
v=U[:,np.argmin(abs(u))]
a=(u[np.argmin(abs(u))]+.0001)/s
n0=np.array([np.sign(p[np.argmax(abs(v)),0]),0.])
q=-a*s*n0/2
r=.22
b=np.maximum(0,1-norm(p-n0,axis=1)**2/r**2)
bv=b*v
D=2*p@q+q@q
w=s*solve(H+np.diag(D),bv)
terms=[b*(H@v-a*s*v),V@bv-b*(V@v),(a*s+D)*bv]
rhs=sum(np.vdot(w,t) for t in terms)
assert abs(rhs-s*norm(bv)**2)<1e-13
assert norm(terms[2])<=(abs(a)*s*r+q@q)*norm(bv)
assert norm(bv)>.1
print('shift identity error %.3g, localized norm %.6f'%(abs(rhs-s*norm(bv)**2),norm(bv)))
# Sample direction localization and packing in disjoint intervals
m=32
points=np.exp(2j*np.pi*np.arange(m)/m)
for p0 in np.linspace(.99,1.01,7):
    f=abs(points[:,None]-p0*np.exp(2j*np.pi*np.arange(200)/200))
    b=np.minimum(1,np.maximum(0,2-f/.12))
    assert np.all((b*b).sum(axis=0)>=1)
for h in [.02,.01,.004]:
    c=.03
    width=c*h*h
    kj=np.sqrt((1+width/2)/(1-width/2))**np.arange(130)
    assert np.all(np.diff(kj)>=width/4)
    mass=rng.random(200)**2
    assert np.sqrt(h)*np.sqrt(mass).sum()<=np.sqrt(h*200*mass.sum())
print('localization, spacing, Cauchy-Schwarz pass')
# Variable angular resolution and the local trace step
for gam in [1/3,.49,.49799]:
    xi=(1+2*gam)/2
    xip=(1+xi)/2
    assert min(1-4*eta-2*gam,.5-gam,xi-2*gam,xip-xi,1-xip)>0
    for sig in 2.**(-np.arange(5,32)):
        a=sig**xi
        r=sig**xip
        L=sig**(-gam)
        assert a*L**2<=sig**(xi-2*gam)*1.00001
        assert sig/r<=1.00001*sig**(1-xip)
        assert np.sqrt(r/a)<=1.00001*sig**((xip-xi)/2)
        assert sig**(1-4*eta)*L**2<1
print('variable resolution exponents pass')
for N in (100,322):
    # disjoint angular pieces and the count after shrinking each piece
    m=8*N
    beta=2*np.pi/N
    mask=rng.random(N)<.6
    x=np.arange(m)
    keep=mask[x//8] & (x%8>=2) & (x%8<=5)
    assert keep.sum()==4*mask.sum()
    # convolution kernel moment by Fourier Cauchy-Schwarz
    A=rng.normal(size=(N,N))
    Z=np.arange(-N//2,N//2)
    r=np.hypot(Z[:,None],Z[None,:])
    for L in (2,7,31):
        val=(r*abs(A)).sum()
        bound=10*(L**2*norm(A)+norm(r**3*A)/L)
        assert val<bound
    z=rng.random((m,4))
    z=z/np.maximum(norm(z,axis=1)[:,None],1)
    B=z[keep]
    tr=(B*B).sum()
    tr2=norm(B@B.T,'fro')**2
    # eigenvalue counting for a sample compression
    e=np.linalg.eigvalsh(B.T@B)
    e/=max(e)
    t=.5*(e@e)/e.sum()
    assert (e>=t).sum()>=.5*(e@e)
    assert abs((e@e)-tr2/norm(B,2)**4)<1e-10
    # local mass partition with normalized eigenvalues in [0,1]
    masses=rng.uniform(0,1,size=N)
    kappa2=masses.mean()/2
    assert (masses>=kappa2).sum()>=masses.sum()/2
    print('angular partition and trace check',N,keep.sum(),int((e>=t).sum()))

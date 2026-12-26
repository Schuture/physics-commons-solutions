"""Independent finite chiral CAR probes and the gauge loss estimate."""
from spin import *
from itertools import combinations
from scipy.special import xlogy

def binary(c):
    w=np.linalg.eigvalsh(c)
    assert w.min()>-1.e-9 and w.max()<1+1.e-9
    w=np.clip(w,0.,1.)
    return -(xlogy(w,w)+xlogy(1-w,1-w)).sum()

def cov(left,right,m):
    # Normalized box basis for two intervals on the line (Cayley chart).
    p,q=[np.linspace(a,b,m+1) for a,b in (left,right)]
    a=np.r_[p[:-1],q[:-1]]
    b=np.r_[p[1:],q[1:]]
    def prim(u):
        return xlogy(u,np.abs(u))-u
    z=(prim(b[:,None]-a)-prim(a[:,None]-a)-prim(b[:,None]-b)+prim(a[:,None]-b))
    return .5*np.eye(2*m)+.5j/np.pi*z/np.sqrt((b-a)[:,None]*(b-a))

def exact(a,b,c,d):
    return np.log((c-a)*(d-b)/((c-b)*(d-a)))/6

def twirl(c,m):
    # Number-conserving determinant blocks. Use small, well-conditioned examples.
    n=2*m
    I=np.eye(n)
    R=c@np.linalg.inv(I-c)
    d=np.linalg.det(I-c)
    p=0; s=0; st=0
    for count in range(n+1):
        inds=np.array(list(combinations(range(n),count)),dtype=int).reshape(-1,count) if count else np.zeros((1,0),int)
        x=np.linalg.det(R[inds[:,None,:,None],inds[None,:,None,:]])*d
        p+=np.trace(x).real
        s+=ent(x)
        labels=(inds<m).sum(axis=1)
        st+=ent(x*(labels[:,None]==labels))
    assert abs(p-1)<2e-10 and abs(s-binary(c))<1e-8
    return st-s

print('gap   probe dimension/side   finite I   continuum I   dephasing loss   ensemble bound')
for gap in (1, .2, .04):
    a,b,c,d=0,1,1+gap,2+gap
    e=exact(a,b,c,d)
    # Circle coordinates theta/(2pi)=atan(x)/pi after a rotation.
    span=np.arctan(b)/np.pi
    width=(np.arctan(c)-np.arctan(b))/(2*np.pi)
    k=np.arange(1,100001)
    f=(span+width)*np.sinc((span+width)*k)*np.sinc(width*k)
    variance=k@(f*f)
    prev=-1
    for m in (1,2,4,8,16,32,64,128,256):
        cm=cov((a,b),(c,d),m)
        i=binary(cm[:m,:m])+binary(cm[m:,m:])-binary(cm)
        assert prev-1e-11 <= i <= e+1e-10
        prev=i
        if m<=4:
            loss=twirl(cm,m)
            z=np.arange(m+1)*2*np.pi/(m+1)
            gram=np.exp(-.5*variance*(z[:,None]-z)**2)/(m+1)
            bound=ent(gram)
            assert -1e-9<=loss<=min(bound,i)+1e-9
            print(f'{gap:4.2f}   {m:4}   {i:.9f}  {e:.9f}    {loss:.9f}    {bound:.9f}')
        elif m in (32,256):
            print(f'{gap:4.2f}   {m:4}   {i:.9f}  {e:.9f}')
print('cross-ratios on the circle, equal gaps r, I of length n, r/n=1/k')
for k in [2,8,64,512,4096]:
    n=.125
    r=n/k
    info=np.log(np.sin(np.pi*(n+r))/np.sin(np.pi*r))*2/3
    assert abs(info-2/3*np.log(k))<1
    print(f'{k:4}   {info:.8f}    {info-2/3*np.log(k):+.8f}')
# Choi normalization used in both directions.
rng=np.random.default_rng(784)
for d,l in ((2,4),(4,3)):
    for eps in (.01,.0001):
        C=randmat(rng,d*l,d*l)
        X=C.conj().T@C+eps*np.eye(d*l)
        Y=X.reshape(d,l,d,l).trace(axis1=0,axis2=2)
        a,v=np.linalg.eigh(Y)
        z=np.kron(np.eye(d),(v*(a**(-.5)))@v.conj().T)
        Z=z@X@z.conj().T
        assert np.linalg.eigvalsh(Z).min()>-1e-12
        assert opnorm(Z.reshape(d,l,d,l).trace(axis1=0,axis2=2)-np.eye(l))<1e-12
print('PASS')

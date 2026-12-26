"""Shell moment, removal by rank, and moving-cut spectral averages in small pencils."""
import os
for item in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[item]='1'
import numpy as np
from scipy.linalg import norm
rng=np.random.default_rng(236870661)
def h2(A):return np.sum(np.abs(A)**2)
def star(A):return A.swapaxes(-1,-2).conj()
def herm(n):
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    A+=star(A)
    np.fill_diagonal(A,0)
    return A/norm(A,2)
def samples(k=10):
    # Coherent tests with velocities close to 2. Use generalized roots,
    # so a narrow subinterval sees the correct number of crossings.
    n=11
    R=.3
    v=rng.uniform(1.1,2.9,n)
    d=.05
    A=herm(n)
    diagonal=rng.uniform(-.45,.45,n)
    x=np.linspace(-R,R,20000,endpoint=False)+R/20000
    u=2*R/(2**k)
    H=np.eye(n)*(diagonal+x[:,None]*v)[:,None,:]-d*A
    ls,U=np.linalg.eigh(H)
    P=(U*(abs(ls[:,None,:])<=u))@star(U)
    mean=P.sum(axis=0)*(2*R/len(x))
    C=herm(n)
    masks=[]
    roots=v**-.5
    def nu(E):return np.linalg.eigvalsh((np.diag(E-diagonal)+d*A)*roots[:,None]*roots[None,:])
    actual=np.trace(mean).real
    theory=np.sum(np.clip(nu(u),-R,R)-np.clip(nu(-u),-R,R))
    print('grid k',k,'S2 ratio',round(norm(mean,2)/(2*u),5),'trace / exact generalized crossings',round(actual/theory,6))
    assert norm(mean,2)<2.15*u and abs(actual-theory)<.03*theory
    for i in range(8):
        # Any one interval per column, including very short & degenerate ones.
        l0=-(diagonal/(v+0.1*rng.normal(size=n)))
        r0=l0+10**rng.uniform(-4,-.2,size=n)
        if i==0:l0,r0=np.full(n,-R),np.full(n,R)
        if i==1:l0,r0=np.full(n,-R),l0
        masks.append(((x[:,None]>=l0)&(x[:,None]<=r0)))
    maxratio=0
    for mask in masks:
        PM=P*mask[:,None,:]*mask[:,:,None]
        lhs=star(C)@C
        pm=PM.sum(axis=0)*(2*R/len(x))
        ratio=norm(pm,2)/(2*u)
        maxratio=max(maxratio,ratio)
        assert np.trace(lhs@pm).real<2*u*h2(C)*(k+3)**2
        assert norm(pm,2)<2*u*(k+3)**2
    print('    moving interval restricted operator / (2u)',round(maxratio,6),'bound', (k+3)**2)
def partition(f,f0,d,u):
    # A fixed high annulus convention and true moving low annuli.
    scale=u
    root=f0
    while scale<256*d:scale*=2
    sign=np.where(f>=0,1.,-1.)
    L=np.zeros(len(f))
    for i in range(len(f)):
        value=abs(root[i]) if abs(root[i])>scale else abs(f[i])
        L[i]=u
        while L[i]<value:L[i]*=2
        if abs(root[i])<=scale and L[i]>scale:L[i]=scale
        if abs(f[i])>u:
            assert abs(f[i])>=.49*L[i] and abs(f[i])<1.1*L[i]
    return [(l,np.where((sign==e)&(L==l))[0],e) for l in np.unique(L) for e in (1,-1)]
def trial(n,d,u,B):
    maxima=np.zeros(5)
    cnt=bad_tot=0
    for step in range(300):
        T=herm(n)*rng.uniform(.4,1.)
        f0=10**rng.uniform(np.log10(u)-1,0,n)*rng.choice([-1,1],n)
        v=rng.uniform(1.6,2.3,n)
        f=f0+v*rng.uniform(-d,d)
        # To simulate two or more nearly resonant modes, also centre on a random root.
        R=v**-.5
        if step%2==0:
            roots=-np.linalg.eigvalsh((np.diag(f0)-d*T)*R[:,None]*R[None,:])
            f=f0+v*roots[np.argmin(abs(roots))]
            if np.max(abs(f-f0))>25*d:continue
        H=np.diag(f)-d*T
        ev,U=np.linalg.eigh(H)
        P=U[:,abs(ev)<=u]
        m=P.shape[1]
        if not m:continue
        cnt+=m
        terms=[t for t in partition(f,f0,d,u) if len(t[1])]
        Q=star(P)@(abs(f)[:,None]*P)
        actual=Q.trace().real
        debt=max(0.,actual-2*u*m)
        # A cross term grouped by the larger radius.
        direct=total=cost=0.
        for a,(L,i,si) in enumerate(terms):
            direct+=L*h2(P[i])
            for b,(J,j,sj) in enumerate(terms):
                if b>a:continue
                M=T[np.ix_(i,j)]
                c=P[i].conj().T@M@P[j]
                total+=d*(si+sj if a!=b else si)*np.trace(c).real
                cost+=(d*d/L)*h2(M@P[j])
        exact=np.trace(star(P)@(np.sign(f)[:,None]*(H@P))).real+total
        assert abs(actual-exact)<1.e-13
        assert direct<=3*(actual+u*m)
        assert debt<=100*len(terms)*cost+1.e-16
        val,C=np.linalg.eigh(Q)
        good=P@C[:,val<=B*u]
        bad=sum(val>B*u)
        bad_tot+=bad
        assert bad<=actual/(B*u)+1.e-10
        g=0.
        for L,i,_ in terms:
            if good.shape[1]:
                g=max(g,(L/(B*u))*norm(good[i],2)**2)
        assert g<=3.
        # The bad space may be removed after diagonalisation of any small layer
        # by cutting at the origin-side projection in that space.
        M=herm(n)
        right=star(good)@M@good
        er=h2(right)
        mon=0.
        for L,i,_ in terms:
            for J,j,_ in terms:
                if L>J:
                    mon+=h2(M[np.ix_(i,j)]@good[j])*min(1.,3*B*u/L)
                else:
                    mon+=h2(star(good[i])@M[np.ix_(i,j)])*min(1.,3*B*u/J)
        assert er<=(len(terms)**2)*mon+1.e-16
        maxima=np.maximum(maxima,[debt/(1.e-100+len(terms)*cost),abs(actual-exact),bad*B*u/actual,g,er/(len(terms)**2*mon+1.e-100)])
    print('n',n,'delta',d,'u',u,'B',B,'low',cnt,'bad',bad_tot)
    print('    max debt, identity error, rank, good tail, HS ratios',np.array2string(maxima,precision=6))
if __name__=='__main__':
    samples(7);samples(11)
    for d in [.015,.00015]:
        trial(15,d,d/6.,2);trial(15,d,d/50.,12)
    print('PASS')

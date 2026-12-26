"""Small CAR and localization tests for L2-L4. Numerical only."""
from math import pi,exp,sqrt
import numpy as np
from scipy import sparse as sp
from scipy.special import erfc
from graph import close
rng=np.random.default_rng(301261226)

def fermions(l,nholes):
    # cyclic spatial momentum and two spin species
    dim=2**(2*l)
    I=sp.eye(dim,format="csr")
    Z=sp.csr_matrix((dim,dim))
    def op(k):
        j=np.arange(dim)
        low=j%(1<<k)
        mask=(j>>k)%2==1
        sign=np.array([1-2*(int(x).bit_count()%2) for x in low])
        return sp.csr_matrix((sign[mask],(j[mask]-(1<<k),j[mask])),shape=I.shape)
    a=[op(i) for i in range(2*l)]
    holes=set(range(nholes))
    inp=lambda i:i%l in holes
    step=lambda p,q:p//l*l+(p%l+q)%l
    exc=[m.T if inp(i) else m for i,m in enumerate(a)]
    def v(t):
        return 1/(1.36-.62*np.cos(2*pi*t/l))
    idx=list(range(2*l))
    N=sum([x.T@x for x in a],Z)
    n0=2*len(holes)
    occ=sum((1<<p) for p in idx if inp(p))
    ne=[x.T@x for x in exc]
    M=N-n0*I
    A=[];R=[];Moves=[];Normal=[]
    def eq(X,Y,tol=1e-12):
        D=X-Y
        if D.nnz:assert max(abs(D.data))<=tol
    for i in idx:
        for j in idx:
            eq(a[i].T@a[j]+a[j]@a[i].T,I if i==j else Z)
            eq(a[i]@a[j]+a[j]@a[i],Z)
    for q in range(l):
        P=lambda p:step(p,q)
        ident=sum([a[P(i)].T@a[i] for i in idx],Z)
        R.append(ident)
        A.append(sum([exc[i]@exc[P(i)] for i in idx if inp(i) and not inp(P(i))],Z))
        mov=sum([exc[P(i)].T@exc[i] for i in idx if not inp(i) and not inp(P(i))],Z)
        mov-=sum([exc[i].T@exc[P(i)] for i in idx if inp(i) and inp(P(i))],Z)
        Moves.append(mov)
        norm=mov.T@mov
        for i in idx:
            j=step(i,-q if inp(i) else q)
            if inp(i)==inp(j):norm-=ne[i]
        Normal.append(norm)
    eq(Moves[0],M)
    for q in range(l):
        eq(R[q],(n0 if q==0 else 0)*I+A[q].T+A[-q]+Moves[q])
        eq(Moves[-q]@A[q].T,A[q].T@Moves[-q])
        eq(A[q]@A[q].T-A[q].T@A[q],
           sum([I-ne[i]-ne[step(i,q)] for i in idx if inp(i) and not inp(step(i,q))],Z))
    W=sum([v(q)*(R[q].T@R[q]-N)/(2*l) for q in range(l)],Z)
    Ec=W[occ,occ]
    fock=sum([(1 if inp(p) else -1)*sum(v(p-i) for i in holes)/l*ne[p] for p in idx],Z)
    Q=sum([v(q)/l*(A[q].T@A[q]+A[q].T@Moves[-q]+Moves[-q].T@A[q]+
             .5*(A[q].T@A[-q].T+A[-q]@A[q]+Normal[q])) for q in range(l)],Z)
    eq(W-Ec*I-v(0)*n0/l*M-fock,Q)
    # Regression test for a false choice of sign on the shift
    mix=sum([v(q)/l*A[q].T@(Moves[q]-Moves[-q]) for q in range(l)],Z)
    bad=mix+mix.T
    assert bad.nnz and max(abs(bad.data))>1.e-4
    print("wrong transfer sign, worst residual",max(abs(bad.data)))
    # independent coordinate-space check of the signed normal charge interaction
    phi=np.exp(2j*pi*np.arange(l)[:,None]*np.arange(l)[None,:]/l)/np.sqrt(l)
    def field(x,spin,sign):
        return sum([phi[x if sign==1 else -x,i%l]*exc[i] for i in idx
                   if i//l==spin and inp(i)==(sign==-1)],Z)
    wf=np.fft.ifft(v(np.arange(l))).real
    assert min(wf)>0
    state=rng.normal(size=dim)+1j*rng.normal(size=dim)
    state/=np.linalg.norm(state)
    val=0.
    for i in range(l):
        for j in range(l):
            for s,r in [(1,1),(-1,-1),(1,-1),(-1,1)]:
                for t in (0,1):
                    for u in (0,1):
                        vec=field(i,t,s)@(field(j,u,r)@state)
                        val+=s*r*wf[(i-j)%l]*np.vdot(vec,vec)
    expected=sum([v(q)/l*np.vdot(state,Normal[q]@state) for q in range(l)])
    close(val,expected)
    print("Cyclic CAR, both spins, dimensions, sea energy, normal expectation",l,dim,Ec,expected.real)

def ims():
    # Piecewise transition across two adjacent windows; verify square and gradient.
    for D,w in [(20,1.),(8.,2.),(10000.,20.)]:
        x=rng.uniform(-2*D,2*D,500)
        waves=np.exp(1j*2*pi*rng.uniform(-3,3)*x)
        grad=rng.normal(size=len(x))+1j*rng.normal(size=len(x))
        coeffs=[];der=[]
        for j in range(-3,4):
            y=x-j*D
            d=(abs(y)-(D-w)/2)/w
            t=np.clip(d,0.,1.)*pi/2
            coeffs.append(np.cos(t))
            der.append(-pi/(2*w)*np.sign(y)*np.sin(t)*((d>0)&(d<1)))
        c=np.array(coeffs)
        dc=np.array(der)
        close(np.sum(c*c,0),1.)
        close(np.sum(dc*c,0),0)
        fee=np.sum(abs(c*grad+dc*waves)**2,0)-abs(grad)**2
        assert max(fee)<3/w**2 and min(fee)>-1.e-11
        close(np.sum(dc**2,0),fee)
    # heat-kernel envelope in three dimensions; periodization preserves it
    for B in (.3,1.,2.,30.):
        for h in np.geomspace(B,100*B,10):
            r=np.geomspace(.001,12.,120)/h
            gaussian=(2*h*h/pi)**1.5*np.exp(-2*(h*r)**2)
            assert np.all(gaussian<10*h*h*erfc(B*r)/r)
    print("IMS kinetic fee, square partition and position Gaussian envelope passed")
if __name__=="__main__":
    fermions(3,1)
    fermions(4,2)
    fermions(5,3)
    ims()


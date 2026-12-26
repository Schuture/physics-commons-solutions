"""Numerical tests of cylinder mixing, heat estimates and thermal double commutators."""
import numpy as np
from spin import T,F,bits,H,marshall,opnorm,randmat
from math import pi

def connectivity(N,h):
    # FK on cylinder of h+1 layers. Integrate over all edge choices.
    k=N//2
    edges=[]
    for j in range(h):
        for i in range(N):
            def index(r): return r*k+(i-(r+i)%2)%N//2
            edges.append((index(j),index(j+1)))
    V=(h+1)*k
    low=set(range(k))
    high=set(range(V-k,V))
    assert len(edges)==h*N
    p=np.zeros(h+1)
    span=np.zeros(h+1)
    # conditional comparison with the fresh exploration is also
    # valid when using just the lowest layer of the first cluster
    # as the starting layer in the full graph.
    tot=0.
    for a in range(1<<len(edges)):
        v=list(range(V))
        n=V
        for l,(b,c) in enumerate(edges):
            if a&(1<<l):
                x,y=v[b],v[c]
                if x!=y:
                    v=[x if i==y else i for i in v]
                    n-=1
        wt=2**(2*n+a.bit_count()-V)
        tot+=wt
        b0=set(v[i] for i in low)
        b1=set(v[i] for i in high)
        z=min(i//k for i,c in enumerate(v) if c in b1)
        p[z]+=wt
        y=max(i//k for i,c in enumerate(v) if c in b0)
        span[:y+1]+=wt
    p/=tot; span/=tot
    assert abs(p[0]-span[-1])<1.e-12
    p0=np.prod(bits(N).reshape(-1,k,2).sum(-1)==1,axis=-1)
    A=2**N*T(N)
    z01=p0[:,None]*np.linalg.matrix_power(A,h)*p0[None,:]
    assert abs(z01.sum()/tot-1)<1.e-10
    z01/=tot
    z=z01.sum(0)
    tv=.5*np.sum(abs(z01-np.outer(z,z)))
    assert tv<=p@span+1.e-11
    print("N=%d h=%d   row joint/product TV=%.8f   second exploration bound %.8f"%(N,h,tv,p@span))

def moment(N):
    row=T(N)
    hx=H(N).toarray()*np.outer(marshall(N),marshall(N))
    _,u=np.linalg.eigh(hx+.112*row)
    E=(u.T@hx@u).diagonal()
    w=(u.T@row@u).diagonal()
    rho=w**N/np.sum(w**N)
    eps=E-E.min()
    assert opnorm(u.T@row@u-np.diag(w))<1.e-9
    lam=w.max()
    w=w/lam
    assert np.allclose(eps.min(),0)
    M=bits(N)-.5
    e=E@rho/N
    totinc=mass=aperr=correction=0.
    for l in range(N):
        p=l*2*pi/N
        Z=M@np.exp(1j*p*np.arange(N))/np.sqrt(N)
        A=abs(u.T@(Z[:,None]*u))**2
        mu=A*rho[None,:]/N
        b=4*np.sin(p/2)**2
        de=eps[:,None]-eps[None,:]
        assert abs((mu*de).sum()*N+e*b/3)<1.e-11
        totinc+=(mu*eps).sum()
        mass+=mu.sum()
        for t in range(1,3):
            c=(w**t@(A@(w**(N-t))))/(w**N).sum()/N
            q=(mu*(np.sign(w)[None,:]*w[:,None])**t).sum()
            aperr+=abs(c-q)
            correction+=((abs(w)**(N-t)-abs(w)**N)*A).sum()/(w**N).sum()/N
    assert abs(totinc-eps@rho/4)<1.e-10 and abs(mass-.25)<1.e-10
    assert aperr<=correction+1.e-10
    # Two-step diagonal trace recurrence
    h=-np.log(max(abs(w[abs(w-1)>1.e-8])))
    b0=.7
    q=np.log(lam)+N*(np.log(2)-F)
    assert q<b0/N<h
    for k in (N-2,N,N+2):
        B=(w**k).sum()*np.exp(k*q)
        C=(w**(k+2)).sum()*np.exp((k+2)*q)
        assert C<=np.exp(2*(q-b0/N))*B+(1-np.exp(-2*b0/N))*np.exp((k+2)*q)+1.e-9
    print("N=%d   incoming energy/4 %.6g   two-time error %.6g <= %.6g   N*pressure %.6g"%(N,totinc,aperr,correction,N*q))

def rp(N,m):
    rng=np.random.default_rng(967)
    def row(n):
        a=T(n)
        eig,u=np.linalg.eigh(a)
        g=np.log(eig[-1])
        return g,a/np.exp(g),u[:,-1],np.log(eig[-1]/max(abs(eig[:-1])))
    g,U,w,d=row(N)
    f,A,v,gap=row(m)
    delta=f+row(2*N-m)[0]-2*g
    assert 0<=delta<gap
    vals=[]
    for p in range(1,4):
        for _ in range(8):
            b=randmat(rng,2**(m//2),1)
            b=b@b.conj().T
            b/=opnorm(b)
            Y=np.kron(b,np.eye(2**(N-m//2)))
            y=np.kron(b,np.eye(2**(m//2)))
            W=np.linalg.matrix_power(U,p)
            q=(v@y@v).real
            z=opnorm(W@Y@W)
            bound=np.exp(p*delta)*(np.sqrt(q)+np.exp(-p*gap))
            assert z<=bound+1.e-10
            vals.append(z/bound)
    print("N=%d m=%d  Delta/d=%.7f   max improved RP ratio %.7f"%(N,m,delta/gap,max(vals)))

if __name__=='__main__':
    connectivity(4,2)
    connectivity(4,4)
    connectivity(6,2)
    for N in (4,6,8): moment(N)
    rp(6,4); rp(8,6)
    print("PASS")


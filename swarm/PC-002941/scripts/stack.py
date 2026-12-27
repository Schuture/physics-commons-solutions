"""Lossless wave stack checks (Fourier-Galerkin in the transverse variables).

Index zero is the propagating order, period and inter-row spacing one.
Only for numerical tests. All propagating-to-closed-to-propagating paths
within the chosen truncation and vertical slices enter via scattering composition.
"""
import itertools
import math
import numpy as np
from scipy.linalg import expm, solve
from scipy.special import j1, hyp0f1
from scipy.fft import fftn, ifftn
from scipy.sparse.linalg import LinearOperator, cg

pi=np.pi

def volume(d,r):
    return pi**(d/2)*r**d/math.gamma(1+d/2)

def odd_modes(d,H=12):
    m=np.array([v for v in itertools.product(range(-H,H+1),repeat=d-1)
                if sum(v)%2])
    return 2*pi*m

def series_coeff(d,r,k,pol,count=10,H=12):
    """Pair coupling for nonzero odd evanescent orders. For scalar k=0
    return the limiting coefficient AFTER removal of k^2."""
    G=odd_modes(d,H)
    g2=np.sum(G**2,axis=1)
    alpha=np.sqrt(g2-k*k)
    fac=hyp0f1(1+d/2,-(2*k*k+2j*alpha*k)*r*r/4)*volume(d,r)
    if pol=="E":
        mult=k*k-G[:,0]**2
    else:
        mult=k*k if k else 1.
    return np.exp(-np.arange(1,count+1)[:,None]*alpha[None,:])@(mult*abs(fac)**2/(2*alpha))

def grid(d,H):
    return np.array(list(itertools.product(range(-H,H+1),repeat=d-1)),int)

def parity_basis(m):
    # Under transverse reflections an E_1 incident wave has tangential parity
    # even-even for E1 and odd-odd for E2. Longitudinal component is odd-even.
    dim=m.shape[1]
    def component(parity):
        vecs=[]
        for abs_m in itertools.product(range(np.max(m)+1),repeat=dim):
            if any(v==0 and p for v,p in zip(abs_m,parity)):continue
            f=np.all(np.abs(m)==np.array(abs_m),axis=1).astype(float)
            for j,p in enumerate(parity):
                if p:f*=np.sign(m[:,j])
            vecs.append(f/np.linalg.norm(f))
        return np.array(vecs).T
    return [component([int((i==0) != (i==j)) for i in range(dim)]) for j in range(dim)],component([1]+[0]*(dim-1))

def base(d,H,k,pol="E",s=None):
    """Coordinate operators, a map from permittivity to slice generator, and vacuum basis."""
    m=grid(d,H)
    if s is None: s=np.zeros(d-1)
    s=np.asarray(s)
    G=2*pi*m+k*s
    zero=np.where(np.all(m==0,axis=1))[0][0]
    if pol=="E":
        assert np.max(abs(s))==0.
        bases,longitudinal=parity_basis(m)
        indices=np.vstack([np.abs(m[np.argmax(abs(S),axis=0)]) for S in bases])
        ndim=len(indices)
        ds=np.vstack([S.T@(longitudinal*(G[:,j,None]/k)) for j,S in enumerate(bases)])
        G2=np.sum((2*pi*indices)**2,axis=1)
        eye=np.eye(ndim)
        # Align each transverse wave vector with a basis vector before forming
        # the generator. This avoids subtracting |G|^2/k^2 from itself at small k.
        rot=eye.copy()
        par=np.zeros(ndim,dtype=bool)
        for j,col in enumerate(ds.T):
            ii=np.where(abs(col)>1.e-10)[0]
            assert len(ii) in (1,2)
            par[ii[0]]=True
            if len(ii)==2:
                a,b=col[ii]/np.linalg.norm(col[ii])
                rot[np.ix_(ii,ii)]=np.array([[a,-b],[b,a]])
        ds=rot.T@ds
        ds[~par,:]=0.
        bt=np.diag(np.where(par,0.,G2/(k*k)))
        def generator(per):
            epszz=longitudinal.T@per@longitudinal
            A=eye-ds@solve(epszz,ds.T,assume_a="pos",check_finite=False)
            ee=np.zeros_like(bt)
            offset=0
            for S in bases:
                n=S.shape[1]
                ee[offset:offset+n,offset:offset+n]=S.T@per@S
                offset+=n
            B=bt-rot.T@ee@rot
            return k*np.block([[np.zeros_like(A),A],[B,np.zeros_like(B)]])
        alpha=np.sqrt(np.maximum(G2-k*k,0.))
        Y=np.diag(np.where(par,k/np.where(par,alpha,1.),-alpha/k)).astype(complex)
        Y[0,0]=1j
    else:
        assert np.linalg.norm(s)<1
        indices=np.vstack([m[zero],m[:zero],m[zero+1:]])
        perm=np.r_[zero,np.arange(zero),np.arange(zero+1,len(m))]
        ndim=len(indices);eye=np.eye(ndim)
        G2=np.sum((2*pi*indices+k*s)**2,axis=1)
        def generator(per):
            B=np.diag(G2/(k*k))-per[perm][:,perm]
            z=np.zeros_like(B)
            return k*np.block([[z,eye],[B,z]])
        Y=-np.diag(np.sqrt((G2-k*k).astype(complex))/k)
        Y[0,0]=1j*np.sqrt(1-s@s)
    assert G2[0]<k*k and min(G2[1:])>k*k
    bal=np.diag(1./np.sqrt(np.abs(np.diag(Y))))
    bal[0,0]=1.
    P=np.block([[bal,bal],[Y@bal,-Y@bal]])
    Pi=np.linalg.inv(P)
    shifts=1.-2.*(np.sum(indices,axis=-1)%2)
    return m,shifts,P,Pi,generator

def empty(n):
    z=np.zeros((n,n),complex)
    return (z,np.eye(n,dtype=complex),np.eye(n,dtype=complex),z)

def transfer_scattering(T):
    # (a_right,b_right)=T(a_left,b_left)
    n=len(T)//2
    tout=np.linalg.inv(T[n:,n:])
    left=-tout@T[n:,:n]
    return left,tout,T[:n,:n]+T[:n,n:]@left,T[:n,n:]@tout

def shiftsign(S,signs):
    return tuple(x*signs[None,:]*signs[:,None] for x in S)

def star(L,R):
    """Redheffer composition, blocks (r_left,t_from_right,t_from_left,r_right)."""
    A,B,C,D=L
    E,F,G,H=R
    X=solve(np.eye(len(A))-D@E,np.hstack((C,D@F)),check_finite=False)
    Y=E@X
    n=len(A)
    Y[:,n:]+=F
    U=B@Y
    U[:,:n]+=A
    V=G@X
    V[:,n:]+=H
    return U[:,:n],U[:,n:],V[:,:n],V[:,n:]

def build_row(d,H,k,r,contrast,pol="E",ns=32,s=None):
    """Ball approximated by transverse pieces with areas at midpoints.
    ns pieces inside the ball, vacuum propagation in exact closed form.
    """
    m,sign,P,Pi,generator=base(d,H,k,pol,s)
    def vacuum(dz):
        T=Pi@generator(np.eye(len(m)))@P
        n=len(T)//2
        assert np.max(abs(T-np.diag(np.diag(T))))<1.e-7
        y=np.diag(np.exp(dz*np.diag(T)[:n]))
        return np.zeros_like(y),y,y,np.zeros_like(y)
    def part(rad,dz):
        q=2*pi*np.linalg.norm(m[:,None,:]-m[None,:,:],axis=2)*rad
        if d==2:
            f=2*rad*np.sinc(q/pi)
        else:
            f=pi*rad**2*np.where(q>0,2*j1(q)/np.where(q==0,1.,q),1.)
        eps=np.eye(len(m))+contrast*f
        return transfer_scattering(expm((Pi@generator(eps)@P)*dz))
    s0=vacuum(.5-r)
    chunks=[part(r*np.sqrt(1-((j+.5)*2/ns-1)**2),2*r/ns)
            for j in range((ns+1)//2)]
    for j in range(ns):
        s0=star(s0,chunks[min(j,ns-j-1)])
    s0=star(s0,vacuum(.5-r))
    return (s0,shiftsign(s0,sign)),P

def combined(rows,word):
    S=empty(len(rows[0][0]))
    for j in word:S=star(S,rows[j])
    return S

def boundary(L,R,P):
    A,B,C,D=L
    E,F,G,H=R
    u=solve(np.eye(len(A))-D@E,np.column_stack((C[:,0],D@F[:,0])),check_finite=False)
    v=E@u
    v[:,1]+=F[:,0]
    return P[[0,len(A)]]@np.vstack((u,v))

def step(L,S,R,P):
    left=boundary(L,star(S,R),P)
    right=boundary(star(L,S),R,P)
    T=right@np.linalg.inv(left)
    if np.max(abs(T.imag))>2.e-6:
        raise ValueError(('large imaginary residual',T))
    return T.real

def windows(rows,P,R):
    """Normalized transfer in each window of radius R in lexicographic order."""
    half=[empty(len(rows[0][0]))]
    for _ in range(R):
        half=[star(L,M) for L in half for M in rows]
    n=2**R
    table=np.empty((n,2,n,2,2))
    for i,L in enumerate(half):
        for j,Q in enumerate(half):
            # invariance of 0-order transfer under a common half-shift
            T=step(L,rows[0],Q,P)
            table[i,0,j]=T
            table[n-i-1,1,n-j-1]=T
    table=table.reshape((-1,2,2))
    det=np.linalg.det(table)
    if min(det)<=0:raise ValueError("not in a regime of positive local determinant")
    return table/np.sqrt(det[:,None,None]),det

def wordvalues(n,tab):
    r=int(round(np.log2(len(tab))))//2
    idx=np.zeros(n.size,dtype=int)
    for h in range(-r,r+1):idx=idx*2+np.roll(n,-h)
    return tab[idx]

def scaled_coefficient(tab):
    """Asymptotic variance density at 0 of a scalar function of iid window bits."""
    m=int(round(np.log2(len(tab))))
    u=(tab-np.mean(tab)).reshape((2,)*m)
    ans=np.mean(u*u)
    for i in range(1,m):
        l=u.mean(axis=tuple(range(i)))
        r=u.mean(axis=tuple(range(m-i,m)))
        ans+=2*np.mean(l*r)
    return ans

def electrostatic(d,r,chi,ticks,word,rtol=1.e-10):
    """Periodic spectral discretization of the static polarization equation.
    Projection uses symmetric sets of modes, deleting any Nyquist hyperplane.
    """
    n=len(word)
    shape=(ticks,)*(d-1)+(ticks*n,)
    p=np.meshgrid(*[2*pi*np.fft.fftfreq(q,d=1/ticks) for q in shape],indexing="ij",sparse=True)
    x=np.meshgrid(*[(np.arange(q)+.5)/ticks for q in shape],indexing="ij",sparse=True)
    stack=np.floor(x[-1]).astype(int)
    wc=.5*np.asarray(word)[stack]
    ball=((x[-1] % 1.)-.5)**2+sum(((y-wc+.5)%1.-.5)**2 for y in x[:-1])<=r*r
    g2=sum(z*z for z in p)
    ok=g2>0
    for y in p:ok=ok & (abs(y)<pi*ticks-.01)
    div=np.where(ok,1./np.where(g2==0,1.,g2),0.)
    size=np.count_nonzero(ball)
    def project(inp):
        u=np.zeros((d,)+shape)
        u[:,ball]=inp.reshape(d,-1)
        v=sum(p[i]*fftn(u[i]) for i in range(d))*div
        for i in range(d):u[i]=ifftn(p[i]*v).real
        return u[:,ball].ravel()
    A=LinearOperator((size*d,size*d),matvec=lambda u:u+chi*project(u),dtype=float)
    q=np.zeros(d*size);q[:size]=1.
    v,ier=cg(A,q,rtol=rtol,atol=1.e-12,maxiter=300)
    if ier:raise ValueError('failed CG')
    res=np.linalg.norm(A@v-q)/np.linalg.norm(q)
    ids=np.broadcast_to(stack,shape)[ball]
    C=np.bincount(ids,weights=chi*v[:size])/ticks**d
    return C,res

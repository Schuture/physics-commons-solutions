"""Two transverse short arcs, bounded polynomials and a single central crossing.
Small tests only. They do not establish the analytic inequalities."""
from itertools import product
import math
import numpy as np
import scipy.linalg as la
from raw_flow import data

rng=np.random.default_rng(44830912)
pi=math.pi
ratios={}
def chk(k,x,y,tol=1.e-11):
    if x>y*(1+1.e-9)+tol:raise AssertionError((k,x,y))
    if y>0:ratios[k]=max(ratios.get(k,0),x/y)

def modes(N,n):
    h,z,v,e,_,G,_,_=data(N)
    T=2*N
    K=(N-1)//2
    R=np.arange(n); S=K+R
    arcs=[R,R+N,S,S+N]
    V=np.zeros((T,4))
    for j,I in enumerate(arcs):
        V[I,j]=1/np.sqrt(n)
    j=np.arange(T)
    Fourier=np.exp(1j*h*np.outer(j,j))/np.sqrt(T)
    t=.3*(-1.)**j*np.sign(np.cos(h*j))
    special=np.array([K-1,K+1,-K+1,-K-1])
    F=np.concatenate([Fourier[:,special],V],axis=1)
    C=np.zeros((8,8))
    C[:4,:4]=-.30*np.eye(4)
    C[4:,4:]=.30*np.fliplr(np.eye(4))
    J=V@C[4:,4:]@V.T
    pp=(V[:,[0,2]]+V[:,[1,3]])/np.sqrt(2.)
    pm=(V[:,[0,2]]-V[:,[1,3]])/np.sqrt(2.)
    B=np.fliplr(np.eye(2))
    chk("parity decomposition",la.norm(J-.3*(pp@B@pp.T-pm@B@pm.T)),1.e-11)
    a=(pm[:,0]-pm[:,1])/np.sqrt(2.)
    chk("extra eigenvector",la.norm(J@a-.3*a),1.e-11)
    chk('eight column norm',la.norm(F,2),math.sqrt(2))
    chk('fourth powers of columns',np.max(np.sum(abs(F)**4,axis=0)),1/n)
    chk("forbidden frequencies",la.norm(Fourier[:,t>0].conj().T@pm),6/np.sqrt(n))
    chk("fourier mass at joins",la.norm(Fourier[:,special].conj().T@V),8/np.sqrt(n))
    chk('high modes',la.norm((G+.3*np.eye(T))@a),10/np.sqrt(n))
    trial=la.orth(np.column_stack([Fourier[:,t>0],a]))
    assert trial.shape[1]==N+2
    central=G+F@C@F.conj().T+.259*np.eye(T)
    lo=la.eigvalsh(trial.conj().T@central@trial,subset_by_index=[0,0])[0]
    chk('central positive bound',.259-lo,100/np.sqrt(n))
    # Chord restriction, including the column obtained after reversal.
    pairs=[(u,w) for u in R for w in S]
    q=np.array([v[u]+v[w] for u,w in pairs])
    chk("right-angle center",np.max(abs(q-1-1j)),4*n*h)
    chk("TE multiplier",la.norm(J*(e[:,None]*e.conj()).real,2),2*n*h)
    theta=np.exp(2j*pi*rng.random(N)); theta=np.r_[theta,theta.conj()]
    target=np.zeros((T,T),complex)
    for u,w in pairs:
        for r,s in [(u,w),(u+N,w+N)]:
            b=.3/n*theta[r]*theta[s]
            target[r,(s+N)%T]+=b
            target[s,(r+N)%T]+=b
    chk("shared correction",la.norm(target-theta[:,None]*J*theta.conj()[None,:]),1.e-11)
    for r in [1.,3.,20.]:
        for u in [v[R],v[S]]:
            # Same arc, opposite arcs and the two orthogonal arcs.
            for w in [u,-u,v[R],v[S],-v[R],-v[S]]:
                diff=(u[:,None]+w).ravel()
                for p in [0,1,1j,v[0],*v[::11],*rng.normal(size=10)]:
                    W=1+np.abs((abs(p-diff)**2-1)/h**2)
                    chk("arc-pair count",np.sum(W<=r),1000*n*np.sqrt(r))
                    chk("two-class weight",np.sum(1/W),2000*n)
    print('N',N,'n',n,'central trial min %.7g'%lo,'positive eigenvalues',int((la.eigvalsh(central)>0).sum()))
    return F,C,t

def flow(N,n):
    F,C,t=modes(N,n)
    h,z,v,e,_,G,_,_=data(N)
    T=2*N
    eta=np.exp(2j*pi*rng.random(N));eta=np.r_[eta,eta.conj()]
    def dest(j,i,l):
        return z[j]+z[(j+i+l)%T]-z[(j+i)%T]-z[(j+l)%T]
    labels=[(0,0)]+[tuple(dest(*args)) for args in [(0,1,2),((N-1)//2,2,-1)]]
    off=1.e-6*(np.array(labels)@np.array([1,1j]))
    ref=la.block_diag(*([G]*len(off)))
    V=la.block_diag(*([F]*len(off)))
    extra=0
    for p,lab in enumerate(labels):
        for j in range(T):
            for i in range(-4,5):
                for l in range(i+1,5):
                    if not i*l or (i-l)%2==0:continue
                    b0=tuple(lab+dest(j,i,l))
                    if b0 not in labels:continue
                    q=labels.index(b0)
                    k=(j+i+l+N)%T
                    amp=G[(j+i)%T,(j+l+N)%T]*eta[j].conj()*eta[(j+i)%T]*eta[(j+l)%T]*eta[k]
                    ref[p*T+j,q*T+k]+=amp
                    extra+=1
    assert extra>0
    chk('reversal',la.norm(ref-ref.conj().T),1.e-12)
    ray=(1+1j)/np.sqrt(2)
    def mat(s,omega):
        p=(v[None,:]+h*h*(s*ray+off[:,None])).ravel()
        d=(abs(p)**2-1)/h**2
        u=(1+abs(d))**(-.5)
        f=V*u[:,None]
        a=f[:,:8]
        D=(ref+np.diag(d-omega))*np.outer(u,u)
        return D,f,D+a@C@a.conj().T
    def neg(M):return int(np.sum(la.eigvalsh(M)<0))
    for omega in [-.003,0,.017]:
        base0,f,cent=mat(0,omega)
        start=neg(base0); moved=neg(cent)
        assert moved<=start-1,(N,n,start,moved)
        stop=None
        for end in [.25,.4,.55,.8,1.1,1.4,2.]:
            base,f,U=mat(end,omega)
            if neg(base)==start and neg(U)==start:
                stop=end
                break
        if not stop:raise RuntimeError((N,n,start,moved,neg(U),neg(base)))
        left=0.
        for k in range(26):
            s=(left+stop)/2
            B,H,S=mat(s,omega)
            P=H[:,:8]
            Z=la.solve(B,P,assume_a='her')
            L=la.inv(C)+P.conj().T@Z
            current=start+(la.eigvalsh(L)>0).sum()-(la.eigvalsh(C)>0).sum()
            if current>moved:stop=s
            else:left=s
        vals,U=la.eigh(S,subset_by_index=(moved,moved))
        x=U[:,0]
        res=la.norm(S@x)
        assert res<1.e-6 and neg(B)==start
        fac=la.norm(P.conj().T@x)
        assert fac>1.e-5
        leak=la.norm(H[:,8:].conj().T@x)
        chk('central versus all offsets',leak,.3*math.sqrt(2)*la.norm(H[:,8:].conj().T@Z,2)+1.e-4)
        print('N',N,'n',n,'omega',omega,'count change',moved-start,'sample crossing %.8f residual %.6g other modes %.6g'%(s,res,leak))


def prodval(A,t):
    return np.imag(np.prod(1+1j*t*A,axis=-1))/t

def polynomials():
    # The diagonal is retained separately when squaring the whole sum.
    for t in [.01,.3]:
        for N in [5,7,9]:
            I=np.array(list(product([0,1],repeat=N)))
            w=rng.uniform(-np.sqrt(2/N),np.sqrt(2/N),N)
            P=np.sum(w*w)+4*np.mean((I@w)*((1-I)@w))
            chk('averaging all splits',abs(P-w.sum()**2),1.e-12)
            U=prodval(I*w,t)
            V=prodval((1-I)*w,t)
            chk('odd product bound',max(abs(U)),np.exp(t*t)/t)
            chk('square output',abs(np.sum(w*w)+4*np.mean(U*V)),2+4*(np.exp(t*t)/t)**2)
            # Expand the averaged product directly.
            Q=sum((-.25*t*t)**((len(s)-2)//2)*
               2**(len(s)-1)*np.prod(w[list(s)]) for s in
               (tuple(np.flatnonzero(r)) for r in I) if len(s)>=2 and len(s)%2==0)
            chk('averaged product coefficients',abs(Q-4*np.mean(U*V)),1.e-11)
    # Bounds on the first two derivatives of inverse triangle kernels.
    for D in [.02,.13,1.,3.]:
        u=np.linspace(-200.,200.,100001)
        v=np.sinc(u/(2*pi))**2*D/(2*pi)
        for j in range(3):
            chk('triangle derivatives',np.trapezoid(abs(v),u)/D,D**j)
            v=np.gradient(v,u/D)
    for N in [4097,16385]:
        n=9
        h=pi/N
        D=4*n*h
        M=lambda x: 2*np.maximum(1-abs(x)/(2*D),0)-np.maximum(1-abs(x)/D,0)
        q=np.exp(1j*h*np.arange(n))[:,None]+np.exp(1j*h*((N-1)//2+np.arange(n)))
        filt=lambda z:M(z.real-1)*M(z.imag-1)+M(z.real+1)*M(z.imag+1)
        chk('filter on required terms',np.max(abs(1-filt(q))),1.e-12)
        chk('filter on conjugates',np.max(abs(1-filt(-q))),1.e-12)
        chk('filter on mixed terms',np.max(abs(filt(q-2*np.exp(1j*h*np.arange(n))[:,None]))),1.e-12)
    print('Polynomial splitting and right-angle filtering passed.')

def block_moments():
    # Four distinct independent classes, two possible labels in each.
    # Exact sign averages, a finite subset of the actual convolution entries.
    N=193;n=6
    h,z,v,e,_,_,_,_=data(N,c=.05)
    j0=(N-1)//2
    classes=[[0,1],[2,3],[4,5],[j0,j0+1]]
    t=list(product(range(2),repeat=4))
    D=4*n*h
    M=lambda x: 2*max(1-abs(x)/(2*D),0)-max(1-abs(x)/D,0)
    filt=lambda q:M(q.real-1)*M(q.imag-1)+M(q.real+1)*M(q.imag+1)
    W=lambda q:(1+abs(abs(q)**2-1)/h**2)**(-.5)
    labels=np.array([a for a in product([-1,1],repeat=4)])
    entries=[]
    rows=v[:n+2]
    cols=set()
    det=0
    for idx in t:
        j=[c[r] for c,r in zip(classes,idx)]
        qq=labels@z[j]
        for p in range(len(rows)):
            for x in qq:
                q=(x[0]+1j*x[1])*(.05*h*h)
                k=filt(q)
                if k<1.e-9 or W(rows[p]-q)<1/np.sqrt(60):continue
                det+=1
                u=tuple(z[p]-x)
                cols.add(u)
                entries.append((idx,p,u,W(rows[p])*W(rows[p]-q)*k/(2*n)**2))
    assert det>0
    cols=sorted(cols)
    A=np.zeros((2,2,2,2,len(rows),len(cols)))
    for idx,p,u,a in entries:A[idx+(p,cols.index(u))]+=a
    signs=np.array(list(product([-1,1],repeat=8))).reshape(-1,4,2)
    Y=np.einsum('ai,aj,ak,al,ijklmn->amn',signs[:,0],signs[:,1],signs[:,2],signs[:,3],A)
    yvals=np.linalg.svd(Y,compute_uv=False)
    for p in [2,8]:
        mats=[]
        for b in product([0,1],repeat=4):
            I=[j for j,r in enumerate(b) if r]
            K=[j for j,r in enumerate(b) if not r]
            R=A.transpose(I+[4]+K+[5]).reshape(2**len(I)*len(rows),-1)
            sv=la.svdvals(R)
            chk('restricted flattening HS',la.norm(R),1.e9*60*4**4)
            chk('restricted flattening norm',max(sv),1.e5*4**4/np.sqrt(n))
            chk('trace interpolation',np.sum(sv**(2*p)),max(sv)**(2*p-2)*la.norm(R)**2)
            mats.append(np.sum(sv**(2*p)))
        numer=np.mean(np.sum(yvals**(2*p),axis=-1))
        chk('moment tensor',numer,(2*p)**(4*p)*sum(mats))
        print('Low filter convolution entries',det,'p',p,'moment %.6g, sum of flattened traces %.6g'%(numer,sum(mats)))
    # Count all nonzero interactions on a coarsened local lattice at fixed q.
    for R in [1.,2.,4.,10.]:
        for c in [.2,.04]:
            w=np.arange(-int(8*R/c),int(8*R/c)+1)*c*h*h
            for q in [1+1j,1+(.98-.25*h)*1j]:
                pc=q/2+1j*q/abs(q)*np.sqrt(1-abs(q)**2/4)
                pp=pc+w[:,None]+1j*w
                count=2*np.sum((np.abs(abs(pp)**2-1)<=R*h*h)&(np.abs(abs(pp-q)**2-1)<=R*h*h))
                chk('transverse row pairs',count,1.e4*(R/c)**2)
    print('Transverse Hilbert-Schmidt count passed.')

def rates():
    for u in [1.e20,1.e100,1.e200]:
        assert -7./16+(1+.04)/8 < -.30
        assert .3*u>math.log(1.e30)+.25*u
        assert .25*u>math.log(1.e12)+.2*u
        assert .01*u>math.log(1.e14)+.005*u
        assert .005*u>math.log(1.e10)+.002*u
        assert -1+.05+.025+.025+.02<-.85
    # Check absolute summability estimate used with the decoupling factors.
    for a in [1,3,5,7,9,45,101,325]:
        for b in [1,3,5,7,9,65,425]:
            m=a+b
            if m<4:continue
            log1=m*math.log(48)+(m-2)*math.log(.01)
            chk('degree series',np.exp(log1),1.e4*.5**m)
    print('Exponent and series bounds passed.')

if __name__=='__main__':
    polynomials()
    block_moments()
    for N,n in [(49,5),(89,8),(129,10)]:flow(N,n)
    modes(513,19)
    rates()
    for k,v0 in sorted(ratios.items()):print('%-36s largest ratio %.8g'%(k,v0))


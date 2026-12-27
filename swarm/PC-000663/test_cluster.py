"""Tests of the two-scale localization comparison and finite-cluster formulas."""
import numpy as np
from numpy.linalg import norm as _norm
from scipy.linalg import eigh,expm
from itertools import combinations,product
from fractions import Fraction as Fr
from math import log
from test_chain import spins,hamiltonian,sector_loss,hs,norm,in_sector
from test_patch import pe

def fejer_comparison():
    # Pinch a spin inside a four-site interval and test it against the full six sites.
    h=np.array([230.4,-350.,1.17,1.267,560.,-142.1])
    n=len(h); s=spins(n); mask=s.sum(axis=1)==0
    H=hamiltonian(h)[0]; B=hamiltonian(h[1:-1])[0]
    z=np.diag(spins(n-2)[:,1].astype(float))
    w,V=eigh(B)
    q=V@np.diag(np.diag(V.T@z@V))@V.T
    emb=lambda M:np.kron(np.eye(2),np.kron(M,np.eye(2)))
    Y=emb(q); Z=emb(z)
    E,U=eigh(H)
    Q=U@np.diag(np.diag(U.T@Y@U))@U.T
    assert norm(Q@H-H@Q)<1.e-10
    assert abs(np.max(abs(Y@H-H@Y)))>1.e-8
    A=H.copy()
    _,_,bonds=hamiltonian(h)
    A-=bonds[0]+bonds[-1]
    def corr(M,R,t):
        d,S=eigh(in_sector(M,mask)); v=in_sector(R,mask)
        r=(S.T@v@S)**2/len(d)
        return r,np.sinc(t*(d[:,None]-d[None,:])/np.pi)
    g=min(np.diff(w))
    for t in [1.,10.,500.]:
        R=Z-Y
        p,y=corr(H,R,t/2)
        p0,y0=corr(A,R,t/2)
        F=(p*y**2).sum(); F0=(p0*y0**2).sum()
        assert F0<=(2./(t*g))**2*hs(in_sector(R,mask))**2+1.e-12
        for T in [t,100*t,1.e6*t]:
            r,k=corr(H,R,T)
            assert abs((r*k).sum())<=2*F+t/T*r.sum()+1.e-12
            loss1=sector_loss(in_sector(H,mask),in_sector(Z,mask),T)
            loss0=sector_loss(in_sector(A,mask),in_sector(Z,mask),T)
            bound=10*norm(Q-Y)+2*F+t/T*r.sum()+hs(in_sector(R,mask))**2/(T*g)
            assert abs(loss1-loss0)<=bound+1.e-12
    print("Fejer comparison, pinch difference %.7g local gap %.7g"%(norm(Q-Y),g))

def block_kam(h,groups):
    n=len(h); H,D,edges=hamiltonian(h); d=len(D)
    s=spins(n); Z=np.diag(s[:,0].astype(float))
    mask=s.sum(axis=1)==0
    g=np.array(groups)
    inter=g[:,None]!=g[None,:]
    V=sum(edges)
    diag=np.diag(D); gap=D[:,None]-D[None,:]
    m=np.min(abs(gap[inter]))
    assert m>20
    Ad=np.divide(inter*V,gap,out=np.zeros_like(V),where=inter)
    T=((Ad@(V*inter)-(V*inter)@Ad)/2)*(~inter)
    assert np.max(abs(T-T.T))<1.e-12
    H1=H
    P=np.eye(len(D))
    old=norm(H*inter)
    for _ in range(8):
        A=np.divide(H1*inter,gap,out=np.zeros_like(V),where=inter)
        assert norm(A+A.T)<1.e-12
        U=expm(A)
        H1=U@H1@U.T
        P=U@P
        new=norm(H1*inter)
        assert new<=n*12*old/m+1.e-10
        old=new
    Y=P@Z@P.T
    rem=norm((H1-H-T)*(~inter))
    assert rem<=32*n**3/(m*m)
    assert norm(Y-Z-Ad@Z+Z@Ad)<16*n**2/m**2
    direct=0.
    for t in [.0001,.05,.5,10.,1.e3]:
        direct=max(direct,abs(sector_loss(in_sector(H1*(~inter),mask),in_sector(Y*inter,mask),t)
                      -sector_loss(in_sector(diag,mask),in_sector(Ad@Z-Z@Ad,mask),t)))
    assert direct<512*n**3/m**3
    return H1,T,D,m,rem,direct

def isolated_checks():
    # Mark at the left endpoint for the two bond distances, and two disjoint hops.
    s=spins(4)
    for a in [np.array([1,-1,0,0]),np.array([1,0,-1,0]),np.array([1,-1,1,-1])]:
        ordered=[(i,j) for i,j in product(range(len(s)),repeat=2)
                 if np.array_equal(s[i]-s[j],2*a)]
        G=np.arange(len(s))
        for i,j in ordered: G[j]=i
        for scale in [80.,350.,2000.]:
            h=scale*np.array([1.,-3.1,7.92,-13.35])
            h[0]+=.23-h@a
            H,T,D,m,r,off=block_kam(h,G)
            diag2=T.diagonal()
            for i,j in ordered:
                assert abs((H[i,i]-H[j,j])-(D[i]-D[j])-(diag2[i]-diag2[j]))<=2*r+1.e-9
                leading=(1./(2*abs(h[2]-h[1])) if a[2]==-1 else 0.)
                assert abs(2*abs(T[i,j])-leading)<10./(m*m)
                if a[1]==-1 and a[2]==0: assert T[i,j]==0.
            if scale==350.:
                print("direction",tuple(int(x) for x in a),"min gap %.8g remainder %.8g intergroup error %.8g"%(m,r,off))

def rank_two():
    # Exhaust all ternary directions modulo sign and all associated rank-two
    # subspaces for four sites, independent of physical small-gap probabilities.
    S=spins(4)
    dirs=np.array([v for v in product((-1,0,1),repeat=4) if any(v) and v[np.flatnonzero(v)[0]]==1])
    edge=np.diff(np.eye(4),axis=0)
    maxq=0; cnt=0
    for a,b in combinations(dirs,2):
        A=np.stack([a,b])
        Q=A.T@np.linalg.inv(A@A.T)@A
        def inside(U):return np.max(abs(U-U@Q),axis=-1)<1.e-9
        assert np.sum(inside(edge))<=2
        same=inside(S[:,None,:]-S[None,:,:])
        assert same.sum(axis=1).max()<=4
        maxq=max(maxq,same.sum(axis=1).max())
        # Slopes in the (1,sqrt(2)) direction of the two spacing coordinates.
        V=A.T@np.linalg.solve(A@A.T,[1.,np.sqrt(2)])
        gap=abs(S@V[:,None]-(S@V)[None,:])
        assert np.min(gap[same&~np.eye(len(S),dtype=bool)])>1.e-2
        cnt+=1
    print("rank-two tests",cnt,"largest group",maxq)
    # Lower-threshold bookkeeping independent of any floating point approximations.
    a,b,d,t=[Fr(x) for x in ("0.01","0.30","0.21","0.005")]
    assert 3*(1-b)>2+t and d/6-2*a>t and b-d-2*a>t and a>t
    print("triple, discriminant, block and isolated exponent margins passed")

def shrinking():
    # Check which second-order denominators can affect the local response.
    for n in range(2,24):
        for j in range(n):
            near=set(range(max(0,j-5),min(n,j+6)))
            for p in [1,2]:
                for k in [j-p,j+p]:
                    if k not in range(n): continue
                    for e in range(n-1):
                        controls=set(range(max(0,e-1),min(n,e+3)))
                        if controls&{j,k}: assert controls<=near
    print("five-site radius test passed")

def sparse_chain():
    # A chain with a deliberate rank-two resonance, compare retaining only
    # two active exchanges and the connected expansion, and a separated pair.
    n=6;s=spins(n); mask=s.sum(axis=1)==0
    Z=np.diag(s[:,2].astype(float))
    for active in [(1,2),(0,2),(1,4)]:
        rng=np.random.default_rng(51)
        h=rng.uniform(-20000.,20000.,n)
        for e in active: h[e+1]=h[e]+rng.uniform(-.4,.4)
        H,D,V=hamiltonian(h)
        def loss(S,t):
            Y=sum([V[i] for i in S],np.diag(D))
            return sector_loss(in_sector(Y,mask),in_sector(Z,mask),t)
        err=0.
        for t in [.03,.28,1,27,1.e4]:
            s0=[loss([i],t) for i in range(n-1)]
            f=sum(s0)
            for i,j in combinations(range(n-1),2):
                mix=loss((i,j),t)-s0[i]-s0[j]
                if j-i>2: assert abs(mix)<1.e-8
                else:f+=mix
            e=abs(loss(range(n-1),t)-f)
            assert e<.0005
            err=max(err,e)
        print("deliberately close edges",active,"max cluster error %.5g"%err)

if __name__=="__main__":
    fejer_comparison()
    isolated_checks()
    rank_two()
    shrinking()
    sparse_chain()


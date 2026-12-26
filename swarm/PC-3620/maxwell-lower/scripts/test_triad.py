"""Scalar oscillations on axes and face diagonals. Static words, skew
first derivatives and comparisons for the explicit Fourier-cutoff proof.
"""
from itertools import product,permutations,combinations
import numpy as np
from numpy.linalg import norm,solve
from collections import Counter
rng=np.random.default_rng(62821)
E=np.eye(3)
A=1/16
pairs=list(combinations(range(3),2))
axes=[tuple(e) for e in np.eye(3,dtype=int)]
faces=[tuple((E[i]+sg*E[j]).astype(int)) for i,j in pairs for sg in (1,-1)]
reps=axes+faces
C=np.r_[np.ones(3)/64,np.ones(6)/16]
base=np.r_[np.full(3,A*A),np.zeros(6)]
base3=9*(C-base)/2
base7=49*(C-base)/2
L=base+base3+base7
gamma=6*C[0]+6*C[3]
NU=np.array(reps)
def P(u):
    u=np.array(u)
    return np.outer(u,u)/(u@u)
def Q(u,p):
    u=np.array(u)
    return (np.outer(u,p)+np.outer(p,u)-2*(u@p)*P(u))/(u@u)
def S2(u,p):
    u=np.array(u)
    return (E-np.outer(p,p)+2*(u@p)*Q(u,p)+(p@p-1)*P(u))/(u@u)
def G(u,t,p):
    u=np.array(u)
    y=u+t*p
    return (t*t*E-np.outer(y,y))/(y@y-t*t)
def J(X):
    return np.r_[np.diag(X),[s*X[i,j] for i,j in pairs for s in (1,-1)]]
def angles():
    print("static amplitude baseline",L)
    X=rng.normal(size=(3,3))
    assert norm(sum(v*P(u) for v,u in zip(J(X+X.T),reps))-X-X.T)<1.e-12
    A0=2*sum(l*P(u) for l,u in zip(L,reps))
    print("scalar shift / d²",A0[0,0],"gamma",gamma)
    assert norm(A0-A0[0,0]*E)<1.e-12 and A0[0,0]<20
    for j in range(5):
        p=rng.normal(size=3)
        total=2*sum(c*S2(u,p) for c,u in zip(C,reps))
        T=(p@p-1)*E-np.outer(p,p)
        exact=gamma*(11*E/15+T@(E+2*np.outer(p,p))/15)
        assert norm(total-exact)<1.e-12
    errs=[]
    for u,r in product(reps,[1,3,7]):
        v=r*np.array(u,dtype=float)
        for _ in range(50):
            t=rng.uniform(.001,.01)
            p=rng.uniform(-4,4,3)
            h=1+norm(p)
            eg=G(v,t,p)
            assert norm(eg+P(v))<1.e3*t*h
            assert norm(eg+P(v)+t*Q(v,p))<1.e3*(t*h)**2
            even=.5*(eg+G(-v,t,p))
            errs.append(norm(even+P(v)-t*t*S2(v,p))/(t*h)**4)
    print("even Taylor error / (t(1+|p|))^4",max(errs))
    assert max(errs)<1.e5
def h_squares(xi,y):
    w=np.r_[base[:3],y**2]
    v=w-base
    # a+b=xi-v, a/9+b/49=-v
    a=(-v-(xi-v)/49)/(1/9-1/49)
    b=xi-v-a
    return np.stack([w,base3+a,base7+b])
def ray_fields(xi,y):
    h=h_squares(xi,y)
    assert np.max(abs(h[1:]/np.stack([base3,base7])-1))<.1
    return np.sqrt(h)
def rays():
    for i in range(10):
        xi=rng.uniform(-.005,.005,9)
        y=rng.uniform(-.0001,.0001,6)
        H=ray_fields(xi,y)
        assert max(abs(H[0]**2+H[1]**2/9+H[2]**2/49-C))<1.e-14
        assert max(abs((H**2).sum(axis=0)-L-xi))<1.e-14
        assert H.max()<2
    # derivative cross-terms from G_2 on a variable ray
    p0=np.array([.3,-.7,1.2])
    n0=np.array([.44,-.6,.8])
    lam=rng.uniform(-.0001,.0001,9)
    y=rng.uniform(-.0001,.0001,6)
    M=128
    k=np.fft.fftfreq(M)*M
    t=np.arange(M)*2*np.pi/M
    H=np.stack([ray_fields(lam*np.sin(a),y*np.cos(a)) for a in t])
    # keep constant sign in first row here, it affects only quadratic products
    H[:,0,3:]=y[None,:]*np.cos(t[:,None])
    o=0
    for i,u in enumerate(reps):
        F=np.fft.fft(H[:,:,i],axis=0)
        ds=np.stack([S2(u,p0+t0*n0)-S2(u,t0*n0) for t0 in k])
        v=np.fft.ifft(ds[:,None,:,:]*F[:,:,None,None],axis=0)
        w=np.sum(v*(H[:,:,i]/np.array([1,9,49]))[:,:,None,None],axis=1)
        o=max(o,np.max(abs(w-C[i]*(S2(u,p0)-S2(u,np.zeros(3))))))
    print("variable amplitude cancellation",o)
    assert o<1.e-10
def R(a,b,p):
    return sum(P(z)@Q(x,p)-Q(z,p)@P(x) for x,_,z in permutations([a,b,-a-b]))
def Y(K):
    D=np.zeros((3,3))
    for i in range(3):
        j,m=[x for x in range(3) if x!=i]
        D[i,[j,m]]=solve([[-1,.5],[.5,-1]],[K[j,i,j],K[m,i,m]])
    return np.array([-(D[i,j]+sig*D[j,i])/(4*A*A) for i,j in pairs for sig in (1,-1)])
def K(w,g):
    V=sum(g)*E-2*np.diag(g)
    return np.stack([np.outer(col,w)-np.outer(w,col) for col in (V+np.diag(g)).T])
def variables(z):
    w=np.sin(z)+.3*np.cos(2*z)
    g=np.cos(z)-.6*np.sin(2*z)
    return K(w,g)
def skew_test():
    # use a separated profile to test the zero-order term at first order
    z=rng.normal(size=3)
    h=1.e-5
    y=Y(variables(z))
    dy=np.stack([(Y(variables(z+h*f))-Y(variables(z-h*f)))/(2*h) for f in E])
    k=np.zeros((3,3,3))
    mult=np.zeros((3,3))
    for l,(i,j,sig) in enumerate((i,j,s) for i,j in pairs for s in (1,-1)):
        a,b=E[i],sig*E[j]
        other=3-i-j
        for m,p in enumerate(E):
            W=R(a,b,p)
            k[m]-=2*A*A*y[l]*W
            for I,J in [(i,j),(j,i)]:
                sg=1 if I==i else sig
                if m==J:assert abs(W[I,J]+sg)<1.e-12
                if m==other:assert abs(W[I,m]-.5*sg)<1.e-12
            assert norm(W+W.T)<1.e-12
            assert norm(np.delete(np.delete(W,m,axis=1),m,axis=0))<1.e-12
        for v,w,r in permutations([a,b,-a-b]):
            d=dy[:,l]
            if (v!=0).sum()==2:mult-=2*A*A*(P(r)@Q(v,d)-Q(r,d)@P(v))
            if (w!=0).sum()==2:mult+=2*A*A*Q(r,d)@P(v)
    print("skew matrix error, multiplication asymmetry",norm(k-variables(z)),norm(mult-mult.T))
    assert norm(k-variables(z))<1.e-12 and norm(mult-mult.T)<1.e-7

def all_words():
    waves=[tuple(r*s*v) for r in [1,3,7] for v in NU for s in [1,-1]]
    zero=(0,0,0)
    full=np.array([*waves,zero])
    ix={tuple(x):i for i,x in enumerate(full)}
    L=len(waves)
    words={}
    for ell in [2,3,4]:
        X=np.indices((L+1,)*(ell-1)).reshape(ell-1,-1).T
        y=np.cumsum(full[X],axis=1)
        prim=np.all((y!=0).any(axis=2),axis=1)
        inds=np.array([ix.get(tuple(v),-1) for v in -y[:,-1]])
        words[ell]=np.column_stack([X,inds])[prim&(inds>=0)]
    counts=Counter()
    for word in words[3]:
        if L in word:continue
        assert len(set(word//18))==1
        if np.max(word)<18:
            m=sum(word>=6)
            assert m==1 or m==3
            counts[m]+=1
    print("primitive counts by length", [len(x) for x in words.values()],"imaginary counts",counts)
    assert len(words[2])==54 and counts[1]==6*12
    return words,full
def homogeneous(words,full):
    # Static local fixed point, including quartic returns
    v=-2*(L[0]+2*L[3])
    labels=full.shape[0]-1
    ray_y=np.zeros(6)
    T=np.array([[1.,.3,-.1],[.3,-.9,.2],[-.1,.2,.6]])*1.e-6
    B={}
    for ell in [3,4]:
        wds=words[ell]
        cumul=full[wds].cumsum(axis=1)
        B[ell]=np.stack([np.linalg.multi_dot([P(u) for u in seq[:-1]]) for seq in cumul])
    def field(d,xi):
        vals=ray_fields(xi,ray_y).astype(complex)
        vals[0,3:]=1j*ray_y
        return np.r_[d*np.stack([vals,vals.conj()],axis=-1).reshape(-1),v*d*d]
    def static(d,xi):
        f=field(d,xi)
        return sum(np.prod(f[words[key]],axis=1)@B[key].reshape(-1,9) for key in B).reshape(3,3)
    for d in [1.e-8,1.e-9,1.e-10]:
        xi=np.zeros(9)
        errors=[]
        for i in range(6):
            mat=static(d,xi)/d**2
            assert norm(mat-mat.T)<1.e-12 and norm(mat.imag)<1.e-12
            xi=.5*J(T-mat.real)
            errors.append(norm(mat-static(d,xi)/d**2))
        print("static iteration d, max xi, error sequence",d,max(abs(xi)),np.asarray(errors))
        f=field(d,xi)
        t=f[-1]*E+sum(f[i]**2*P(u) for i,u in enumerate(full[:-1]))+static(d,xi)
        assert norm(t/d**2-T)<1.e-10
if __name__=="__main__":
    angles()
    rays()
    skew_test()
    homogeneous(*all_words())

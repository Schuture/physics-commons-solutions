"""Check transfer estimates and the local Dirichlet reduction. The examples use larger
amplitudes, or shorter words, for visibility. They do not verify the asymptotic theorem."""
import numpy as np
from scipy.optimize import brentq
rng=np.random.default_rng(3612)
def step(w, e):
    k=np.sqrt(complex(e))
    s=w*np.sinc(k*w/np.pi); c=np.cos(k*w)
    return np.real(np.array([[c,s],[-e*s,c]]))
def matrix(word,e):
    t=np.eye(2)
    for w,q in word:
        t=step(w,e+q)@t
    return t
def norm(T):return np.linalg.norm(T,2)
def full(word, v, e, times=12):
    y=[v]
    for w,q in word:
        v0=y[-1]
        for z in np.linspace(w/times,w,times):
            y.append(step(z,e+q)@v0)
    return np.array(y)

def solve_chain(n):
    # Work in the scaled variable x/s. The prefix with very large transfer
    # is followed by its inverse, so even the full cell can be transparent.
    e=.62; b=.23
    a=(np.pi/(2*np.sqrt(e+b)),b)
    c=(np.pi/(2*np.sqrt(e-b)),-b)
    prefix=[a,c]*n; rev=[c,a]*n
    # The bumps are an integer number of half-waves; the rest is a rotation.
    tails=[[(np.pi/np.sqrt(e+t),t),(.4+i/7,0)] for i,t in enumerate((.1,-.06,.18))]
    words=[prefix+rev+t for t in tails]
    G=matrix(prefix,e)
    U,z,V=np.linalg.svd(G); N=z[0]
    y=np.array([1,1j*np.sqrt(e)])
    traj=[y]
    for W in words:
        traj.append(matrix(W,e)@traj[-1])
    amp=max(np.linalg.norm(full(W,traj[i],e),axis=1).max() for i,W in enumerate(words))
    traj=np.array(traj)/amp
    err=np.abs(np.abs(traj[0])-np.abs(traj[-1])).max()
    left=traj@(V[1:2].T@V[1:2])
    right=traj-left
    small=N*max(np.linalg.norm(left@G.T,axis=1).max(),np.linalg.norm(right,axis=1).max())
    def edge(ed,V0,growing):
        w,q=ed
        s=np.linspace(0,1,80)
        Y=np.array([step(t if growing else -t,e+q)@V0 for t in s])
        r=6*(1-2*s)*Y[:,0]+(1 if growing else -1)*12*s*(1-s)*Y[:,1]
        return np.trapezoid(abs(r)**2,s)
    rn=[]; peak=0; dire=[]
    for i,W in enumerate(words):
        # L^2 defect of the localized trial, all four cutoff strips of formula (23).
        a1=edge(prefix[0],right[i],True)
        a2=edge(prefix[-1],G@left[i+1],False)
        a3=edge(prefix[0],right[i+1],True)
        a4=edge(prefix[-1],G@left[i],False)
        rn.append((a1+a2+a3+a4)**.5)
        peak=max(peak,np.linalg.norm(full(W[len(prefix):],G@traj[i],e),axis=1).max())
        # Reconstruct w_(i-1)+w_i, including first derivatives, on prefix i.
        lc=full(prefix,left[i],e);rc=full(prefix,right[i],e)
        t=np.r_[0,np.cumsum(np.repeat([w/12 for w,q in prefix],12))]
        def cut(V,t,sgn):
            u=np.clip(t,0,1)
            out=(u*u*(3-2*u))[:,None]*V
            out[:,1]+=sgn*6*(u-u*u)*V[:,0]
            return out
        wij=cut(rc,t,1)+lc-cut(lc,t[-1]-t,-1)
        wprev=cut(lc,t[-1]-t,-1)+rc-cut(rc,t,1)
        peak=max(peak,np.linalg.norm(wij,axis=1).max(),np.linalg.norm(wprev,axis=1).max())
        assert np.max(abs(wij+wprev-full(prefix,traj[i],e))) < 1e-8
        def eq(E):return matrix(W+prefix,E)[0,1]
        offsets=np.r_[0,np.geomspace(1e-14,.5,320)]
        for sign in [-1,1]:
            prev=eq(e); x=e
            for de in offsets[1:]:
                w=e+sign*de; b0=eq(w)
                if prev*b0<=0:
                    dire.append(abs(brentq(eq,min(x,w),max(x,w),xtol=1e-15)-e))
                    break
                x=w; prev=b0
    print("cut n=%2d N=%.5g  closure err=%.2g   small*N=%.4g   peak=%.3g   defect*N=%.3g   dist*N=%.4g"%
        (n,N,err,small,peak,max(rn)*N,min(dire)*N))
    assert err<1e-6 and small<=1.00001 and peak>.45 and max(rn)*N<150 and min(dire)*N<1e4

def grid():
    # Relative interaction on a rough background and perturbative grid comparison.
    maxerr=0; mindet=100.
    for _ in range(1000):
        W=list(zip(rng.uniform(.02,.15,30),rng.uniform(-.2,.2,30)))
        e=rng.uniform(-1.7,1.7); t=rng.uniform(.2,2.2)
        P=np.eye(2); bound=1
        for l,q in W:
            P=step(t*l,e+q)@P
            bound=max(bound,norm(P))
        ell0=sum(x[0] for x in W); ell=ell0
        # bound the whole prefix, allowing for times inside one mesh step
        bound*=np.exp(t*.15*2)
        eps=.5/(5*bound**2*ell)
        T=matrix([(l*(t+eps),q) for l,q in W],e+eps)
        r=abs(np.log(norm(T)/norm(P)))/(bound**2*ell*5*eps)
        maxerr=max(maxerr,r)
        # normalize each half of a site to length 1
        a=.13; t0=rng.uniform(.0001,1/128)
        L=matrix([(1/15,t0**2*(q+e)) for l,q in W],0.)
        L1=matrix([(1/15,t0**2*(q+e+(a if i<15 else -a))) for i,(l,q) in enumerate(W)],0.)
        F=(np.linalg.solve(L,L1)-np.eye(2))/(a*t0*t0)
        mindet=min(mindet,-np.linalg.det(F))
    print("grid: max log-growth change / Gronwall cost",maxerr)
    print("rough background: min -det(F)",mindet)
    assert maxerr<1 and mindet>.5

def dictionary():
    # toy version with 3 scales, including K random child choices and
    # zero-mean offsets constant on children. Reuse versus only repeating one word.
    K=32; r=20
    data=np.array([[1.,.7],[.45,1.1],[.2,.4],[.11,1.],[.07,.9],[.05,1.3]])
    for scale,e in data:
        laws={}
        for u in [-2,-1,0,1,2]:
            laws[u]=np.array([matrix([(scale,w+.1*u) for w in q],e) for q in .2*rng.choice([-1,1],(K,20))])
        for level in range(1,3):
            nxt={}
            for u in range(level-2,3-level):
                mat=[]
                for i in range(K):
                    T=np.eye(2)
                    for off in np.repeat([0,rng.integers(-1,2),0,0],r//4):
                        T=laws[u+off][rng.integers(K)]@T
                    mat.append(T)
                nxt[u]=np.array(mat)
            laws=nxt
        logs=np.log(np.linalg.svd(laws[0],compute_uv=False)[:,0])
        print("small dictionary 1/s=%.2g e=%.2g  median log norm %.4g, max %.4g"%(scale,e,np.median(logs),logs.max()))
if __name__=="__main__":
    grid()
    for n in [4,8,12,16]:
        solve_chain(n)
    dictionary()

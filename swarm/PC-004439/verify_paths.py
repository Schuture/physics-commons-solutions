#!/usr/bin/env python3
"""Checks of the path derivatives, coefficient counts and two interpolation scales."""
from math import pi,log,exp
from itertools import product,combinations
import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad
from scipy.optimize import linear_sum_assignment
from verify_hierarchy import unitary,eigen,gap,tensor,configs
rng=np.random.default_rng(443957)

def edge(z,Q):
    """Left and right derivatives and the mixed derivative, also for complex parameters."""
    s=configs(round(np.log2(len(z))))
    V=np.linalg.inv(Q)
    L=V@(s[:,0,None]*Q);R=V@(s[:,-1,None]*Q)
    diff=z[:,None]-z[None,:]
    np.fill_diagonal(diff,1.)
    cot=-1j*(z[:,None]+z[None,:])/diff
    np.fill_diagonal(cot,0.)
    return L.diagonal(),R.diagonal(),np.sum(cot*(L*R.T+R*L.T)/2,axis=1)

def reordered(A,z):
    q,V=np.linalg.eig(A)
    k,l=linear_sum_assignment(abs(z[:,None]-q[None,:]))
    return q[l],V[:,l]

def test_paths(groups):
    # Test full radial Taylor coefficients by Cauchy extraction.
    n=sum(groups)
    N=len(groups)
    ends=np.cumsum(groups)
    cuts=ends[:-1]-1
    g=.34
    sizes=[2**m for m in groups]
    labels=np.array(list(product(*[range(d) for d in sizes])))
    for tries in range(50000):
        h=rng.uniform(-1.2,1.2,n)
        J=rng.uniform(.18,.75,n-1).astype(complex);J[cuts]=0
        ys=np.split(h,ends[:-1]);js=np.split(J,cuts)
        data=[eigen(unitary(v,j[-(len(v)-1):] if len(v)>1 else np.array([]),np.full(len(v),g)))
              for v,j in zip(ys,js)]
        z=tensor(x[0] for x in data)
        if gap(z)>.3/len(z): break
    assert gap(z)>.3/len(z)
    V=tensor(x[1] for x in data)
    assert norm((V*z)@V.conj().T-unitary(h,J,np.full(n,g)))<1.e-10
    L,R,C=map(list,zip(*(edge(*x) for x in data)))
    gs=gap(z)
    u=rng.uniform(1.,2.,N-1)
    radius=.14*gs/sum(u)
    d=np.exp(2j*pi*np.arange(36)/36)
    ans=[]
    for w in d:
        J[cuts]=radius*w*u
        q,Q=reordered(unitary(h,J,np.full(n,g)),z)
        assert min(abs(q))>.85 and max(abs(q-z))<.25*gs
        l,r,c=edge(q,Q)
        phi=1j*np.log(q/z)
        ans.append([l,r,c,phi])
    # Each coefficient leading in order k is the path product.
    coeff=np.fft.fft(ans,axis=0)/len(d)
    coeff=coeff[:N]/radius**np.arange(N)[:,None,None]
    err=np.zeros(8)
    def ch(indices,lo,hi): return np.prod([C[j][indices[j]] for j in range(lo,hi)])
    def cost(i,j):return np.prod(u[i:j])
    for a,p in enumerate(labels):
        pred=ch(p,0,N)*cost(0,N-1)
        err[0]=max(err[0],abs(coeff[-1,2,a]-pred)/(1+abs(pred)))
        err[1]=max(err[1],max(abs(coeff[:-1,2,a])))
        for b,q in enumerate(labels):
            diff=np.where(p!=q)[0]
            if len(diff)==0:continue
            i=diff[0];j=diff[-1]
            dl=L[i][p[i]]-L[i][q[i]];dr=R[j][p[j]]-R[j][q[j]]
            diffc=coeff[:,:,a]-coeff[:,:,b]
            pred=dl*ch(p,0,i)*cost(0,i)
            err[2]=max(err[2],abs(diffc[i,0]-pred)/(1+abs(pred)))
            pred=dr*ch(p,j+1,N)*cost(j,N-1)
            err[3]=max(err[3],abs(diffc[N-1-j,1]-pred)/(1+abs(pred)))
            if len(diff)<2:continue
            # Rectangles in arbitrary distinct leaves. Also substitutions on both sides.
            for h0 in range(N):
                if h0 not in diff: continue
                p2=p.copy();q2=q.copy()
                p2[h0]=q[h0];q2[h0]=p[h0]
                c=np.ravel_multi_index(p2,sizes);e=np.ravel_multi_index(q2,sizes)
                ph=coeff[:,3,a]+coeff[:,3,b]-coeff[:,3,c]-coeff[:,3,e]
                steps=min(abs(k-h0) for k in diff if k!=h0)
                pred=0.
                for k in diff:
                    if abs(k-h0)!=steps:continue
                    i0,j0=sorted((k,h0))
                    pred+=(R[i0][p[i0]]-R[i0][q[i0]])*(L[j0][p[j0]]-L[j0][q[j0]])*ch(p,i0+1,j0)*cost(i0,j0)
                err[4]=max(err[4],max(abs(ph[:steps])))
                err[5]=max(err[5],abs(ph[steps]-pred)/(1+abs(pred)))
            for split in range(N-1):
                if i>split or j<=split: continue
                x=np.ravel_multi_index(np.r_[p[:split+1],q[split+1:]],sizes)
                y=np.ravel_multi_index(np.r_[q[:split+1],p[split+1:]],sizes)
                left=max(k for k in diff if k<=split)
                right=min(k for k in diff if k>split)
                ph=coeff[:,3,a]+coeff[:,3,b]-coeff[:,3,x]-coeff[:,3,y]
                pred=(R[left][p[left]]-R[left][q[left]])*(L[right][p[right]]-L[right][q[right]])*ch(p,left+1,right)*cost(left,right)
                steps=right-left
                err[6]=max(err[6],max(abs(ph[:steps])))
                err[7]=max(err[7],abs(ph[steps]-pred)/(1+abs(pred)))
    print("leaves",groups,"radius %.4g, scaled derivative discrepancies"%radius,*(f"{x:.4g}" for x in err))
    assert max(err)<.005

def implicit():
    worst=0.
    # Differentiate the characteristic polynomial at fixed w, including singleton.
    for n in (1,2,3):
        D=2**n
        for it in range(15):
            h=rng.uniform(-1.2,1.2,n)
            J=rng.uniform(-.5,.5,n-1)
            U=unitary(h,J,np.full(n,.24))
            z,V=eigen(U)
            if gap(z)<.018:continue
            s=configs(n)
            P=np.zeros((4,D+1),complex)
            for k in range(D+1):
                for subset in combinations(range(D),k):
                    a=np.array(subset,int)
                    m=(-1)**k*np.linalg.det(U[np.ix_(a,a)])
                    l,r=-1j*sum(s[a,0]),-1j*sum(s[a,-1])
                    P[:,k]+=m*np.array([1.,l,r,l*r])
            v=lambda k:np.polyval(P[k],z)
            deriv=lambda k:np.polyval(np.polyder(P[k]),z)
            A=deriv(0);L=-v(1)/A;R=-v(2)/A
            lr=-(v(3)+deriv(1)*R+deriv(2)*L+np.polyval(np.polyder(P[0],2),z)*L*R)/A
            calc=1j*(lr/z-L*R/z**2)
            real=edge(z,V)[2]
            worst=max(worst,max(abs(calc-real)/(1+abs(real))))
    print("implicit second-derivative error %.4g"%worst)
    assert worst<1.e-5

def scales():
    # Large disk sublevel proof with prescribed Blaschke zeros.
    for H in (16.,40.,100.):
        radius=exp(H/4)
        r0=radius/2
        zeros=np.r_[1.26,1.74,np.array([-.62,.12+1j,6.3,-9.])]
        zeros=np.r_[zeros,np.repeat(1.376,4)]
        def factors(t,rs,z):
            return np.prod(rs*(t[...,None]-z)/(rs**2-np.conj(z)*t[...,None]),axis=-1)
        t=np.linspace(1.,2.,20001)+1.17e-7
        f=factors(t,r0,zeros)
        A=-log(abs(factors(np.array(0.),r0,zeros)))
        z=zeros[abs(zeros)<=5]
        assert len(z)*log(r0/5)<=A
        G=f/factors(t,7,z)
        assert min(np.log(abs(G)))>=-5*A
        ll=np.log(abs(f))
        d=abs(t[:,None]-z).min(axis=1)
        assert np.all(ll>=-5*A+len(z)*np.log(d/9)-1.e-8)
        assert np.all(d[ll < -10*A] <=9*exp(-5*A/len(z)))
        print("disk H %.3g, zero count ratio %.6f, Harnack ratio %.6f"%(H,len(z)*log(r0/5)/A,-min(np.log(abs(G)))/A))
    # Exact expression for expected internal height divided by cut height on one side.
    for a in (1.05,1.35,2.):
        vals=[]
        for t in [10.,60.,250.]:
            l=t**a
            def integ(y):
                u=t-y*t**(1-a)
                return (exp(u**a-l)-exp(-l))*exp(t-u)/(1-exp(-l))
            a1=quad(integ,0,min(120.,l),epsabs=1.e-9)[0]
            vals.append(a1)
            # Check elementary split bound without huge exponentials.
            assert a1 <= t**(a-1)*t/2*exp(t+(t/2.)**a-l)+1/(a/2.**(a-1)-t**(1-a))+1.e-6
            r=(1+a)*.5
            assert 1<r<a and r/a<1
        print("a %.2f scaled truncated expectation"%a,*(f"{x:.6g}" for x in vals))
    for n in (6,12):
        points=np.ones(n)*1.5
        yy=rng.uniform(.5,2.,n)
        alpha=np.prod(yy[:n//2]);beta=-alpha
        f=lambda z:alpha*z+beta
        a=np.linspace(.5,2,10001)
        width=(np.abs(f(a))<abs(alpha)*.01).sum()*(1.5/10000)
        assert width<.0202
        print("two tied paths",n,"near-cancellation length %.6f"%width)
if __name__=="__main__":
    for l in ([1,1],[1,2],[2,2],[1,2,1],[2,1,1],[1,1,1,1],[1,1,1,2]):
        test_paths(l)
    implicit()
    scales()

def joined():
    # Compute cleared endpoint tests for a multi-root cluster, including their
    # first nonzero Taylor coefficients after taking product over the cluster.
    # A cluster containing only two of the four product levels uses the same
    # implicit derivatives, computed here by differentiating its listed roots.
    h=np.array([.51, .41]); g=np.array([.36,.36])
    A,B=[eigen(unitary(np.array([x]),[],g[:1])) for x in h]
    z=tensor([A[0],B[0]])
    a,b=map(edge,[A[0],B[0]],[A[1],B[1]])
    # choose levels with same left sign
    sub=np.array([0,1])
    def test(s):
        y,Q=reordered(unitary(h,[s],g),z)
        l,r,c=edge(y,Q)
        # P is the local cluster polynomial
        v=y[sub];L=l[sub];R=r[sub];chi=c[sub]
        y1,y2=-1j*L*v,-1j*R*v
        y12=(-1j*chi-L*R)*v
        w=v-v[::-1]
        u1,u2=-y1*w,-y2*w
        uw1,uw2=-sum(y1),-sum(y2)
        u12=-y12*w+y1*y2[::-1]+y2*y1[::-1]
        # z'=-P_1/P_z, etc. denominators z P_z and z² P_z³
        D1=v*w
        D12=v*v*w**3
        numerator=1j*(-v*(u12*w**2-uw1*u2*w-uw2*u1*w+2*u1*u2)-w*u1*u2)
        assert norm(numerator-D12*chi)<1.e-11
        pair=-1j*u1[0]*D1[1]+1j*u1[1]*D1[0]
        assert abs(pair-(L[0]-L[1])*np.prod(D1))<1.e-12
        return np.array([np.prod(numerator),pair**2])
    c0=a[2][0]*b[2]
    v=z[sub]
    w=v-v[::-1]
    leading=np.array([np.prod(c0*v*v*w**3),(a[2][0]*(b[0][0]-b[0][1])*np.prod(v*w))**2])
    r=.02*gap(z)
    val=[test(s) for s in r*np.exp(2j*pi*np.arange(24)/24)]
    f=np.fft.fft(val,axis=0)/len(val)
    error=np.max(abs(1-f[2]/r**2/leading))
    assert error<1.e-6 and np.max(abs(f[:2]))<1.e-10
    print("two-root cleared Taylor relative discrepancy %.4g"%error)
    # Disjoint-interval expenses in log units
    ratios=np.zeros(6)
    for _ in range(2000):
        h=rng.uniform(2.,30.)
        k=rng.uniform(1.04,2.)
        theta=(1+1/k)/2
        B=(k*theta-1)/2
        x=2+rng.exponential(12,rng.integers(1,30))
        hi=rng.uniform(.5*h,h,len(x))
        ratios[0]=max(ratios[0],(.5*sum(x))**theta/h**B/sum(np.floor(x)**theta/hi**B))
        ratios[1]=max(ratios[1],h**(k*theta-B)/(h**k)**theta*h**B)
        # radial choice with A containing the effective cluster cost
        n=rng.integers(2,300)
        q=rng.integers(1,80)
        C=rng.uniform(1.,300.)
        ell=rng.integers(1,n)
        expchi=q*(ell*C+3*q*C)
        expd=q**2*(ell*C+2*q*C)
        ratios[2]=max(ratios[2],max(expchi,expd)/(12*n*q**3*C))
        # test disk height vs number of terms for chosen log scales
        t=rng.uniform(10.,100.)
        k1=(k+1)/2
        ratios[3]=max(ratios[3],t**k1*log(t)/(10*t**k/(k-k1)))
        # shift one spin to the other side and measure maximum Schmidt weight
        psi=rng.normal(size=64)+1j*rng.normal(size=64)
        p=[norm(psi.reshape(j,-1),2)**2 for j in (4,8,16)]
        ratios[4]=max(ratios[4],max(p[1]/p[0],p[0]/p[1],p[2]/p[1],p[1]/p[2])/2)
        # separated central groups allowing repeated frequencies across pairs
        d=8
        w=rng.uniform(0.,1.,(4,d));w=w/w.sum()
        shifts=np.exp(2j*pi*rng.uniform(size=d))
        N=117
        vals=np.array([w@shifts**n for n in range(N)])
        sep=gap(shifts)
        ratios[5]=max(ratios[5],np.mean(abs(vals.sum(axis=1))**2)/
                       (4*sum((t@t+2*sum(t)**2/(N*sep)) for t in w)))
    print("disjoint budgets, cleared tests, recursion, Schmidt shift and grouped sum",ratios)
    assert max(ratios)<1.000001

if __name__=="__main__":
    joined()

def fourlabel():
    # Compare the whole gradient on every nontrivial balanced quadruple to
    # the leading vector at zero. With all one-site marginals zero there are
    # two colors of changed leaves. Shortest unlike paths share no edge.
    from itertools import combinations_with_replacement
    for n in range(2,5):
        h=np.array([.58,-.23,1.,1.33])[:n]
        g=np.full(n,.37)
        data=[eigen(unitary([v],[],[g[0]])) for v in h]
        z=tensor(p[0] for p in data)
        a,b,c=map(list,zip(*(edge(*p) for p in data)))
        u=rng.uniform(.8,1.5,n-1)
        r=.13*gap(z)/sum(u)
        v=configs(n)
        labels=((1-v)/2).astype(int)
        M=np.c_[v,v[:,:-1]*v[:,1:]]
        def grad(x):
            y,Q=reordered(unitary(h,u*x,g),z)
            return (np.linalg.inv(Q).T*Q).T@M
        values=[grad(x) for x in r*np.exp(2j*pi*np.arange(40)/40)]
        K=np.fft.fft(values,axis=0)[:n]/40/r**np.arange(n)[:,None,None]
        W=np.zeros(6)
        count=ties=0
        for ((i,j),(k,l)) in combinations(combinations_with_replacement(range(2**n),2),2):
            s,t,p,q=map(lambda i:labels[i],[i,j,k,l])
            F=K[:,i]+K[:,j]-K[:,k]-K[:,l]
            d=s+t-p-q
            if np.any(d):
                pred=np.array([d[x]*(a[x][1]-a[x][0]) for x in range(n)])
                W[0]=max(W[0],max(abs(F[0,:n]-pred)))
                continue
            count+=1
            red=np.where(p!=s)[0]
            blue=np.where(q!=s)[0]
            assert len(red)*len(blue)>0 and not set(red)&set(blue)
            m=min(abs(x-y) for x in red for y in blue)
            paths=[tuple(sorted([x,y])) for x in red for y in blue if abs(x-y)==m]
            ties+=len(paths)>1
            idx=set()
            pred=np.zeros(n-1,complex)
            for x,y in paths:
                assert not idx & set(range(x,y))
                idx.update(range(x,y))
                D=(b[x][s[x]]-b[x][t[x]])*(a[y][s[y]]-a[y][t[y]])
                D*=np.prod([c[j][s[j]] for j in range(x+1,y)])
                pred[x:y]=D*np.prod(u[x:y])/u[x:y]
            W[1]=max(W[1],np.max(abs(F[:m,:n])))
            if m>1:W[2]=max(W[2],np.max(abs(F[:m-1,n:])))
            W[3]=max(W[3],np.max(abs(F[m-1,n:]-pred))/(1+norm(pred)))
            lead=sum(pred**2)
            assert abs(lead)>0
            W[4]=max(W[4],max(abs(pred)**2)/abs(lead))
            W[5]=max(W[5],abs(sum(F[m-1]**2)-lead)/(1+abs(lead)))
        print("four labels n",n,"rectangles",count,"ties",ties,"gradient checks",W)
        assert max(W[:4])<1.e-4 and W[4]<1.000001 and W[5]<1.e-4
    # Crossing count of products by a physical join angle on a short chain.
    n=2
    v=configs(n)
    angles=np.linspace(0,2*pi,2000,endpoint=False)
    target=np.exp(.22j)
    integrals=np.zeros(3)
    for a in angles:
        z,Q=eigen(unitary([.35,.61],[a],[.24,.24]))
        r=abs(Q.T)**2@(v[:,0]*v[:,1])
        pairs=np.array(list(product(range(2**n),repeat=2)))
        P=z[pairs].prod(axis=1)
        R=r[pairs].sum(axis=1)
        for i,h in enumerate((.16,.05,.015)):
            integrals[i]+=np.sum(abs(R[:,None]-R)*(abs(P[:,None]-P*target)<h))/len(angles)/h
    print("four-label coarea integrals divided by chord widths",integrals)
    assert max(integrals)<16**4*8
if __name__=="__main__":fourlabel()

"""Diagnostics for the Fourier mass criterion, including shifted strips.
The inequalities in the proof do not rely on floating-point output.
"""
import math
import numpy as np
import scipy.linalg as la
from strip_assembly import test,equal,F,stats,random_hermitian

rng=np.random.default_rng(1027088)
def basis(e,te):
    if not te:return np.ones((len(e),1))
    e=e/np.linalg.norm(e,axis=1)[:,None]
    return np.where(e[:,1:]>=0,1,-1)*e

def rank():
    count=0
    for j in range(800):
        n=int(rng.integers(8,45))
        t=10**rng.uniform(-6,-.1)
        d=rng.normal(size=n)*t*2
        d[::6]=1.
        # Introduce some perturbations large compared to t.
        B=random_hermitian(n)*t*.15
        b=rng.normal(size=n)+1j*rng.normal(size=n)
        if j%2==0:B+=t*.8*np.outer(b,b.conj())
        D=t+abs(d)
        K=B/np.sqrt(np.outer(D,D))
        g,Z=la.eigh(K)
        u,X=la.eigh(np.diag(d)+B)
        bad=Z[:,abs(g)>1/8]
        P=X[:,abs(u)<4*t]
        A=bad.conj().T@(np.sqrt(D)[:,None]*P)
        Y=P@la.null_space(A)
        test('residual rank after two exclusions',np.sum(abs(d)<t),Y.shape[1]+2*len(bad.T))
        if Y.shape[1]:
            count+=1
            test('weighted thin subspace',la.norm(np.sqrt(D)[:,None]*Y,2),6*math.sqrt(t))
            test('thin projection domination',np.max(la.eigvalsh(Y@Y.conj().T-36*t*np.diag(1/D))),0.)
    print('Nonempty restricted subspaces',count)

def paired():
    # Physical maps with a shifted transverse interval for each sign.
    for center in [0.,.034,.20,-.21]:
        for te in [False,True]:
            e=.007
            width=.053
            n=48
            p=rng.uniform(-.9,.9,n)
            s=np.tile([-1,1],n//2)
            p[:24]=s[:24]*center+width*rng.uniform(-.98,.98,24)
            z=rng.uniform(-1.6,1.6,n)
            d=np.sqrt(1-p*p)
            z[:24]=s[:24]*d[:24]+e*rng.normal(size=24)
            G=1/np.sqrt(2*d)
            V=random_hermitian(n)
            H0=np.diag(p*p+z*z-1)
            pp=np.flatnonzero(abs(p-center)<=width)
            pm=np.flatnonzero(abs(p+center)<=width)
            I=np.r_[pp,pm]
            sg=np.r_[np.ones(len(pp)),-np.ones(len(pm))]
            S=np.eye(n)[:,I]*G[I]
            Xi=(sg*z[I]>=0)
            J=S*Xi
            O=(np.eye(n)[:,I]/G[I])*Xi
            A=sg*z[I]-d[I]
            L=np.diag(A)-e*S.T@V@S
            active=abs(p*np.where(z>=0,1,-1)-center)<=width
            Pa=np.diag(active*1.)
            equal('paired output projection',O@S.T,Pa)
            equal('paired energy identity',Pa@(H0-e*V)@J,
                  O@L+J*(A*A)+e*Pa@V@(S-J))
            val,Y=la.eigh(L)
            t=e*.14
            Y=Y[:,abs(val)<4*t]
            if Y.shape[1]:
                test('paired synthesis',.5,np.min(la.svdvals(J@Y)))
            # Actual and ideal C, latter maps to all vector components.
            R=basis(np.column_stack((p,z)),te)
            root=np.sqrt(F(np.diag(H0),2*e))
            for indices,sign in [(pp,1),(pm,-1)]:
                Ls=np.diag(sign*z[indices]-d[indices])-e*(G[indices,None]*V[np.ix_(indices,indices)]*G[indices])
                lam,X=la.eigh(Ls)
                X=X[:,abs(lam)<=e]
                if not X.shape[1]:continue
                wave=np.eye(n)[:,indices]*G[indices]
                wa=wave*(sign*z[indices]>=0)
                C=root[:,None]*((V*(R@R.T)-Pa@V)@wa)
                R0=basis(np.column_stack((p,sign*d)),te)
                def aux(Z):
                    R2=basis(np.column_stack((p,Z)),te)
                    act=abs(p*np.where(Z>=0,1,-1)-center)<=width
                    f=np.sqrt(F(p*p+Z*Z-1,2*e))
                    out=f[:,None,None]*((V@wave)[:,None,:]*(R0[indices].T[None,:,:]-
                               (act[:,None]*R2)[:,:,None]))
                    return out,f
                H,f=aux(z)
                Hs,fs=aux(z+e*rng.uniform(-1,1))
                phi=f/fs
                test('translated free weight',np.max(phi),4)
                test('ideal map translation',la.norm((H-phi[:,None,None]*Hs).reshape(-1,len(indices)),2),100*e)
                test('ideal map approximation',la.norm((C-np.einsum('ijk,ij->ik',H,R))@X,2),50*e)
    print('Shifted strips and signed maps passed.')

def geometry():
    for t in range(8):
        n=25000
        center=rng.uniform(-.25,.25,n)
        h=10**rng.uniform(-5,-2,n)
        p=center+h*rng.uniform(-2,2,n)
        z=np.sqrt(1-p**2)
        angle=np.arctan2(p,z)
        k=angle+rng.choice([-1,1],n)*10**rng.uniform(-10,.5,n)
        sig=rng.choice([-1,1],n)
        sgn=rng.choice([-1,1],n)
        a,b=10**rng.uniform(-10,-.3,(2,n))
        p,z=sig*p*(1+a),sig*z*(1+a)
        P,Z=sgn*np.sin(k)*(1+b),sgn*np.cos(k)*(1+b)
        det=abs(p*Z-P*z)
        cost=abs(p*p+z*z-1)+abs(P*P+Z*Z-1)+det
        x=abs(np.sign(z)*p-center)
        y=abs(np.sign(Z)*P-center)
        hit=np.maximum(0,2-np.maximum(1,x/h))
        stay=np.maximum(0,2-np.maximum.reduce([np.ones(n),x/h,y/h]))
        cos=np.sign(z*Z)*(p*P+z*Z)/((1+a)*(1+b))
        for lhs in [hit-stay+stay*(1-cos)**2,hit-stay+stay*2*(1-cos)]:
            test('paired discrepancy per transfer',np.max(lhs*h/cost),128)
        # Ideal input may correct for a small radial error.
        c0=np.sign(Z)*(sig*p*P+np.sqrt(1-p*p)*Z)/(1+b)
        test('ideal discrepancy per transfer',np.max((hit-stay+stay*2*(1-c0))*h/cost),128)
    # Detuning and time integration at nonzero centers.
    n=20000
    a=rng.uniform(-.25,.25,n)
    r=10**rng.uniform(-6,-2,n)
    p=-a+2*r*rng.uniform(-1,1,n)
    y=a+2*r*rng.uniform(-1,1,n)
    v0=2*np.sqrt(1-((y-p)/2)**2)
    d=np.sqrt(1-p*p)+np.sqrt(1-y*y)
    test('quadratic detuning remainder',np.max(abs(v0-d)/(abs(p+y)**2+1.e-13)),2.)
    for i in range(100):
        n=12
        e=.015
        A=np.diag(rng.uniform(.15,.4,n))
        B=np.diag(rng.uniform(-.5,-.2,n))
        H1=A+e*random_hermitian(n)
        H2=B+e*random_hermitian(n)
        X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        Q=X/(np.diag(A)[:,None]-np.diag(B))
        def integral(M,T):
            a,P=la.eigh(H1)
            b,U=la.eigh(H2)
            w=1j*(a[:,None]-b)
            return P@((P.conj().T@M@U)*np.expm1(T*w)/w)@U.conj().T
        T=10**rng.uniform(-2,3)
        Y=integral(X,T)
        rhs=(la.expm(1j*T*H1)@Q@la.expm(-1j*T*H2)-Q)/1j-integral((H1-A)@Q-Q@(H2-B),T)
        equal('integration by parts in time',Y,rhs)
        test('time endpoint norm',la.norm(Y),(2+2*e*T)*la.norm(Q))
    print('Transfer geometry and detuned estimates passed.')


def shifts():
    # Integrate spectral projections under translation. Verify the
    # inequality in matrix order for the average over the short shift.
    for n in [8,15,25]:
        for rep in range(20):
            e=10**rng.uniform(-4,-1)
            a=e*10**rng.uniform(-2,0)
            B=random_hermitian(n)*e*2.25
            g,Q=la.eigh(B)
            mass=np.maximum(0,np.minimum(e,g+a)-np.maximum(-e,g-a))/(2*e)
            J=(Q*mass)@Q.conj().T
            broad=(Q*(abs(g)<=2*e))@Q.conj().T
            test('translated narrow projection',np.max(la.eigvalsh(J-(a/e)*broad)),0)
            # The full weighted sum with a numerical family of q's.
            x=rng.normal(size=n)+1j*rng.normal(size=n)
            test('short axial average',float(np.vdot(x,J@x).real),float(np.vdot(x,broad@x).real*a/e))
    # A finite support check on the boundary probabilities with strip centers.
    for n in [5,21,100]:
        r=1/(20*n)
        centers=np.arange(n)*6*r-.16
        samples=np.linspace(-.22,.23,1001)
        for u in [r/12,r/4,1.3*r]:
            prob=np.maximum(0,np.minimum(2*r,abs(samples[:,None]-centers)+u)-
                             np.maximum(r,abs(samples[:,None]-centers)-u)).sum(1)/r
            test('sum of boundary probabilities',max(prob),8*u/r)
            for g in [r/3,r/5,1.e-4*r]:
                test('grid log bound',math.sqrt((4*math.log2(1/g)+1)*g),3.)
    print('Integrated single-sign projection tests passed.')

def sums():
    # Vary the final length and set R=phi*sqrt(T). Check all shorter
    # subdivisions with one extension scale h fixed throughout.
    for m in range(1,130):
        T=2.**m
        for j in range(1,m//2+1):
            R=2.**j
            phi=R/math.sqrt(T)
            h=phi*2**-24/math.sqrt(R)
            z=T*2.**(-np.arange(300))
            err=z**.75+np.sqrt(z/h)+h*z
            main=np.minimum(z*math.sqrt(phi),np.sqrt(z/h))
            total=np.sum(T*err*main/z)/T**1.5
            test('adaptive angular time sum',total,2**36*R**(-.25))
            test('adaptive leading square root',np.minimum(T*math.sqrt(phi),math.sqrt(T/h))/T**.75,2**12*R**(-.25))
            r=T**(-1/8)
            if phi<=8*r:
                test('long-time log absorbed',h*(1+m),16*r)
    for e0 in [5,30,100,200]:
        e=2.**(-e0)
        T=e**(-4/3)
        for i in range(e0+1):
            u=2.**i
            D=e*u
            R=2.**np.arange(0,120)
            small=R<=math.sqrt(u)/32
            if np.any(small):
                test('short angular range',max(R[small]**2/T),D/1024)
            cost=np.where(small,(e+1/T)/D*np.sqrt(R),R**(-.25))
            test('combined detuning decay',sum(cost),64*u**(-.125))
    for n in [3,8,40]:
        # Cauchy-Schwarz in the radial bands and the disjoint centers.
        x=rng.random((n,120))
        x/=la.norm(x)
        c=rng.random((n,120))
        c/=np.linalg.norm(c,axis=0)
        z=2.**(-np.arange(120)/8)
        mu=(x*x@z)
        test('radial weight summation',max(x@z/np.sqrt(mu)),5)
        test('summed trace over centers',la.norm((x*c@z)/np.sqrt(mu)),32)
        r=np.min(mu+np.sqrt(mu))
        test('reciprocal estimate',n*r*r/sum(r*r/mu),sum(mu))
        # A nonconstant allocation of the errors, normalized to unit norm.
        w=rng.random(n)
        w/=la.norm(w)
        r=min(mu+w*np.sqrt(mu))
        test('rank cost implies reciprocal estimate',np.sum(r*r/mu),4)
        test('Cauchy on arc test functions',np.sum(w*r)**2,np.sum(w*w*mu)*np.sum(r*r/mu))
    for omega in [1.,.1,1.e-9]:
        m=200*(1000-math.log2(omega))
        # log comparisons at the imposed contrast threshold.
        test('absorbing synthesis error',80+math.log2(m+1)-m/12-2*math.log2(omega),-5.)
        test('absorbing large windows',200+3*math.log2(m+1)-m/24-math.log2(omega),-5.)
    print('Angular sums and final exponents passed.')

if __name__=='__main__':
    rank()
    paired()
    geometry()
    shifts()
    sums()
    for k,(n,y) in sorted(stats.items()):
        print('%-39s %7d tests, maximum ratio %.6g'%(k,n,y))
    print('PASS')


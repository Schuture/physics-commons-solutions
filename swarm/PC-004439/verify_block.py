#!/usr/bin/env python3
"""Tests for a single uneliminated interval and the exterior normal form.
All arithmetic here is numerical. No empirical tail assumption is used."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from scipy.linalg import expm, schur, block_diag
from numpy.linalg import norm, eigvals
from verify_kam import configs, herm_log
from math import pi, log, sqrt
import itertools

seed=443904
rng=np.random.default_rng(seed)
print("seed",seed)


def rand(d):
    a=rng.standard_normal((d,d))+1j*rng.standard_normal((d,d))
    return (a+a.conj().T)/2


def cut(x,eta):
    t=(2*np.sin(x/2)/eta)**2
    w=np.maximum(0.,1.-t)
    q=np.where(t<1,sum(w**p for p in range(7)),1./np.maximum(1.,t))
    return -np.expm1(1j*x)*q/eta**2


def multiplier(a,b,v,eta):
    # Coordinates E_xy in eigenbases of a,b.
    s,u=schur(a,output="complex")
    t,q=schur(b,output="complex")
    phases=np.angle(t.diagonal())[None,:]-np.angle(s.diagonal())[:,None]
    return u@(cut(phases,eta)*(u.conj().T@v@q))@q.conj().T


def check_fourier():
    # Polynomial degree 6 cutoff, six matching derivatives.
    n=8192
    grid=2*pi*np.arange(n)/n
    N=np.fft.fftfreq(n,1./n)
    for eta in (.8,.35,.15,.08):
        hat=np.fft.ifft(cut(grid,eta))
        assert np.max(np.abs(hat.imag))<1.e-11
        mask=np.abs(N)<=1024
        weights=[eta**(k+1)*np.sum(abs(hat[mask])*np.maximum(1.,abs(N[mask]))**k)
                 for k in range(5)]
        print("eta",eta,"scaled truncated Fourier moments",np.round(weights,5))
        # A trial cap 500 on the fourth moment was false. Only a uniform O(1) is needed.
        assert max(weights)<1000.
    d=3
    a,b=expm(1j*rand(d)),expm(1j*rand(d))
    v=rand(d)
    eta=.3
    hat=np.fft.ifft(cut(grid,eta))
    y=multiplier(a,b,v,eta)
    z=hat[0]*v
    x,w=v.copy(),v.copy()
    for i in range(1,600):
        x=a@x@b.conj().T
        w=a.conj().T@w@b
        z+=hat[i]*x+hat[-i]*w
    e=norm(y-z,2)
    print("Schur vs Fourier multiplier error %.4g" % e)
    assert e<1.e-7


def check_anchor():
    # When the exterior flip misses the marked sites, the common block
    # conjugation must disappear on scalar inputs. The only correction
    # involves a difference from a marked term reaching that flip.
    worst=[0.,0.,0.]
    d=4
    I=np.eye(d)
    for _ in range(60):
        C=expm(1j*rand(d))
        y=rand(d)*.05
        D=rand(d)*.003
        phase=rng.uniform(-.96,.96)
        eta=.15
        B=expm(-1j*y)@C
        def f(p):
            A=np.exp(-1j*phase)*expm(-1j*(y+p*D))@C
            return multiplier(A,B,I,eta)
        base=cut(np.array(phase),eta)*I
        e=norm(f(0)-base,2)
        assert e<1.e-9
        # Integral in the amplitude of the bridge. Endpoints have no
        # contribution if the marked matrices coincide.
        u,w=np.polynomial.legendre.leggauss(20)
        eps=1.e-4
        rhs=sum((f((z+1)/2+eps)-f((z+1)/2-eps))/(2*eps)*q/2 for z,q in zip(u,w))
        inc=f(1)-base
        err=norm(rhs-inc,2)
        ratio=norm(inc,2)*eta**2/norm(D,2)
        worst=np.maximum(worst,[e,err,ratio])
    print("common rotation, bridge derivative integral errors, scaled increment",worst)
    assert worst[1]<1.e-6 and worst[2]<200

    # Commutation and extension conditions on the compressed line.
    n=8
    count=0
    for m in range(n-1):
        marked={m,m+1}
        ints=[set(range(a,b+1)) for a in range(n) for b in range(a,n)]
        for J in ints:
            if not J&marked:
                continue
            for I in ints:
                if I&marked or min(abs(i-j) for i in I for j in J)<=1:
                    K=I|J
                    assert len(K)==max(K)-min(K)+1 and K&marked
                    for T in ints:
                        if T&marked:
                            assert min(abs(i-j) for i in K for j in T)<=1
                            assert len(K|T)-len(K)<=len(T)
                            count+=1
    print("checked marked extensions",count)


def check_matrix_step():
    n=3
    d=2
    N=(2**n)*d
    z=configs(n)
    Q=[np.arange(k*d,(k+1)*d) for k in range(2**n)]
    C=np.array([expm(-1j*(rand(d)+np.diag([s[0]+s[1],0.]))) for s in z])
    R=block_diag(*C)
    v=rand(N)*.0001
    p=block_diag(*(v[np.ix_(i,i)] for i in Q))
    y=np.zeros_like(v)
    eta=1.e-6
    for i,I in enumerate(Q):
        for j,J in enumerate(Q):
            if i!=j:
                y[np.ix_(I,J)]=multiplier(C[i],C[j],v[np.ix_(I,J)],eta)
    herm=norm(y-y.conj().T,2)
    solve=norm(y-R@y@R.conj().T-v+p,2)
    rot=expm(1j*y)
    vn=herm_log(rot@expm(-1j*v)@expm(-1j*(y-v+p))@expm(1j*p))
    wn=herm_log(expm(-1j*p))
    new=expm(-1j*vn)@expm(-1j*wn)@R
    err=norm(rot@expm(-1j*v)@R@rot.conj().T-new,2)
    ratio=norm(vn,2)/((norm(v,2)+norm(y,2))*norm(v,2))
    print("matrix step Hermiticity, solve, update errors, nonlinear ratio",
          " ".join("%.3g"%q for q in (herm,solve,err,ratio)))
    assert max(herm,solve,err)<1.e-10 and ratio<10
    # The diagonal correction log should be Lipschitz on the small ball.
    worst=0.
    for _ in range(20):
        W=rand(d)*.002
        B=rand(d)*.0001
        corrected=herm_log(expm(-1j*B)@expm(-1j*W))
        worst=max(worst,norm(corrected-W,2)/norm(B,2))
    print("diagonal product-log ratio %.6f"%worst)
    assert worst<2.


def check_lifts():
    from scipy.optimize import linear_sum_assignment
    # Two families with diagonal and noncommuting corrections.
    grid=np.linspace(-pi,pi,2001)
    d=5
    paths=[]
    for i in range(2):
        H=rand(d)
        H*=.2/norm(H,2)
        B=expm(1j*rand(d))
        prev=None
        motion=[]
        for t in grid:
            z=eigvals(expm(-1j*np.sin(t)*H)@B)
            if prev is not None:
                a,b=linear_sum_assignment(np.abs(prev[:,None]-z[None,:]))
                z=z[b]
            prev=z
            motion.append(np.angle(z))
        paths.append(np.unwrap(np.array(motion),axis=0))
    rate=max(np.abs(np.diff(p,axis=0)/(grid[1]-grid[0])).max() for p in paths)
    gap=2*grid[:,None,None]+paths[0][:,:,None]-paths[1][:,None,:]
    deriv=np.abs(np.diff(gap,axis=0)/(grid[1]-grid[0])).min()
    event=np.mean(np.abs(1-np.exp(1j*gap))<.03,axis=0).max()
    print("max lifted speed %.6f, min total %.6f, max event fraction %.5f"%
          (rate,deriv,event))
    assert rate<.2001 and deriv>1.5 and event<.05


def check_numbers():
    a=1/500
    ell=1/80
    d0,d1=.46,.62
    lam=50.
    loss0=3*a*lam/log(2.)
    loss1=4*a*log(8.)/log(2.)
    q0=1.5*log(2.)+np.log1p(np.exp(-lam))-lam
    q1=2**2*(1+8)/8**2
    assert loss0<.48<1-a-d0 and loss1<.2<1-a-d1
    assert q0<0 and q1<1
    eta=.05
    trigger=d0-a-ell*log(4.)
    vec=1-2*a-d1-eta
    result=[
        ("trigger",trigger),("long",d0-a-ell*q0),
        ("conditional and joint",trigger+d1-a-ell*log(4.)),
        ("internal gap",1+eta-a-ell*log(4.)),
        ("no trigger",2*(1-a-d0)),
        ("basis squared",trigger+2*vec),
        ("cross term",.5*(1+trigger)+vec),
        ("line displacement",1+vec)]
    print("budget margins",np.round([.48-loss0,1-a-d0-.48,.2-loss1,1-a-d1-.2],7))
    for name,x in result:
        print("%-25s %.8f"%(name,x))
    assert all(y>1.02 for _,y in result[1:])


if __name__=='__main__':
    check_fourier()
    check_anchor()
    check_matrix_step()
    check_lifts()
    check_numbers()

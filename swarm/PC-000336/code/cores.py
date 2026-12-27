#!/usr/bin/env python3
"""Small-case diagnostics for the populated packing construction.
Bounds in the proof use the actual 3D continuum. None of the tests is a
substitute for those bounds. NumPy and SciPy, one BLAS thread recommended.
"""
import math, itertools
import numpy as np
from scipy.linalg import norm, eigh, eigvalsh, svdvals, null_space
from fractions import Fraction as Q

def scales():
    # n=log2 U. Compare in logarithms to avoid huge exponents.
    for n in (10000,20000,10**5,10**8):
        ld=26+.515*n
        la=100+10*math.log2(n)+ld
        assert la+1<.56*n and ld<.53*n
        # d*A, d*omega, log of exceptional costs
        a=(2**100*n**10);o=a/2**14
        assert math.log2(o)<.2*n
        assert 1.e6*n<o/2**28
        assert o/512>63*(a+1)/2**32
        # 1/3 slack from rate recurrence
        m=2.**-32
        for j in range(2,602):
            m=m*(1-1/(j+1)**2-2/(16*2**j))-1.e5*(n*math.log(2)+j)/(16*a*2.**j)
            assert m>=2.**-33
            l=16*2**j
            for R in (l,l+1,2*l-1):
                # integer far edge choices
                for dist in ((9*R+9)//10,R):
                    g=(dist+(j+1)**2-1)//(j+1)**2
                    r=(dist-g)//2
                    assert .38*R<=r<l and r>=16
                    assert 2*r<=dist-1 and (2*r+2)*(j+1)**2>=dist*((j+1)**2-1)
                    assert r<=g*(j+1)**2
                    assert (5/4)*(math.log2(g)+324*n)>math.log2(R)+10
                    assert 10**6*(n+j)<a*R/2**50
                    assert 4000*n+30*(n+j+7)<1.e5*(n*math.log(2)+j)
        # boundary codimension relative to thin-shell volume
        Kcoef=10**5
        rank=1000*6*(1+6*Kcoef*n*n)**3*n*300**2*2*n/a
        assert rank<1/n**2
        contraction=600/(Kcoef*n*n)
        assert (n*math.log2(contraction)<-n-40-4*math.log2(n))
        assert (1/(2*n*2**30)>2**-100/n**3)
        # test of nominal -> corrected -> filtered errors, relative to widths
        assert 1.e7*n**3/a <1/n**4
        assert 2000/(n*n)<1/n
        assert 900*2**(-.1*n)<1/n**2
        # spectral width shell thickening and removal
        D=1.e-32; z=D+1/n
        d1=(1-2**-10)**3
        assert d1>.997
        low=(1-1/n)*(1-2**-10-3/n)**3*(1-2/n)*(1-10*z)/(1+2*D)
        high=(d1+1/n**2)*(1+20*z+1/n**2)*(1+2*D)*(1+2/n**3)+2/n**2
        assert d1-30*z<low and d1+30*z>high
        assert d1-50*.000101>.99
        assert (1+3*z)/(1-13*z)<1+20*z
        assert (1-2**-10-6/n)**2*(1-2**-10-6/n-1/400)>.992
        # Volume and Jacobian obstruction even with random core offsets.
        epsilon=1.0e-6
        assert ((1+epsilon)/(1-epsilon))**3<1+7.e-6
        assert 2.e-5+2*10.5*7.e-6<.0003<(1-(1-2**-10+1/n**2)**3)/9
        assert 2.**(max(-200,-.18*n))*4000 <1.e-12
        assert 2**100*n**9>=1.e40
        print('n, log2(A-1), m_inf/d test, rank ratio, count enclosure test',
              n,'%.4f'%la,'%.6g'%m,'%.5g'%rank,'%.6f'%low,'%.6f'%high)

def pulse():
    # Derivatives of the actual squared-cosine pulse profile,
    # direct curl polarization and flux test for a varying e.
    p=256
    x=(np.arange(p)+.5)*2/p-1
    a=(2/np.sqrt(3))*np.cos(np.pi*x/2)**2
    da=-(np.pi/np.sqrt(3))*np.sin(np.pi*x)
    d2a=-(np.pi**2/np.sqrt(3))*np.cos(np.pi*x)
    assert abs(np.mean(a*a)*2-1)<1.e-12
    assert abs(np.mean(da*da)*2-np.pi**2/3)<1.e-12
    assert abs(np.mean(d2a*d2a)*2-np.pi**4/3)<1.e-11
    rng=np.random.default_rng(337)
    worst=0
    for _ in range(120):
        D=.05*rng.random()
        c=1+rng.random()*D;n=np.sqrt(c);e=1+D*rng.random()
        H=np.array([0,0,1.])/np.sqrt(2)
        E=np.array([0,1.,0])/np.sqrt(2*c)
        k=np.array([-n,0,0])
        assert norm(-np.cross(k,E)-H)<1.e-14
        assert norm(np.cross(k,H)-c*E)<1.e-14
        fw=10**rng.uniform(0,5)
        # tensor product derivative costs exactly computable as independent
        # squared norms on each axis, cross integrals vanish
        grad=np.eye(3)/(2*np.sqrt(3)*fw)
        err=(norm(np.cross(grad,E))**2+norm(np.cross(grad,H))**2/e+
             (c/e-1)**2*e*norm(E)**2)**.5
        worst=max(worst,err/(2/fw+3*D))
    assert worst<1
    print('pulse flux preparation worst error ratio',worst)

def barrier():
    # A short periodic chain with a real gap and locally lowered wells.
    # Direct check of the two cutoffs and the central resolvent comparison.
    p=11;A=17;L=p*A;x=np.arange(-L//2+1,L//2+1)
    norm2=lambda a:norm(a,2)
    J=np.eye(L);S=np.roll(J,1,axis=0)
    T=4*J-S-S.T
    u=np.clip(11-abs(x),0,1)
    b=np.clip(2.5-abs(abs(x)-10.5),0,1)
    # receivers in central cell, remote sources
    P=abs(x)<=8;Y=abs(x)>=26
    i0=(x+8)//A
    v=(abs(x-A*i0)<=4).astype(float)
    rng=np.random.default_rng(884)
    err=ratio=0.
    B=T*b[None,:]-T*b[:,None]
    C=T*u[None,:]-T*u[:,None]
    assert norm(b*v)==0 and norm(b[Y])+norm(u[Y])==0
    assert norm(C*(1-b)[None,:])==0
    Gi=np.linalg.inv(T)
    for j in range(11):
        G=np.linalg.inv(T-np.diag(v*(3+rng.random(p)[i0+p//2])))
        R=G[:,Y]
        a=b[:,None]*R
        e=Gi@B@R
        assert norm(a-e)<1.e-10
        Z=G[P]@C@Gi@B@R
        err=max(err,norm(Z-R[P]))
        ratio=max(ratio,norm2(Z)/(norm2(G)**2*norm2(C@Gi@B)))
        assert norm2(Z)<=norm2(G)**2*norm2(C@Gi@B)+1.e-10
    assert err<1.e-10
    print('two cuts, largest residual and bound ratio',err,ratio)

def local():
    # Local high-mode estimate with an actual first-order Maxwell symbol
    # on a small 3D torus. Discrete spectral derivatives period 1.
    z=5;t=3.;rng=np.random.default_rng(443)
    e=1+.05*rng.random((z,z,z,1))
    k=np.array(np.meshgrid(*(np.fft.fftfreq(z,d=1/z),)*3,indexing='ij'))
    k=np.moveaxis(k,0,-1);K=np.linalg.norm(k,axis=-1,keepdims=True)
    ft=lambda s:np.fft.fftn(s,axes=(0,1,2),norm='ortho')
    inv=lambda s:np.fft.ifftn(s,axes=(0,1,2),norm='ortho')
    def curl(s):return inv(1j*np.cross(k,ft(s)))
    def div(s):return inv(1j*np.sum(k*ft(s),axis=3,keepdims=True))
    worst=0.
    for i in range(30):
        a=rng.normal(size=e.shape[:3]+(6,))
        h,E=np.split(inv(ft(a)*(K>1.75)),2,axis=3)
        r=1j*curl(E)-t*h;s=-1j*curl(h)-e*t*E
        m=norm(h)**2+norm(np.sqrt(e)*E)**2
        v=np.concatenate([h,e*E],axis=3)
        U=(norm(curl(E))**2+norm(curl(h))**2)**.5
        V=(norm(div(h))**2+norm(div(e*E))**2)**.5
        cost=(U*norm(v)+V*norm(a))/1.75
        assert m<=cost+1.e-12
        # Longitudinal correction by solving for e-weighted gradients.
        q=k.reshape(-1,3);q=q[np.linalg.norm(q,axis=1)>0]
        points=np.indices((z,z,z)).reshape(3,-1).T/z
        A=np.exp(2j*np.pi*points@q.T)
        G=(A[:,None,:]*q.T[None,:,:]).reshape(-1,len(q))
        w=np.repeat(e.ravel(),3)
        y=E.ravel();m1=G.conj().T@(w[:,None]*G)
        g=G@np.linalg.solve(m1,G.conj().T@(w*y))
        assert norm(g)<=norm(s)/t+1.e-11
        assert norm((s.ravel()+t*w*g)/np.sqrt(w))<=norm(s.ravel()/np.sqrt(w))+1.e-10
        assert norm(G.conj().T@(w*(y-g)))<1.e-9
        worst=max(worst,m/cost)
    print('transverse-longitudinal pairing ratio and correction tests',worst)

def frame():
    # Exact finite grid analogue of the two-polarization Bessel bound.
    # A window, all spatial translates and all wavevectors on Z_3^3.
    p=3;N=p**3;c=1.02;rng=np.random.default_rng(771)
    x=np.indices((p,p,p)).reshape(3,-1).T
    W=np.ones((N,6));W[:,3:]+=rng.uniform(0,.04,(N,1))
    cf=np.array([1.,1.,1.,c,c,c])
    Wf=W.ravel()
    z=rng.normal(size=N);z=z/norm(z)
    cols=[];rat=0
    for k in x-p//2:
        e=np.array([1.,0.,0.]) if not np.any(k) else k/norm(k)
        E=null_space(e[None,:]).T/np.sqrt(2*c)
        H=-np.sqrt(c)*np.cross(e,E)
        B=np.column_stack([H,E])
        assert norm((B*cf)@B.T-np.eye(2))<1.e-12
        carrier=np.exp(2j*np.pi*x@k/p)/np.sqrt(N)
        for a in x:
            ids=((x-a)%p)@np.array([p*p,p,1])
            for b in B:
                cols.append((carrier[:,None]*z[ids,None]*b).ravel()*np.sqrt(Wf))
    M=np.array(cols).T;G=M@M.conj().T
    ev=eigvalsh(G)
    limit=np.max(W/cf)
    assert ev[-1]<=limit+1.e-12
    for r in [1,10,50,130]:
        a=rng.normal(size=(6*N,r));v=np.linalg.qr(a)[0]
        assert norm(v.T@M,'fro')**2<=limit*r
    print('frame norm, Bessel bound, trace',ev[-1],limit,ev.sum())
    # Thick and thin shell counts on small cubes with arbitrary twists
    for side in (3,8,19):
        e=3.;g=.31
        k=np.indices((8*side+1,)*3).reshape(3,-1).T-4*side
        for th in rng.random((4,3)):
            ns=np.linalg.norm(k+th,axis=1)/side
            count=2*np.count_nonzero(abs(ns-e)<g)
            t=np.sqrt(3)/(2*side)
            assert count<=8*np.pi*side**3*((e+g+t)**3-(e-g-t)**3)/3
            if t<g:
                assert count>=8*np.pi*side**3*((e+g-t)**3-(e-g+t)**3)/3
    print('two-polarization shell-volume checks passed')

if __name__=='__main__':
    scales()
    pulse()
    barrier()
    local()
    frame()

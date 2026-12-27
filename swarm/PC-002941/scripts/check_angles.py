"""Local checks for the angle and volume comparison in 4D.
Uses independent uniform labels, polyphase blocks and padding in one large period.
This is only an identity and size test, not a computation of the infinite law.
"""
import numpy as np
from scipy.optimize import root,brentq
from stealth import C,Ci,lattice,monodromy,lie_xuy,exp_off,cells
pi=np.pi

def angle(v):
    return np.arctan2(v[...,1],v[...,0])
def diff(s,t):
    return np.arctan2(np.sin(s-t),np.cos(s-t))
def mat(a,p,W,b):
    c=lattice(a)
    V=(C@exp_off(-W*lie_xuy(a,c,b,p)[1])@Ci).real
    M=cells(a,c,b,p*p+2*W,W,p).real
    return np.roll(V,-1,axis=0)@M@np.linalg.inv(V),V

def jac(f,x,h=1.e-5):
    return np.column_stack([diff(f(x+q*h),f(x-q*h))/(2*h) for q in np.eye(len(x))])
def ray(t):
    return np.stack([np.cos(t),np.sin(t)],axis=-1)

def compare(B,L,p,W,b,rng):
    a=rng.uniform(.01,.02,(B+2)*L)
    eps=W*W/p
    def compose(x,split=False):
        A=a.copy()
        A[L:-L]+=np.repeat(x,L)
        T=[]
        intervals=[(0,B)] if not split else [(0,1),(1,B-1),(B-1,B)]
        for l,h in intervals:
            D=A.copy()
            if split:
                D[:(l+1)*L]=D[(h+1)*L:]=.015
            m,v=mat(D,p,W,b)
            for j in range(l,h):
                T.append(monodromy(m[(j+1)*L:(j+2)*L]))
            if l==0:alpha=angle(v[L,:,1])
            if h==B:beta=angle(v[-L,:,1])
        return np.stack(T),alpha,beta
    def output(x):
        T,phi,beta=compose(x)
        seq=[]
        for k in T:
            phi=angle(k@ray(phi))
            seq.append(phi)
        seq[-1]=diff(seq[-1],beta)
        return np.array(seq)
    x0=np.zeros(B)
    y=output(x0)
    def fix_output(x,split=False,ys=y):
        T,alpha,beta=compose(x,split)
        arrive=angle(np.einsum('bij,bj->bi',T,ray(np.r_[alpha,ys[:-1]])))
        return diff(arrive,ys+np.r_[np.zeros(B-1),beta])
    D=jac(fix_output,x0)
    z=root(lambda x:fix_output(x,True),x0,jac=lambda x:jac(lambda u:fix_output(u,True),x))
    assert np.linalg.norm(z.fun)<2.e-9
    D1=jac(lambda u:fix_output(u,True),z.x)
    ratios=np.abs(D/(eps*L))
    d=np.diag(ratios)
    off=np.max((ratios.sum(1)-d)/d)
    ratio=np.linalg.det(jac(output,x0))/np.linalg.det(D)
    r_det=np.linalg.det(D)/np.linalg.det(D1)
    F=np.linalg.inv(D)@(D1-D)
    print(f'B={B}, L={L}, p={p:g}, W={W:g}, b={b:g}, scaled diag [{min(d):.5g},{max(d):.5g}], max row off/diag {off:.3g}')
    print(f' total/fixed Jacobian det {ratio:.9g}, split det ratio {r_det:.9g}, sum perturbation {np.abs(F).sum():.5g}, max shift {np.max(abs(z.x)):.4g}')
    assert min(np.diag(D)/(eps*L))>.25 and off<.2
    assert abs(ratio-1.)<1.e-4 and abs(np.log(abs(r_det)))<2*np.abs(F).sum()
    assert np.max(abs(z.x))<.001
    ell=rng.uniform(-pi,pi,B)
    D=jac(lambda u:fix_output(u,False,ell),x0)/(eps*L)
    assert np.min(np.diag(D))>.25 and np.max(np.abs(D-np.diag(np.diag(D))).sum(1))<.2

def holonomy_test(rng):
    n=512
    x=rng.uniform(.01,.02,n)
    y=x.copy()
    y[n//2+1:]=rng.uniform(.01,.02,n//2-1)
    p=.385
    W=-.016
    b=.01
    c=n//2
    def hc(x,c,L):
        y=x.copy()
        y[c:]=.015
        X=monodromy(mat(x,p,W,b)[0][c-L:c])
        Y=monodromy(mat(y,p,W,b)[0][c-L:c])
        return Y@np.linalg.inv(X)
    def hstep(x,L):
        return hc(x,c+1,L)@mat(x,p,W,b)[0][c]@np.linalg.inv(hc(x,c,L))
    errors=[]
    for L in [3,6,12,24,48,96]:
        errors.append(np.linalg.norm(hstep(x,L)-hstep(y,L)))
    print('sensitivity to replacing future, truncated changes with lengths 3..96',np.array(errors))
    assert errors[-1]<1.e-5*errors[0]+1.e-14

def spectral_test(rng):
    n=129
    b=.01
    h=1.e-8
    a=rng.uniform(.01,.02,n)
    c=lattice(a)
    contrast=12.
    bar=1+2*b*contrast
    mm=lambda E:cells(a,c,b,E,-E*b*contrast).real
    F=lambda E:monodromy(mm(E))[0,1]
    def at(E):
        p=np.sqrt(E*bar)
        m,V=mat(a,p,-E*b*contrast,b)
        z=monodromy(m)@V[0,:,1]
        return diff(angle(z),angle(V[0,:,1])),np.linalg.norm(z),np.linalg.norm(V[0,:,1])
    def ratio(E):
        d=diff(at(E+h)[0],at(E-h)[0])/(2*h)
        G=monodromy(mm(E))
        Iv=G[1,1]*(F(E+h)-F(E-h))/(2*h)
        p=np.sqrt(bar*E)
        # Incoming physical derivative p, endpoint transformed data norm given by at(E)
        return -d*at(E)[1]**2/(p*Iv)
    zz=[]
    for j in range(4,16):
        v=lambda s:(s*pi/n)**2/bar
        z=brentq(F,v(j-.41),v(j+.41),xtol=1.e-16)
        zz.append(ratio(z))
    print('terminal angular derivative to spectral normalization ratio',np.min(zz),np.max(zz))
    assert np.max(abs(np.array(zz)-1))<1.e-6

def angular_test():
    theta=np.linspace(0.,pi,500000,endpoint=False)+pi/1.e6
    for a in [1.,1.4,2.,13.,59.,240.]:
        t=np.linalg.norm(np.diag([a,1/a])@ray(theta).T,axis=0)
        v=np.mean(1/t)
        s=np.mean(1/t**2)
        print(f'singular value={a:.3f}, inv avg x sqrt(a)={v*np.sqrt(a):.7g}, inv^2 avg={s:.9g}')
        assert v*np.sqrt(a)<1.4 and abs(s-1.)<1.e-6

if __name__=='__main__':
    rng=np.random.default_rng(12)
    for b in [0.,.01]:
        for p in [.184,.43]:
            compare(5,148,p,.012 if b==0. else -.012,b,rng)
    holonomy_test(rng)
    spectral_test(rng)
    angular_test()
    print('all angle comparison tests passed')

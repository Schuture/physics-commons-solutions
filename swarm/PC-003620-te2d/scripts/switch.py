"""A modulation concentrated at right-angle transfers. Diagnostics only."""
import math
import numpy as np
import scipy.linalg as la
from raw_flow import data
from angular_test import circ
rng=np.random.default_rng(524783343)
pi=math.pi
A=.30
ratios={}
def test(k,x,y,tol=1.e-11):
    if x>y*(1+1.e-9)+tol:raise AssertionError((k,x,y))
    if y>0:ratios[k]=max(ratios.get(k,0),x/y)

def perturb(n,b):
    assert b%2==0 and n>8*b+8
    K=(n-1)//2
    j=np.arange(2*n)
    h=pi/n
    m0=2*b+1
    main=np.array([K-1,K+1,-K-1,1-K])
    t=.3*(-1.)**j*np.sign(np.cos(j*h))
    u=t.copy()
    u[main]-=.3
    w0=u.copy()
    m=np.arange(1-b,b)
    vals=A*(-1.)**m*(1-abs(m)/b)
    w0[m0+2*m]+=vals
    w0[-m0-2*m]+=vals
    assert np.max(abs(w0))<=.6
    assert np.all(w0==w0[-j])
    assert np.all(w0[[m0,-m0]]==0)
    assert np.all(w0[t>0]>=0)
    E=(np.roll(w0-u,1)+np.roll(w0-u,-1))*.5
    test('neighbor average',max(abs(E)),.15/b)
    # The regular positive certificate gives C < 1/m(.259) < .18.
    s=.36
    th=s/(1+s)
    x=.259;gap=.220
    m=(x+(1+1/s)*A*A/gap-gap*(1-th/4))/(x*x-gap*x+A*A/s+th*gap*gap/4)
    test('central positive diagonal',1/m,.18)
    test('minimum after angular cost',.075,min(x+w0[np.r_[np.where(t>0)[0],[m0,-m0]]])-1/m)
    # Diagonal comparison with all old negative sites except two assigned -.6.
    low=np.where(t>0,0,-.60)
    low[[m0,-m0]]=0
    assert np.all(low<=w0)
    assert np.count_nonzero(low<0)==n-3
    J=np.where(t!=w0)[0]
    test('number of columns',len(J),4*b+4)
    assert max(abs(w0-t))<=.3+2.e-15
    z=np.arange(2*n)*h
    x=pi-2*z
    near=np.abs(np.sin(x/2))<1.e-9
    assert not any(near)
    fejer=np.sin(b*x/2)**2/(b*np.sin(x/2)**2)
    g=-A/n*np.cos(m0*z)*fejer
    test("Fejer displacement",max(abs(g-np.roll(np.fft.ifft(w0-u),n))),1.e-11)
    test('Fejer sum',abs(fejer.sum()/(2*n)-1),1.e-10)
    test('l1 row',abs(g).sum(),.6)
    test('peak correction',max(abs(g)),.3*b/n)
    tau=b**(-1/3)
    keep=abs(np.cos(h*j))<=tau
    test('omitted TM tail',abs(g[~keep]).sum(),.6*tau)
    test('retained TE row',abs(g[keep]*np.cos(h*j[keep])).sum(),.6*tau)
    for c in [1.e-6,1.e-12]:
        v=np.sqrt(1+.259*h*h)*np.exp(1j*z)
        v=(np.rint(v.real/(c*h*h))+1j*np.rint(v.imag/(c*h*h)))*(c*h*h)
        test('frequency support',max(abs(abs(v[0]+v[keep])**2-2)),3*tau)
        envelope=.3/n*fejer
        shifted=envelope*(2*abs(np.cos(h*j))+4*h*h)
        check_err=abs(abs(v[0]+v)**2-2)
        test('angle versus energy',max(check_err-2*abs(np.cos(h*j))),4*h*h)
        test('Fejer squared moment',np.dot(envelope,envelope),.18*b/n)
        test('zero times peak',max(fejer*np.cos(h*j)**2),1/b)
        test('damped l1 row',shifted.sum(),4/math.sqrt(b))
        test('damped squared row',np.dot(shifted,shifted),4/(n*b))
    return t,w0,J,g*keep

def amplitude(n,b):
    _,_,_,g=perturb(n,b)
    # Evaluate coefficient norms on the residual sign cube after conditioning.
    I,J=np.triu_indices(2*n,1)
    keep=J!=I+n
    I,J=I[keep],J[keep]
    z=J-I
    for m in range(4):
        a=np.exp(2j*pi*rng.random(n));a=np.r_[a,a.conj()]
        F=g[z]*a[I]*a[J]
        E=np.zeros((n,n),dtype=complex)
        np.add.at(E,(I%n,J%n),F/2)
        C=E+E.T
        test('real coefficients',la.norm(C.imag),1.e-11)
        test('operator moment',la.norm(C,2),2.)
        test('square moment',la.norm(C)**2,4*b)
        s=rng.choice([-1,1],n)
        test('sign form',abs(s@C@s-(F*s[I%n]*s[J%n]).sum()),1.e-10)
        theta=.01
        prod=np.exp(-.5*np.log(1-2*theta*la.eigvalsh(C)).sum())
        test('determinant mgf',prod,math.exp(theta**2*4*b/(1-4*theta)))
    print('N',n,'width parameter',b,'angular and quadratic estimates passed.')

def flow(n,b):
    t,w,J,gg=perturb(n,b)
    h,z,v,e,_,G0,_,_=data(n)
    eta=np.exp(2j*pi*rng.random(n));eta=np.r_[eta,eta.conj()]
    def dest(j,i,l):
        return z[j]+z[(j+i+l)%(2*n)]-z[(j+i)%(2*n)]-z[(j+l)%(2*n)]
    labels=[(0,0)]+[tuple(dest(*args)) for args in [(0,1,2),(1,2,-1)]]
    off=1.e-6*(np.array(labels)@np.array([1,1j]))
    T=2*n
    ref=la.block_diag(*([G0]*len(off)))
    E=e[:,None]**J/np.sqrt(T)
    test('finite-rank identity',la.norm(G0+(E*(w-t)[J])@E.conj().T-circ(w)),1.e-10)
    columns=la.block_diag(*([E]*len(off)))
    extra=0
    for p,lab in enumerate(labels):
        for j in range(T):
            for i in range(-4,5):
                for l in range(i+1,5):
                    if not i*l or (i-l)%2==0:continue
                    b0=tuple(lab+dest(j,i,l))
                    if b0 not in labels:continue
                    q=labels.index(b0)
                    k=(j+i+l+n)%T
                    amp=G0[(j+i)%T,(j+l+n)%T]*eta[j].conj()*eta[(j+i)%T]*eta[(j+l)%T]*eta[k]
                    ref[p*T+j,q*T+k]+=amp
                    extra+=1
    assert extra>0
    test('reversal',la.norm(ref-ref.conj().T),1.e-12)
    change=(w-t)[J]
    def mat(s,omega):
        p=(v[None,:]+h*h*(s+off[:,None])).ravel()
        d=(abs(p)**2-1)/h**2
        u=(1+abs(d))**(-.5)
        f=columns*u[:,None]
        a=f[:,:len(J)]
        D=(ref+np.diag(d-omega))*np.outer(u,u)
        central=D+(a*change)@a.conj().T
        return D,f,central
    def neg(M):
        vals=la.eigvalsh(M)
        return np.sum(vals<0)
    for omega in [-.003,0,.017]:
        base0,f,C=mat(0,omega)
        start=neg(base0); moved=neg(C)
        assert moved<=start-2
        stop=None
        for end in [.4,.55,.8,1.1,1.4,2.]:
            base,f,U=mat(end,omega)
            if neg(base)==start and neg(U)==start:
                stop=end
                break
        if not stop:raise RuntimeError((n,b,start,moved,neg(U),neg(base)))
        left=0.
        for k in range(28):
            s=(left+stop)/2
            B,F,S=mat(s,omega)
            # Use the unmodified inertia on this short interval.
            P=F[:,:len(J)]
            Z=la.solve(B,P,assume_a='her')
            H=np.diag(1/change)+P.conj().T@Z
            current=start+(la.eigvalsh(H)>0).sum()-(change>0).sum()
            if current>moved:stop=s
            else:left=s
        vals,U=la.eigh(S,subset_by_index=(moved,moved))
        x=U[:,0]
        res=la.norm(S@x)
        assert res<1.e-6 and neg(B)==start
        fac=la.norm(P.conj().T@x)
        assert fac>1.e-4
        leak=la.norm(F[:,len(J):].conj().T@x)
        test('central versus all offsets',leak,.3*la.norm(F[:,len(J):].conj().T@Z,2)+1.e-5)
        print('N',n,'b',b,'omega',omega,'count change',moved-start,'sample crossing %.8f residual %.6g other modes %.6g'%(s,res,leak))
def comparison():
    # Galerkin TE forms with a common frequency block and linear multiplier.
    # The Laplacian product identity is exact even in this compression.
    for n in [7,13]:
        for j in range(80):
            p=rng.uniform(-1.,1.,(n,2))
            p[:3]=np.array([[0,1],[1,0],[-1,0]])+1.e-3*rng.normal(size=(3,2))
            p2=(p*p).sum(axis=1)
            G=p@p.T
            I=np.eye(n)
            lam=1.
            energy=2-((p[:,None,:]-p[None,:,:])**2).sum(axis=-1)
            R=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            if j%2==0:R*=np.abs(energy)<.05
            R=R+R.conj().T
            R*=.001/max(1.,la.norm(R,2))
            X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            X=X+X.conj().T
            X=.011*X/la.norm(X,2)
            mass=I+X
            a=la.inv(mass)
            b=la.inv(mass-R)
            eps=.013
            r0=la.norm(R,2)
            W=np.sqrt(1+p2)
            B=la.norm(R*W[:,None]/W[None,:],2)+r0
            test('inverse expansion',la.norm(b-a-R,2),5*eps*r0)
            test('difference of forms',la.norm(2*G*R-(p2[:,None]-lam)*R-R*(p2[None,:]-lam)-R*energy,2),1.e-12)
            vals,U=la.eigh(a*G)
            idx=np.argmin(abs(vals-1))
            lam=vals[idx]
            if abs(lam-1)>.1:continue
            u=U[:,idx]
            z=u-.5*R@u
            err=(b*G-lam*I)@z
            target=la.norm(R*energy,2)+(eps+abs(lam-1))*B
            test('changed form residual',la.norm(err/W),40*target)
            dist=np.min(abs(la.eigvalsh(b*G)-lam))
            test('weighted residual distance',dist,8*la.norm(err/W))
            test('TE stability',dist,2**11*target)
    print('TE form transformation and spectral residual passed.')
def rates():
    for L in [1.e80,1.e81,1.e100,1.e180]:
        for logb in [math.log(L),.001*L]:
            # log scale for v'=1/b and the discarding errors
            assert .001*L+math.log(1.e10)+2*math.log(L)+L/3000<L/80
            assert .001*L+math.log(1.e10)+math.log(L)<.005*L
            assert math.log(1.e10)+.005*L<.01*L
            assert .002*L+.05*L+.025*L+.045*L<.2*L
            assert .0005*L+math.log(1.e99)<1/1000*L
            assert logb/3<.001*L
            assert 1000-1.e-40*L<-1.e-41*L
            assert logb/2+.5*math.log(L)+100<.01*L
            assert 12+4./(40*40)<10000./40
    print('Asymptotic arithmetic passed.')
if __name__=="__main__":
    for n,b in [(49,4),(97,8),(257,16),(1025,64)]:amplitude(n,b)
    for n,b in [(49,4),(65,6),(97,8)]:flow(n,b)
    rates();comparison()
    for k,u in sorted(ratios.items()):
        print('%-32s largest ratio %.8g'%(k,u))

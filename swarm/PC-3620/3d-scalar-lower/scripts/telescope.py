"""Tests of the dyadic telescoping comparison in TWOSCALE.md."""
from two_scale import *


def scalar_tests():
    # Geometric ratios in log variables
    for x in np.geomspace(1.e-22,1.,500):
        z=np.geomspace(x,1.,90)
        y=np.r_[np.geomspace(1.e-24,1.,300),0.][:,None]
        factor=(y*y+z*z)**(-1)-(y*y+4*z*z)**(-1)
        for j in (0,1):
            val=(y**j*factor*z**(2-j)*(1+(y/z)**2))
            assert np.max(val)<=3.+1.e-10
        top=z>.5
        if top.any():
            assert np.max(y/z[top])<=2.
    for x in np.linspace(32.,5000,10000):
        L=1+x*log(10.)
        v=50+3*log(L,10)-8./5*x
        s=-6./5*x
        if v>s:continue
        assert v>-2*x
        assert 4*L>1+ceil(-v/log(2,10))
        assert 4*L>1+ceil(-s/log(2,10))
    assert 8000*10**(-32*(1.5-6/5))<1
    print('scale ratios, rational factors and terminal filters tested')


def matrices(n,d):
    r=d**.6
    s=r*r
    t=.35*s
    p=rng.uniform(-r*.6,r*.6,(n,3))
    p[:,0]=np.sqrt(1+rng.uniform(-.8,.8,n)*d-p[:,1]**2-p[:,2]**2)
    A=herm(n)
    D=d*A+np.diag((p*p).sum(axis=1)-1.)
    R=P(D,t)
    Y=grid(p,r)
    # Use only non-empty support rows. Test each block independently.
    err=deriv=iderr=gl=el=0.
    for row in Y:
        ix=np.flatnonzero(row)
        C=np.diag(row)[ix,:]
        Df=D[np.ix_(ix,ix)]
        Z=Df@C-C@D
        Dp=np.diag(2*p[ix,0])
        G=np.diag(d/np.sqrt((((p[ix]*p[ix]).sum(axis=1)-1)**2)+d*d))
        I=np.eye(len(ix))
        def T(z):
            if z>=1.:return C@R
            return F(Df,z)@C@(R+(R@D)@D/z**2)
        z=s
        tele=T(s)
        while z<1.:
            a=2*z
            B=T(a)-T(z)
            Phi=F12(Df,z)
            ref=np.linalg.solve(Df@Df+z*z*I,I)
            if a<1.:
                ref=ref-np.linalg.solve(Df@Df+a*a*I,I)
            mid=ref@(Df@(Z@R)+(Z@R)@D)
            iderr=max(iderr,hs(B-mid))
            inv=np.linalg.inv(Phi)
            err=max(err,hs(inv@B)*z/max(1.e-9,hs(Phi@Z@R)))
            assert hs(inv@B)*z<=6*hs(Phi@Z@R)+1.e-10
            # Weighted resolvent derivative control.
            Hz=z*np.linalg.inv(Df+1j*z*I)
            Hzp=-Hz@Dp@Hz/z
            deriv=max(deriv,z*op(Hzp@inv))
            for scale in [z,a]:
                if scale>=1.:
                    Fa=I
                    Fap=0*I
                else:
                    Fa=F(Df,scale)
                    Fap=-Fa@(Df@Dp+Dp@Df)@Fa/scale**2
                el=max(el,op(inv@Fa))
                gl=max(gl,z*op(inv@Fap))
            if z<=d:
                assert op(Phi@np.linalg.inv(G))<=2.01
            tele+=B
            z*=2
        assert hs(tele-C@R)<1.e-8
    assert deriv<3 and gl<12 and el<2.5 and iderr<1.e-8
    print(f'n={n} d={d:.3g} filtered difference ratio {err:.5g} max identity error {iderr:.4g}'+
          f' resolvent derivative {deriv:.4g} F ratios {el:.4g}, {gl:.4g}')


def product_id(n,d):
    r=d**.6
    s=r*r
    t=.4*s
    A=herm(n)*d
    B=herm(n)*d
    Z=herm(n)*d
    f=rng.uniform(-1.,1.,n)
    C=np.diag(f)
    D=np.diag(np.sqrt(1-f**2))
    U=np.vstack((C,D))
    def block(M,L):
        return np.block([[M,0*M],[0*L,L]])
    Af=block(A+.5*d*herm(n),A-.6*d*herm(n))
    Bf=block(B-.2*d*herm(n),B+.4*d*herm(n))
    W=U@Z@U.T
    step=1.e-5*d
    Ap=np.diag(2+rng.uniform(0.,.1,2*n))
    Bp=-Ap
    def T(A,Af,u,z):
        if z>=1:return U@P(A,u)
        return F(Af,z)@U@(np.eye(n)+A@A/z**2)@P(A,u)
    def term(M,v,z,a):
        Hz=z*np.linalg.inv(Af+M*Ap+1j*z*np.eye(2*n))
        Fa=F(Bf+M*Bp,a) if a<1 else np.eye(2*n)
        return U.T@Fa@W.conj().T@Hz
    rmax=0.
    for v in [t,.7*s,d*.8,d*2]:
        z=max(v,s)
        X=T(A,Af,t,z)
        Y=T(B,Bf,v,z)
        total=X.conj().T@W@Y
        while z<1:
            a=2*z
            X1=T(A,Af,t,a)
            Y1=T(B,Bf,v,a)
            total+=(X1-X).conj().T@W@Y1+X.conj().T@W@(Y1-Y)
            Phi=F12(Af,z)
            inv=np.linalg.inv(Phi)
            assert tr((X1-X).conj().T@W@Y1)<=hs(inv@(X1-X))*hs(Phi@W@Y1)+1.e-10
            for w in (z,a):
                L=term(0,v,z,w)
                Lv=(term(step,v,z,w)-term(-step,v,z,w))/(2*step)
                dd=hs(Phi@W@F12(Bf,z))
                ratio=(hs(L)**2+z*z*hs(Lv)**2)/dd**2
                rmax=max(rmax,ratio)
            X,Y=X1,Y1
            z=a
        assert hs(total-P(A,t)@Z@P(B,v))<1.e-10
    assert rmax<=1000.
    print(f'product telescoping n={n} d={d:.3g} derivative ratio {rmax:.6g}')


if __name__=='__main__':
    scalar_tests()
    for n,d in [(5,.01),(15,.004),(22,.004),(40,.0001)]:
        matrices(n,d)
        product_id(n,d)

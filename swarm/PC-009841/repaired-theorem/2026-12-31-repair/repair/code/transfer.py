"""Planted-root test of the transfer divergence and count derivative.
BLAS threads 1. Sectors drawn by independent marked sites and conditioned
on feasible lengths. These are not Haar-typical true outcomes.
"""
import numpy as np
from multiprocessing import Pool
from math import sqrt
from itertools import combinations
pi=np.pi
norm=np.linalg.norm
def stack(x): return np.concatenate([x.real,x.imag],axis=0)
def vector(x):
    a,b=np.split(x,2,axis=0)
    return a+1j*b
def realmat(u): return np.block([[u.real,-u.imag],[u.imag,u.real]])
def both(T):
    a,b=np.split(vector(T),2,axis=1)
    return (a-1j*b)/2,(a+1j*b)/2
def basis(Y):
    Q,R=np.linalg.qr(Y,mode="complete")
    d=np.diag(R)
    Q[:,:len(d)]*= (d/abs(d))[None,:]
    return Q
def skew(m):
    for i in range(m): yield (i,i,1j,0)
    for i,j in combinations(range(m),2):
        yield (i,j,1/sqrt(2),-1/sqrt(2))
        yield (i,j,1j/sqrt(2),1j/sqrt(2))

def evaluate(row):
    m,seed,direct=row
    k=m//10
    rng=np.random.default_rng(seed)
    def CN(shape):return (rng.standard_normal(shape)+1j*rng.standard_normal(shape))/sqrt(2)
    q,z=.070824504921101,.60421354798795
    alpha=k/m
    nu=1.
    lam=np.sqrt(nu/(1+nu))
    gamma=1-q
    d=1/(1+alpha*nu)
    t=d/gamma
    a=1-t
    c=1-z
    u=a/t
    lam3=np.array([lam,-lam,0])
    L=(lam3-a)/(t-c*(lam3-a))
    # Feasible complex Gram constraints q, [B,A] and norm of B.
    for attempt in range(1,5001):
        A=CN(m)*sqrt(q/d)
        T=t*abs(A)**2
        R=t*np.exp(-T)
        bit=rng.random(m)>R
        M=bit/(1-R)*A
        B=M-c*A
        lengths=np.linalg.solve(np.array([np.ones(3),L,L**2]),
                     [np.vdot(B,B).real,np.vdot(B,A).real,np.vdot(A,A).real])
        if min(lengths)>1e-6:break
    else:raise ValueError('no feasible sample')
    coords=np.zeros((m,2),complex)
    coords[[0,1,k],:]=np.sqrt(lengths[:,None])*np.array([[1],[1j],[1]])*np.array([np.ones(3),L]).T
    # Independent Haar completion in the indicated two orthogonal complements.
    C=basis(np.column_stack([B,A,CN((m,m-2))]))
    V=C@basis(coords).conj().T
    U=V[:,:k]
    PI=np.eye(m)-U@U.conj().T
    Z=PI@M; Vd=A*(~bit)
    Y=a*M+t*A
    assert norm(Y-lam*U@(U.T@M.conj()))<1e-9
    H=L[2]*np.eye(2*m)
    input_axes=realmat(U)
    def Hdelta(v):
        l=(lam3-v)/(1-v-c*(lam3-v))
        return l[2]*np.eye(2*m)+(input_axes*np.repeat(l[:2]-l[2],k))@input_axes.T
    H=Hdelta(a)
    def Mprime(A,v):
        s=1-v
        r=s*np.exp(-s*abs(A)**2)
        mult=bit/(1-r)
        g=2*s*r*mult/(1-r)
        x,y=A.real,A.imag
        return np.block([[np.diag(mult-g*x*x),np.diag(-g*x*y)],
                         [np.diag(-g*x*y),np.diag(mult-g*y*y)]])
    Jm=Mprime(A,a)
    eye=np.eye(2*m)
    J=eye-H@(Jm-c*eye)
    G=np.linalg.inv(J)
    assert norm(stack(A)-H@stack(B))<1e-9
    # For u varying via dot(u) = sum T(X h), contract skew generators.
    PI2=realmat(PI)
    Pdark=np.r_[~bit,~bit]
    DGM=Jm@G
    GH=G@H
    TGMH=Jm@GH
    deriv=[
      [(G,A),(-GH,B)],
      [(DGM,A),(-TGMH,B)],
      [(eye,Z),(-PI2,M),(PI2@DGM,A),(-PI2@TGMH,B)],
      [(Pdark[:,None]*G,A),(-GH*Pdark[:,None],B)]]
    Q=np.column_stack([A,M,Z,Vd])
    def coeff(row):
        ans=0j
        for T,h in row:
            plus,minus=both(T)
            ans+=np.trace(plus)*(Q.conj().T@h)-h.conj()@(minus@Q.conj())
        return ans
    sums=np.array(list(map(coeff,deriv)))
    eta=(sums.conj().T-sums)/m**2
    # Matched frame of A,M,Z. Freeze its scalar coefficients for comparison.
    E,Rgs=np.linalg.qr(Q[:,:3])
    gram=np.linalg.inv(Rgs)*sqrt(m)
    def phasecent(eta,Gs):
        return ((eta[2,:3]@Gs.conj())*(Gs.T@eta[:3,3]))/eta[2,3]
    centers=phasecent(eta,gram)
    # The terms differentiating the three frame coefficients can also be
    # contracted exactly. In an orthonormal skew basis X_l, sum_l X_l
    # Tr(X_l^dagger F) = F. Evaluate dC at those rank-one directions.
    def skew_coeff(left,right):
        # Variation on (left @ right^* - right @ left^*) / 2.
        def act(y): return (left*np.vdot(right,y)-right*np.vdot(left,y))/2
        da=G@(stack(act(A))-H@stack(act(B)))
        dm=vector(Jm@da)
        dz=act(Z)+PI@(dm-act(M))
        raw=E.conj().T@np.column_stack([vector(da),dm,dz])@np.linalg.inv(Rgs)
        W=np.tril(raw,-1)
        W=W-W.conj().T+1j*np.diag(np.diag(raw).imag)
        return -gram@(raw-W)
    eZ=eta[2,:3]@gram.conj()
    eV=gram.T@eta[:3,3]
    for h in range(3):
        y=Q[:,h]
        dc=skew_coeff(y,Vd)+1j*skew_coeff(-1j*y,Vd)
        dcbar=skew_coeff(Z,y).conj()+1j*skew_coeff(-1j*Z,y).conj()
        eV-=dc[h]/m**2
        eZ-=dcbar[h]/m**2
    moving=eZ*eV/eta[2,3]
    if direct:
        # Direct action on all m^2 skew generators, no trace formula.
        XQ=np.zeros((m,m*m,4),complex)
        for col,(i,j,s,t0) in enumerate(skew(m)):
            XQ[i,col,:]+=s*Q[j,:]
            XQ[j,col,:]+=t0*Q[i,:]
        XA,XM,XZ,XV=XQ.transpose(2,0,1)
        DA=G@(stack(XA)-H@stack(XM-c*XA))
        DM=vector(Jm@DA); DA=vector(DA)
        DZ=XZ+PI@(DM-XM); DV=(~bit)[:,None]*DA
        DQ=np.stack([DA,DM,DZ,DV],-1)
        directS=DQ.reshape(-1,4).T@XQ.conj().reshape(-1,4)
        assert np.max(abs(sums-directS))/m**2<1e-10
        # Include derivatives of Gram-Schmidt via the thin QR differential.
        raw=np.einsum('ijk,kl->ijl',DQ[:,:,:3],np.linalg.inv(Rgs))
        T0=np.einsum('ia,ijb->jab',E.conj(),raw)
        W=np.tril(T0,-1)
        W=W-W.conj().transpose(0,2,1)
        for j in range(3): W[:,j,j]=1j*T0[:,j,j].imag
        DE=(raw+np.einsum('ia,jab->ijb',E,W-T0))*sqrt(m)
        X1=np.concatenate([XQ,XQ[:,:,:3]@gram],axis=-1)
        D1=np.concatenate([DQ,DE],axis=-1)
        S1=D1.reshape(-1,7).T@X1.conj().reshape(-1,7)
        e1=(S1.conj().T-S1)/m**2
        full=e1[2,4:]*e1[4:,3]/e1[2,3]
        assert norm(moving-full)<1e-9
        print('full differential',m,'attempts',attempt,'trace residual %.6g'%(np.max(abs(sums-directS))/m**2),
              'centers sum, extra, frozen correction',*(np.round(x,7) for x in [full.sum(),full[2],norm(centers-full)]))
        # One direction via an independent central difference of the matched root.
        i=rng.integers(m*m)
        ia,ib,x1,x2=list(skew(m))[i]
        X=np.zeros((m,m),complex)
        X[ia,ib]+=x1; X[ib,ia]+=x2
        def branch(Ustep,v):
            W=realmat(Ustep)
            Hv=W@Hdelta(v)@W.T
            field=A.copy()
            for _ in range(5):
                Mp=field*bit/(1-(1-v)*np.exp(-(1-v)*abs(field)**2))
                err=stack(field)-Hv@stack(Mp-c*field)
                field-=vector(np.linalg.solve(eye-Hv@(Mprime(field,v)-c*eye),err))
            assert norm(err)<1e-10
            return field
        from scipy.linalg import expm
        eps=4e-6
        approx=(branch(expm(eps*X),a)-branch(expm(-eps*X),a))/(2*eps)
        ferr=norm(approx-DA[:,i])/max(1,norm(DA[:,i]))
        assert ferr<1e-6
    # Direct response to log trial scale, V0 by site differentiation.
    Bs= -u*bit*R/(1-R)**2*(2-T*(1+R)/(1-R))*A
    Wp=vector(GH@stack(Bs))
    dotT=-a*abs(A)**2+2*t*np.real(A.conj()*(-u*(M-A)))
    dotR=R*(-u-dotT)
    xsite=bit*u*(1/(1-R)-T*R/(1-R)**2)
    dotx=xsite/t+bit*u*((dotR-dotT*R-T*dotR)/(1-R)**2-2*T*R*dotR/(1-R)**3)
    xp=dotx.mean()+2*t*np.vdot(Bs,Wp).real/m
    if direct:
        def position(delta):
            v=a*np.exp(delta); s=1-v
            Atest=branch(np.eye(m),v)
            T=s*abs(Atest)**2;R=s*np.exp(-T)
            return np.mean(bit*v/s*(1/(1-R)-T*R/(1-R)**2))
        estimate=(position(eps)-position(-eps))/(2*eps)
        print('finite differences, field and count residuals %.4g %.4g'%(ferr,abs(xp-estimate)))
        assert abs(xp-estimate)<1e-6
    x=xsite.mean()
    slope=1-(1/(x*(1+x))-1/(2*x*(1+x/alpha)))*xp
    return np.array([attempt,eta[2,3].real,abs(moving.sum()-np.vdot(M,Y)/m),abs(moving[2]),norm(moving-centers),slope])
if __name__=='__main__':
    for j in [40,60]:
        evaluate((j,901+j,True))
    print('medians over feasible planted draws: m trials attempts pivot |sum(center)-mu| |extra| frozen_error slope; count nonpositive slopes')
    q,z=.070824504921101,.60421354798795
    d=1/1.1;ga=1-q;t=d/ga;a=1-t;c=1-z
    print('limiting pivot %.8f, slope %.8f'%(t*.9*t/(t+a*c)*z*d*ga*q/ga/t,.1166292547208))
    for m,N in [(120,24),(240,24),(480,24),(960,16),(1920,8)]:
        with Pool(4) as pool:
            data=np.array(pool.map(evaluate,[(m,20270101+100*m+i,False) for i in range(N)]))
        print(m,N,*['%.7g'%x for x in np.median(data,axis=0)],sum(data[:,-1]<=0),flush=True)

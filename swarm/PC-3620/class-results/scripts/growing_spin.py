"""Test a second order phase and a moving transverse plane.

All labels and sums are integers. The small-transfer cutoff is increased
from 10^-6/R^2 to 0.1/R^2 unless specified. This exercises both sides
of the cutoff at modest mode count and wave length.
"""
import os
for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.integrate import solve_ivp
from wiener_transport import conv, anorm, star, norm, jets as small_jets


def jets(a, step, x):
    # Evaluate oscillations by repeated squaring on integer labels.  This
    # keeps multiplication of phases consistent even for a lattice step
    # of order 1e-10 near points of order 1e9.
    labels=np.array(list(a))
    if np.abs(labels).max()<1.e6:
        return small_jets(a,step,x)
    q=labels*step
    vals=np.array(list(a.values()))
    osc=np.ones(len(q),complex)
    for j in range(3):
        y=np.exp(1j*step*x[j])
        power=np.abs(labels[:,j])
        while power.max():
            use=(power%2)==1
            osc[use]*=np.where(labels[use,j]>0,y,y.conjugate())
            power//=2
            y=y*y
            y=y/abs(y)
    return (np.einsum('k,k...->...',osc,vals),
            np.einsum('k,ki,k...->i...',osc,1j*q,vals),
            -np.einsum('k,ki,kj,k...->ij...',osc,q,q,vals))



def run(R,theta=.1):
    b=R**-2
    mu=1+b
    n=np.array([3.,7.,11.])/np.sqrt(179.)
    r=np.sqrt(mu)
    k=r*n
    P=np.eye(3)-np.outer(n,n)
    d=theta*b
    T=R**5
    step=d/12.
    main=np.rint(np.array([[.8,.53,-.1],[-.52,.25,1.04],
                             [-.08,.06,.12]])/step).astype(int)
    main=np.vstack((main, main[0]+[1,1,0],
                      main[1]+[20,7,-2], main[0]+[1,0,-2]))
    f={}
    for m,t in zip(main,[.42,-.26,1.12,1.4,1.15,-2.7]):
        f[tuple(m)]=np.exp(1j*t)/12.
        f[tuple(-m)]=np.exp(-1j*t)/12.
    q=lambda m: step*np.array(m)
    D=lambda m: q(m)@(q(m)+2*k)
    g={m:q(m)*v/D(m) for m,v in f.items()}
    g11=conv(g,g,np.dot)
    g2={m:-q(m)*v/D(m) if any(m) else -v.real*n/(2*r)
         for m,v in g11.items()}
    den=lambda m: abs(D(m))/norm(q(m))
    assert all(den(m)>=.01/R for m in f)
    assert all(den(m)>=.01/R**2 for m in g2 if any(m))
    assert anorm(g)<20*np.log(100*R) and anorm(g2)<1.e6*R*np.log(100*R)**3
    assert abs(g11[0,0,0].imag)<1.e-13
    N=conv(f,{m:np.outer(k+q(m),u) for m,u in g.items()},
              lambda a,c:a*c/mu)
    H,B,C={},{},{}
    ident=0.
    herm=0.
    A={}
    for m,y in N.items():
        w=k+q(m)
        x=norm(q(m))
        left=y@P
        if x<.25:
            C[m]=w@left/(mu*(w@w))
            left-=mu*np.outer(w,C[m])
            assert norm(w@left)<1e-12
        if x<=d:
            H[m]=P@(y+star(N,m))@P/2.
            if any(m):
                A[m]=np.einsum('i,jk->ijk', q(m)/(n@q(m)),H[m])
                assert norm(q(m))/abs(n@q(m))<4/den(m)
                assert norm(A[m]*(n@q(m))-np.einsum('i,jk->ijk',q(m),H[m]))<1e-12
            herm+=norm(P@y@P-H[m])
            ident+=norm(left-H[m])
        else:
            B[m]=-left/D(m)
            assert norm(D(m)*B[m]+left)<1.e-12
            if x<.25:
                assert norm(k@B[m])<=x*norm(B[m])+1.e-11
    assert len(H)>1 and len(C)>len(H) and len(B)>len(C)
    assert ident/d<1e7 and herm/d<1.e6 and anorm(A)<1e4
    Bnorm=b*b*anorm(B)
    Blin=b*b*sum(norm(v)*norm(q(m)) for m,v in B.items())
    Bsq=b*b*sum(norm(v)*norm(q(m))**2 for m,v in B.items())
    Bproj=b*b*sum(norm(k@v) for v in B.values())
    assert Bnorm*R<1.e6/theta and (Blin+Bsq+Bproj)*R**3<1.e6
    print('R',R,'cut coefficient',theta,'residual/d, anti/d, primitive %.5g %.5g %.5g'%(
           ident/d,herm/d,anorm(A)))
    print(' scaled B, DB, D2B and longitudinal %.4g %.4g %.4g %.4g'%(
           Bnorm*R,Blin*R**3,Bsq*R**3,Bproj*R**3))

    e=np.cross(n,[1.,0.,0.])
    e/=norm(e)
    frame=np.array([e,np.cross(n,e),n])
    xv=(.14*frame[0]+.21*frame[1])/step
    t=min(T*.35,30/step)
    def evolution(tau):
        h,h1,h2=jets(H,step,xv+n*tau)
        return -1j*b*b/(2*r)*np.array([h,*(np.einsum('ia,apq->ipq',frame,h1)),
             *np.einsum('ia,jb,abpq->ijpq',frame,frame,h2).reshape(9,3,3)])
    def rhs(tau,arr):
        L=evolution(tau)
        z=arr.reshape(7,3)
        dz=(L[0]@z.T).T.copy()
        for i in range(2):
            dz[1+i]+=L[1+i]@z[0]
            for j in range(2):
                idx=3+2*i+j
                dz[idx]+=(L[4+3*i+j]@z[0]+L[1+i]@z[1+j]+L[1+j]@z[1+i])
        return dz.ravel()
    initial=np.zeros((7,3),complex)
    initial[0]=(frame[0]+1j*frame[1])/np.sqrt(2.)
    atol=2e-11*np.repeat([1,d,d,d*d,d*d,d*d,d*d],3)
    sol=solve_ivp(rhs,(0,t),initial.ravel(),atol=atol,rtol=2e-10,method='DOP853')
    assert sol.success
    y=sol.y[:,-1].reshape(7,3)
    z=y[0]
    L=evolution(t)
    z1=np.vstack((y[1:3],L[0]@z))
    z2=np.zeros((3,3,3),complex)
    z2[:2,:2]=y[3:].reshape(2,2,3)
    for j in range(3):
        z2[j,2]=z2[2,j]=L[0]@z1[j]+L[1+j]@z
    z1=frame.T@z1
    z2=np.einsum('ia,jb,ijp->abp',frame,frame,z2)
    x=xv+n*t
    h=jets(H,step,x)[0]
    assert norm(-2j*k@z1+b*b*h@z)<1e-12
    assert abs(norm(z)-1)<1e-8 and abs(k@z)<1e-10
    assert norm(h-h.conj().T)<1e-11
    assert norm(z1)*R**3<1e5 and norm(z2)*R**5<1e6
    # Compare against the integration-by-parts estimate in transverse directions.
    J=b*b*(anorm(H)+anorm(A))/(2*r)
    assert norm(y[1:3])<=2*J*(2+2*T*J)
    assert norm(y[3:])<=10*(d*J*(2+2*T*J)+J*(4*J*(2+2*T*J)+
                                        T*J*(4*J*(2+2*T*J)+d)))

    # Evaluate the full pointwise residual before the final cutoff.
    fval=jets(f,step,x)[0].real
    rho=mu+b*fval
    v,v1,_=jets(g,step,x)
    w,w1,_=jets(g2,step,x)
    log1=1j*(k+b*v+b*b*w)
    log2=1j*(b*v1+b*b*w1)
    sc=2*b**3*(v@w)+b**4*(w@w)
    assert abs(-np.trace(log2)-log1@log1-rho-sc)<1e-12
    b0,b1,b2=(u*b*b for u in jets(B,step,x))
    ch0,ch1,_=jets(C,step,x)
    Y=z+b0@z
    Y1=z1+np.einsum('ab,ib->ia',b0,z1)+b1@z
    Y2=(z2+np.einsum('ab,ijb->ija',b0,z2)+b2@z+
          np.einsum('iab,jb->ija',b1,z1)+np.einsum('jab,ib->ija',b1,z1))
    A2=(Y2+np.einsum('i,ja->ija',log1,Y1)+np.einsum('j,ia->ija',log1,Y1)
          +np.einsum('ij,a->ija',log2+np.outer(log1,log1),Y))
    DD=-np.einsum('ijj->i',A2)
    longitudinal=-1j*b*b*(log1*(ch0@z)+ch1@z+z1@ch0)
    E=Y-DD/mu+longitudinal
    residual=-np.einsum('iia->a',A2)-DD-rho*E
    res2=(-np.einsum('iia->a',Y2)-2*(log1@Y1)+sc*Y+
             b*fval*DD/mu-rho*longitudinal)
    G0=b*(np.outer(k,v)-1j*v1)@z
    assert norm(DD-G0)*R**3<1.e5
    assert norm(res2-residual)<1e-12 and norm(res2)*R**5<1.e6
    print(' scaled derivatives, G error, |E-z| and residual %.5g %.5g %.5g %.5g %.5g'%(
           norm(z1)*R**3,norm(z2)*R**5,norm(DD-G0)*R**3,norm(E-z),norm(res2)*R**5))

if __name__=='__main__':
    for R in (12,16,20,30):
        run(R)
    run(400,1.e-6)
    L=np.log(100.)
    assert (3/4)**8/8>0.01
    print('PASS')

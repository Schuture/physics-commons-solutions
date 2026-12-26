"""Maxwell frame along a vertical string. Compare a compressed physical
weight to the common scalar axial reference after the exterior correction."""
from axial_phase import np,norm,op
from scipy.linalg import eigh,block_diag
def power(A,t,v):
    e,U=eigh(A)
    return (U*((abs(e)+t)**v))@U.conjugate().T
def test(delta,u,k):
    q=.35*np.sqrt(delta)
    z=q*(np.arange(-int(2/q),int(2/q))+k)
    dif=np.rint((z[:,None]-z)/q)
    V=.35*(dif==0)+.11*(abs(dif)==1)+.08j*((dif==2)*1.-(dif==-2))
    f=u*u+z*z-1
    mask=abs(f)<.095
    J=np.eye(len(f))[:,mask]
    # The first transverse frame is constant, the second gives the cosine of a polar difference.
    den=np.hypot(u,z)
    C=(u*u+z[:,None]*z)/(den[:,None]*den)
    H=J.T@(np.diag(f)-delta*(C*V))@J
    A=np.diag(f)-delta*V
    eps=op(J.T@((C-1)*V)@J)
    K=J.copy().astype(complex)
    K[~mask]+=delta*(V@J)[~mask]/f[~mask,None]
    G=A@K-K@H
    r=op(G+(K-J)@H)/delta**2
    t=delta**2
    B=power(A,t,.5)@K@power(H,t,-.5)
    # Test physical transverse compression with the linear frame in LAYERED.
    F=np.diag(1/den)@J
    proj=np.vstack((np.diag(z),u*np.eye(len(z))))
    cost=op(proj@(F-K)@power(H,t,-.5))
    assert eps<delta and r<10 and op(B)<10 and cost<20
    return len(z),sum(mask),eps/delta,r,op(B),cost
def scaling():
    for Y in [10,120,1200,10000,2.e5,3.e6,1.e9]:
        K=1.+Y
        N=np.ceil(200*Y)
        assert N/(K*1.e5*Y)<.005
        # Core mass with a uniform grid of axial transfers on the exact sphere.
    for delta in [1.e-2,1.e-4,1.e-8]:
        a=np.linspace(0,1,100001)
        p=1/len(a)
        m=np.r_[np.sqrt(delta),np.geomspace(np.sqrt(delta),1,100)]
        c=max((a<=v).sum()*p/v for v in m)
        s=max((a<=v).sum()*p/np.sqrt(delta) for v in m if v<=3*np.sqrt(delta))
        print('delta',delta,'belt const %.6g central/sqrt(delta) %.6g'%(c,s))
        assert c<1.11 and s<3.2
if __name__=='__main__':
    print('delta   u    size   in   cosine/delta  weighted graph error ratio    weight norm    replacement')
    for d in [.02,.005,.001]:
        for u in [.01,.5,.98]:
            print('%.4g  %.4g  %4d  %3d  %.5g   %.5g    %.5g   %.5g'%(d,u,*test(d,u,.173)))
    scaling()
    print('PASS')

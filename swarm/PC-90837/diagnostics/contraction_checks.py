"""Relative-mean and compensated quadratic transfer estimates, small tori."""
import numpy as np
from free_checks import bump,lap,block_symbol
from numpy.linalg import norm
def test(L,m=9):
    n=L*m
    x=bump(L,(L-1)*.5)
    D=lap((n,n))
    D[0,0]=1.
    k=block_symbol(lap((n,n)),L)
    xhat=np.fft.fft(x,n)
    sym=xhat[:,None]*xhat[None,:]*np.tile(k,(L,L))/D
    sym[0,0]=L*L
    p=np.fft.ifft2(sym).real
    # p is P applied to delta at coarse origin
    Qp=(p.reshape(m,L,m,L)*x[None,:,None,None]*x[None,None,None,:]).sum(axis=(1,3))
    assert norm(Qp+np.fft.ifft2(k).real-np.eye(m)[:,0,None]*np.eye(m)[0,None,:])<1e-12
    assert abs(p.sum()/L**2-1)<1e-12
    def absrows(P):
        return abs(P).reshape(m,L,m,L).sum(axis=(0,2))
    dx=np.roll(p,-1,axis=0)-p
    dx2=np.roll(dx,-1,axis=0)-dx
    # (u(x+2)-u(x))^2 - 4(u(x+1)-u(x))^2 is affine compensated
    F=absrows(dx);G=absrows(dx2)
    p4=(F**4).sum()
    i2=(4*F*G+G**2).sum()
    print("L",L, "L*D",L*F.max(),"L^2*D2",L*L*G.max(),"L^2*P4",p4*L*L,"L*I2",L*i2)
    assert F.max()*L<50 and G.max()*L*L<500
    assert p4*L*L<1e4 and i2*L<1e5
def loggas():
    # For three labels with 1--2--3 conflicts
    xs=np.array([.001,-.0001+.0002j,.0005j])
    for closed in [False,True]:
        # seed intersects only vertex 2
        z=1.+xs.sum()+xs[0]*xs[2]
        if closed:
            za=(1.+xs[0])*(1.+xs[2])
            exact=.03*za
        else:
            za=z
            exact=z
        shifted=np.exp(np.log(z))*np.exp(np.log(za)-np.log(z))*(.03 if closed else 1.)
        print("inventory present",closed,"complex log reassembly error",abs(shifted-exact))
        assert abs(shifted-exact)<1e-13
if __name__=='__main__':
    for L in (4,8,16,32,64):test(L)
    loggas()

"""Even spatial cancellation for the strong (classical only) estimate."""
import numpy as np
from isolated_checks import fine_rows
from free_checks import lap,bump,block_symbol
def test(L,m=7):
    n=m*L
    x=bump(L,(L-1)*.5)
    D=lap((n,n))
    D[0,0]=1.
    k=block_symbol(lap((n,n)),L)
    xhat=np.fft.fft(x,n)
    sym=xhat[:,None]*xhat[None,:]*np.tile(k,(L,L))/D
    sym[0,0]=L*L
    p=np.fft.ifft2(sym).real
    void=lambda h: np.roll(p,-h,axis=0)-p
    row=lambda x: abs(x).reshape(m,L,m,L).sum(axis=(0,2))
    plus=void(1); minus=void(-1)
    grad=(plus-minus)/2
    hess=(plus+minus)/2
    # norm of tensor after subtraction of both the linear and cubic zero terms
    total=0
    for h in [1,-1,2,-2]:
        err=void(h)-h*grad-h*h*hess
        total+=abs(4 if abs(h)==1 else 1)*((h*h*row(hess)+row(err))**2+2*abs(h)*row(grad)*row(err)).sum()
    y=fine_rows(L,m)
    df=lambda h:np.roll(y,-h,axis=0)-y
    odd=abs(df(2)**2-4*df(1)**2).mean()*L*L
    even=abs(df(2)**2+df(-2)**2-4*(df(1)**2+df(-1)**2)).mean()*L*L
    print("L",L,"scaled sums without and with inversion",odd*L,even*L**2,
          "L^2 times majorant of symmetric packet",total*L**2)
    assert even<=total*1.000001
    assert L*L*total<2.e4
if __name__=='__main__':
    for L in (4,8,16,32,64,128):test(L)

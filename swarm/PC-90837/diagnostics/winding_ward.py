"""Additional checks of the aligned-spiral Hessian in XXXIV.1."""
from winding_checks import ground,ratio
import numpy as np
from math import pi,sin,cos
def run(b,n,k):
    r,p,E,g=ground(b,n)
    q=2*pi*k/n
    f,A,u,v=ratio(b,n,r,p,q,0)
    x=np.arange(n)
    D=b*A
    assert abs(u)<1.e-7
    assert np.max(np.abs(D@(np.exp(1j*q*x))-2*np.exp(1j*q*x)))<1.e-7
    assert np.max(abs(D@((-1.)**x)))<1.e-7
    P=-2*E/(n*b**2)-.5
    assert abs(A[0,1]*cos(q/2)**2-P-sin(q/2)**2)<1.e-7
    assert D[0].sum()>=2-1.e-8
    print("b,n,k",b,n,k,"row, Fourier",np.round(D[0],6),np.round(np.fft.fft(D[0]).real,6))
if __name__=="__main__":
    for b,n,k in [(2,6,1),(2,8,1),(2,10,1),(2,12,1),(4,6,1),(4,8,1),(1,10,2),(3,8,2)]:
        run(b,n,k)


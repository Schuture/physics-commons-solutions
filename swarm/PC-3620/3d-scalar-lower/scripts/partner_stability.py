"""Numerical small-parameter comparisons for the first-order system and its
perturbation in PARTNER.md. These do not certify spectral gaps."""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import eigh
from scipy.integrate import quad
from scipy.special import sici
from clip import K,tail
from frame import traj,pi
from math import sqrt

def kernel():
    # A'= K - unit point mass. On the positive axis A=-int_x^infty K.
    for x in np.geomspace(.0001,400,200):
        S=sici(x)[0]
        T=sici(2*x)[0]
        A=-((np.cos(x)-np.cos(2*x))/x+pi/2+S-2*T)/pi
        assert abs(A)<=min(3.,2./x**2)
    print('kernel primitive tests passed')

def sample(n):
    P=24*n
    m=4096
    s,t,q,_,_,B,_,_=traj(n,m,P)
    p=2*pi*np.fft.fftfreq(m)*m/P
    derivative=lambda v: np.fft.ifft(1j*p*np.fft.fft(v))
    F=lambda v:np.fft.fft(v)/m
    IF=lambda v:np.fft.ifft(v)*m
    assert max(abs(derivative(B)-q+B*B))<1.e-7
    M=2.6
    y=tail(q,.75/sqrt(n))[0]
    delta=IF((np.clip(2.-M*abs(p),0,1)-1)*F(y))
    A=IF(F(delta)/(1j*p+(p==0)))
    assert max(abs(derivative(A)-delta))<1.e-8
    assert max(abs(A))<=10*M*max(abs(y))
    assert max(abs(derivative(A+B)-q-delta+B**2))<1.e-7
    # Galerkin eigenvectors for both potentials
    for Delta in [np.zeros(m),delta]:
        D=B if max(abs(Delta))==0 else B+A
        V=q+Delta
        J=np.arange(-128,129)
        val,U=eigh(np.diag(p[J]**2)+F(V)[J[:,None]-J])
        L=max(max(abs(D)),max(abs(B)))
        H=0.
        W=0.
        Z=0.
        err=0.
        maxmult=0.
        for j in [0,1,2,5,12,18,24,32]:
            w=np.zeros(m,complex)
            w[J]=U[:,j]/sqrt(P)
            w=IF(w)
            # Shift energy to retain a nonzero residual
            E=val[j]+.001*(-1)**j/n
            k=sqrt(max(0,E))
            dw=derivative(w)
            r=(V-E)*w-derivative(dw)
            dv=dw-B*w
            scale=sqrt(P/m)
            norm2=lambda u:norm(u)*scale
            e=norm2(w)
            R=norm2(r)
            assert e<1.00001
            # elementary energy and norm of demodulated derivative
            assert abs(norm2(dw-D*w)**2+np.sum((B*B-(D*D))*abs(w)**2)*P/m
                       -E*e*e-np.vdot(w,r)*P/m)<1.e-8
            assert norm2(dw)<=(k+3*L)*e+sqrt(e*R)+1.e-9
            zb=norm2(IF((abs(p)-k)*F(w)))
            if k>=L:
                assert zb<=R/k+L*(e+norm2(dw)/k)+L*L*e/k+1.e-9
            else:
                assert zb<=norm2(dw)+k*e+1.e-9
            H=max(H,zb)
            # Multiplier on a window, using both signs
            ranges=16
            h=P/ranges
            avg=np.max(np.mean(abs(delta.reshape(ranges,-1))**2,axis=1))
            assert norm2(delta*w)**2<=4*avg*(e**2+h*h*zb**2)+1.e-9
            W=max(W,norm2(delta*w))
            # Bound on high piece for low test energy
            mask=abs(p)>1/(4*M)
            if E<=1/(100*M*M):
                wb=IF(F(w)*mask)
                b=20*M*M*(R+norm2(Delta*w)+norm2(B*dw)+norm2(B*B*w))+5*M*norm2(B*w)
                assert norm2(wb)<=b+1.e-9
                Z=max(Z,norm2(wb))
            if k>1/(10*M):
                for sign in [-1.,1.]:
                    z=w+1j*sign*dv/k
                    z1=derivative(z)+1j*sign*k*z
                    rhs=B*(w-1j*sign*dv/k)+sign*1j*(Delta*w-r)/k
                    err=max(err,max(abs(z1-rhs)))
                    # Integration operator applied to the translated term
                    c=F(Delta*w)
                    C=max(abs(F(Delta)))*sum(abs(F(w)))
                    assert max(abs(c))<=C+1.e-13
                    for a in P*2.**np.arange(-9,1):
                        b=(p+sign*k)*a/2.
                        mult=a*np.sinc(b/pi)*np.exp(1j*b)
                        assert sum(abs(mult)**2)<5*P*a
                        maxmult=max(maxmult,sum(abs(mult)**2)/(P*a))
                        assert norm2(IF(mult*c))<3*P*sqrt(a)*C+1.e-9
                    # high-frequency shell control by differences
                    hsum=0
                    coeff=F(z)
                    for N in 2.**np.arange(13):
                        u=(p+sign*k)*P/(2*pi)
                        inside=(abs(u)>=N)&(abs(u)<2*N)
                        colsum=sum(abs(coeff[inside]))
                        diff=norm2(IF(np.expm1(1j*u*pi/(2*N))*coeff))
                        assert colsum<=sqrt(2*N/P)*diff+1.e-9
        assert err<1.e-7
        print('n',n,'max shifted derivative, Delta w, high part of low w',H,W,Z)
        print('envelope identity error and squared multiplier sum ratio',err,maxmult)
if __name__=='__main__':
    kernel()
    for n in [4,8]:sample(n)

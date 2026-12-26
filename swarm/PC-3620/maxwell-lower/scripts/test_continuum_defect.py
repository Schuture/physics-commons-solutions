"""Numerical junction test for NOTES (7) and INDEX sections 4-5.
One gap, repeated background and a smooth phase of the boundary.
Uses Fourier collocation and a small cell, without the asymptotic
parameter choices. No validation of continuum truncation errors.
"""
from math import pi
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.integrate import solve_ivp, quad
from test_defect import ext

def run(m, points):
    # One interval J = [.5,1.5]. The exact angle trajectory gives the
    # potential W=-cos(phi) on one period, then repeat m times.
    def speed(phi):
        return 2*np.sqrt(1+0.5*np.cos(phi))
    T = quad(lambda phi: 1/speed(phi), 0, 2*pi, epsabs=1.e-13)[0]
    angles = solve_ivp(lambda x,p: speed(p), (0,T), [0.], method="DOP853",
                       t_eval=np.linspace(0,T,points+1), rtol=5.e-14,atol=5.e-14)
    assert abs(angles.y[0,-1]-2*pi)<1.e-11
    V=np.tile(-np.cos(angles.y[0,:-1]),m)
    n=m*points
    h=T/points
    L=m*T
    x=h*(np.arange(n)-n//2)
    I=slice(n//4,3*n//4)
    E=.575
    sigma=.004
    # Frequency on the physical cell is (2*pi*j+theta)/L.
    # Put its phase in the matrix, before compression in physical space.
    nu=np.fft.fftfreq(n)*n
    def H(theta):
        diag=((2*pi*nu+theta)/L)**2
        kern=np.fft.ifft(diag)
        phase=np.exp(1j*theta*x/L)
        out=kern[(np.arange(n)[:,None]-np.arange(n)[None,:])%n]
        out=phase[:,None]*out*phase.conj()[None,:]+np.diag(V)
        assert np.max(np.abs(out-out.T.conj()))<1.e-10
        return out
    A=H(0)
    assert np.max(abs(A.imag))<1.e-10
    z,v=eigh(A.real)
    print("periods, mesh, T, folded edges",m,points,T,z[m-1],z[m])
    assert abs(z[m-1]-.5)<2.e-7 and abs(z[m]-1.5)<2.e-7
    assert abs(np.sum(v[I,m-1]**2)-.5)<2.e-8
    K=(v[I]/(E-z))@v[I].conj().T
    assert eigvalsh(K)[-1]>.5/(E-z[m-1])-2.
    f,lamb,spacing=ext(K,8.,sigma)
    delta=np.zeros(n)
    delta[I]=1/(lamb-2*sigma*f)
    assert np.max(delta)<.12
    # Symmetric three-point smoothing tests stability of the chosen level.
    smooth=.8*delta+.1*(np.roll(delta,1)+np.roll(delta,-1))
    targets=[]
    print("phase, |K-K0|, raw level error, lower spacing, smoothed error, leakage")
    for angle in [0., .7, 2.1, pi]:
        B=H(angle)
        z,v=eigh(B)
        R=(v[I]/(E-z))@v[I].conj().T
        diff=np.max(abs(eigvalsh(R-K)))
        block=(m-2,m)
        raw,fields=eigh(B+np.diag(delta),subset_by_index=block)
        new=eigvalsh(B+np.diag(smooth),subset_by_index=block)
        # Leakage measured only at the outside ends of the big cell.
        leakage=np.linalg.norm(fields[abs(x)>7*L/16,1])
        print("%.4f %.5g %.5g %.5g %.5g %.5g" % (angle,diff,raw[1]-E,
                             E-raw[0],new[1]-E,leakage))
        targets.append(raw[1])
        assert diff<.01
        assert abs(raw[1]-E)<1.e-5 and E-raw[0]>.001 and raw[2]>1.49
        assert abs(new[1]-E)<.0002 and E-new[0]>.001 and new[2]>1.49
        assert leakage<.004
        for s in [-.0003,.0003]:
            D=(v[I]/(E+s-z))@v[I].conj().T+np.diag(2*sigma*f)
            shifts=eigvalsh(D,subset_by_index=(n//2-2,n//2-1))
            assert (shifts>lamb).sum()==int(s<0)
            assert (raw<E+s).sum()==2-int(s<0)
    print("spread of isolated levels on sampled phases",np.ptp(targets))

if __name__=="__main__":
    run(64,12)
    run(64,18)


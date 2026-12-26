"""Finite-size tests of the charge estimates. No spectral certificates."""
import numpy as np
from math import pi,log,exp
from scipy.special import eval_legendre
from scipy.linalg import eigh
from uv_checks import heisenberg
from scipy.special import logsumexp
import mpmath as mp
def quantum():
    for S in (.5,1):
        G={}
        for n in (4,6,8):
            D=int(2*S+1)
            H=heisenberg(S,n)
            v=np.arange(D**n)
            m=(n*S-sum(v//(D**j)%D for j in range(n))).astype(int)
            G[n]=[eigh(H[m==j][:,m==j].toarray(),eigvals_only=True) for j in range(int(S*n)+1)]
        theta=np.linspace(-pi,pi,71)
        for t in (.41,1.8,6.):
            P=[]
            for n,E in G.items():
                l=np.array([logsumexp(-t*e) for e in E])
                s=l.max()
                z=np.exp(l-s)
                g=z[0]+2*np.cos(theta[:,None]*np.arange(1,len(z)))@z[1:]
                assert g.min()>-1.e-10
                P.append((s,g))
                div=z[0]+2*z[1:].sum()
                q=lambda i:z[i]/div
                for i in range(1,len(z)):
                    low=exp(-t*(E[i][0]-E[0][0]))/(exp(t*E[0][0]+s)*div)
                    assert q(i)>=low*(1-1.e-9)
            a,b,c=[np.log(np.maximum(1.e-14,g))+s for s,g in P]
            print("theta secant slack",S,t,min(a+c-2*b))
            assert min(a+c-2*b)>-1.e-6
def row():
    # Four latitudes and twelve azimuths on each.
    u,w=np.polynomial.legendre.leggauss(4)
    t=2*pi*np.arange(12)/12
    xy=np.stack([np.cos(t),np.sin(t)],axis=1)
    Y=np.column_stack([np.tile(xy,(4,1))*np.repeat(np.sqrt(1-u*u),12)[:,None],np.repeat(u,12)])
    w=np.repeat(w/24,12)
    # One row spin. A finite rank positive kernel with axial symmetry.
    for b in (.9,3.,7.):
        V=(Y@Y.T)*b
        A=0; d=1
        for r in range(10):
            A=A+d
            d=d*V/(r+1)
        T=A*np.sqrt(w[:,None]*w[None,:])
        assert np.linalg.eigvalsh(T).min()>-1.e-9
        T/=np.linalg.eigvalsh(T)[-1]
        e=np.sqrt(w)
        assert np.linalg.norm(T@e-e)<.01
        e=np.linalg.eigh(T)[1][:,-1]
        Z=np.linalg.matrix_power(T,8)
        shifts=np.arange(48).reshape(4,12)
        four=np.fft.fft([np.trace(Z[np.roll(shifts,h,axis=1).ravel()]) for h in range(12)])/12
        assert max(abs(four.imag))<1.e-9 and min(four.real)>-1.e-9
        for j in [1,2,3]:
            vec=(Y[:,0]+1j*Y[:,1])**j*e
            ratio=(vec.conj()@(T@vec)).real/np.vdot(vec,vec).real
            assert four[j].real+1.e-10>=ratio**8
            print("row power",b,j,four[j].real,ratio**8)
    Q=np.linspace(-1,1,6000)
    # normalized smooth harmonic displacement in a single row
    for j in (1,2,6,10):
        ratio=(1-eval_legendre(j,Q[:-1]))/(1-Q[:-1])
        assert max(ratio)<j*(j+1)*.5+1.e-9
        print("Legendre quotient",j,max(ratio))
def binomial():
    mp.mp.dps=88
    for r in (mp.mpf("18.375"),mp.mpf("50.5")):
        for j in (1,2,4):
            d=mp.mpf("0.000000041")
            p0=1-2*d
            y=[p0+2*d*mp.cos(2*mp.pi*t/32) for t in range(32)]
            orig=sum(x**r*mp.cos(2*mp.pi*j*t/32) for t,x in enumerate(y))/32
            part=mp.binomial(r,j)*p0**(r-j)*d**j
            bound=(4*r*d)**(j+1)*2
            assert abs(orig-part)<=bound
            assert orig>part*mp.mpf(".99")
            print("power coefficient j,r,ratio to first",j,mp.nstr(r),mp.nstr(orig/part,14))
    for D in (1024,4096,16384):
        v=mp.sqrt(D);a=mp.mpf("1.7")
        q=10*mp.exp(-a*v)
        for j in (1,2,6):
            # Dyadic amplification to >=2j+2 multiples of D
            h=1
            while h<2*j+2:h*=2
            assert (4*q)**h*D**2<mp.exp(-a*j*v)
            print("amplification",D,j,h)
if __name__=="__main__":
    quantum()
    row()
    binomial()


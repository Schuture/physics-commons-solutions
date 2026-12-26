"""Tests of the index tuning by opposite cumulative variations."""
import numpy as np
from math import log,pi,sqrt
from collections import Counter
from test_polarization import periodic, solve_ivp, leggauss

def diff(m):
    return np.diff(m,prepend=0)
def conv(f,g):
    return np.convolve(f,g)[:len(f)]
def count(f,g,h):
    return conv(conv(f,g),h).sum()
def verify(M,H):
    rng=np.random.default_rng(817+M)
    j=np.arange(M+1)
    # Cumulative windings of a bulk lattice with the sqrt near-zero behavior
    m=np.rint(1000*M*np.sqrt((j+.38)/M)).astype(np.int64)
    f=diff(m)
    assert np.min(f)>400
    a=np.zeros_like(m)
    T=2; P=9
    unit=range((M+19)//20,M//10+1)
    ell=np.array(list(range(M//3,3*M//8+1)))
    a[:T]=1
    J=M//6
    a[J:J+P]=(-1)**j[J:J+P]
    # Instead of requiring coincident adjacent-band counts for the
    # small-size examples, adjust one local cumulative by the difference.
    sep=4
    chosen=np.array(list(unit)[::sep])
    v=m.copy()
    v[0]+=1-(f[0]%2)
    v[chosen]+=1-(f[chosen]-f[chosen-T])
    assert diff(v).min()>0
    mask=(j>=.14*M)&(j<=.24*M)
    cyc=(-1)**j*mask.astype(int)
    Fp,Fm=diff(v+cyc),diff(v-cyc)
    Ap=conv(a,diff(Fp))
    Am=conv(a,diff(Fm))
    assert np.all(abs(Ap[ell]-Am[ell])==8*P)
    F=Fp if abs(Ap[ell]).sum()>=abs(Am[ell]).sum() else Fm
    c=diff(F)
    assert c[0]%2 and np.all(conv(a,c)[chosen]==1)
    K0=count(f,f,F)
    # Index extension identity and parity
    u=np.zeros_like(m)
    u[M//2+1:]=rng.integers(-3,4,len(m)-M//2-1)
    K0+=2*conv(u,conv(f,F))[-1]
    test=[]
    for parity in [0,1]:
        a[M//2]=parity
        Kp=K0-conv(conv(a,a),c)[-1]
        S=conv(a,c)
        assert np.all(S[chosen]==1)
        test.append(Kp)
        for _ in range(8):
            b=np.zeros_like(a)
            b[M-chosen]=rng.integers(-1,2,len(chosen))
            b[M-ell]=rng.integers(-1,2,len(ell))
            one=f+diff(u+a+b)
            two=f+diff(u-a-b)
            expected=Kp-2*conv(b,S)[-1]
            assert min(np.min(one),np.min(two))>0
            # Fast check of cancellation using the difference from the base,
            # avoiding cubic counts at large M.
            assert count(one,two,F)==expected
    assert (test[0]-test[1])%2
    print("M, parity changes, unit coins, amplified sum / number",M,test[0]-test[1],len(chosen),float(abs(S[ell]).mean()))
    assert abs(S[ell]).mean()>=4*P

def exact_counts():
    # Small actual periodic flow from the grid tests. Check the two
    # winding numbers against a scalar finite-difference spectrum.
    f,L=periodic()
    M=3072
    phi=np.array([.63,1.3])
    t=L*np.arange(M)/M
    sol=solve_ivp(lambda t,y:f.velocity(y),[0,L],phi,t_eval=np.r_[t,L],method="DOP853",
                    rtol=1.e-12,atol=2.e-14,max_step=.07)
    w=(sol.y[:,-1]-phi)/(2*pi)
    W=np.array([f.V(y) for y in sol.y[:,:-1].T])
    hf=np.fft.fft(W)/M
    n=np.arange(-48,49)
    tc=(f.a+f.b)*.5
    for k in [0.,.13,.27,.5]:
        A=np.diag((2*pi*(n+k)/L)**2)+hf[n[:,None]-n]
        v=np.linalg.eigvalsh(A)
        counts=(v[:,None]<tc).sum(axis=0)
        assert np.max(abs(w-counts))<1.e-7
    print("grid windings, counts",w,counts)

def arithmetic():
    for M in [13,100,10000]:
        f=1/np.sqrt(np.arange(1,M+2))
        assert max(np.convolve(f,f)[:M+1])<6
    # integer interval fill by signed coins
    S={0}
    for coin in [1,1,1,4,7,8,19,35,64]:
        assert coin<=2*max(S)+1
        S={x+coin*y for x in S for y in [-1,0,1]}
        assert len(S)==2*max(S)+1
    print("signed sum interval",min(S),max(S))
    assert (6*sqrt(2))**3<1.e3 and (.03*sqrt(.3))**3>1.e-6
    assert 1.e9*(1.e30+4.)/(1.e58)<1.e-15
    assert 1.e30*(1.e-4)**2*.01>1.e11
    assert 4*4e-2*1.e120>2.e20
    assert 20*10000**2<1.e10
    assert (.04**2/1.e11)/4>1.e-15
    assert 6*1.e18<1.e20
    assert .5/20>.01 and 2*200<1.e3
if __name__=='__main__':
    exact_counts()
    arithmetic()
    for M in [600,900,1200]:
        verify(M,20)

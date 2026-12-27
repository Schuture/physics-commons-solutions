"""Resolution and normalization checks for the angular-momentum solver."""
import numpy as np
from scipy.special import hankel1
from multipole import (row,static_table,ewald_regular,flux_matrices,angular,
                       volume,scaled_coefficient,windows,pi)
from stack import combined,series_coeff
from stack_samples import tables,press,small_prediction

def ewald(d):
    rng=np.random.default_rng(294110+d)
    x=rng.uniform(-.29,.29,(12,d));x[:,-1]=rng.uniform(.12,.3,12)
    for k in [.01,.93,2.99]:
        z=ewald_regular(x,k)
        G,a,_=flux_matrices(x,k,70)
        ref=np.exp(1j*x[:,:-1]@G.T-x[:,-1:]*a)@(.5/a)
        r=np.linalg.norm(x,axis=1)
        ref-=.25j*hankel1(0,k*r) if d==2 else np.exp(1j*k*r)/(4*pi*r)
        print('Green external Fourier d,k,max err',d,k,max(abs(z-ref)))
        assert max(abs(z-ref))<2.e-12
    n,w,Y,D,l=angular(d,9,12)
    f=Y.conj().T@(w[:,None]*Y)
    g=sum(v.conj().T@(w[:,None]*v) for v in D.transpose(2,0,1))
    err1=np.max(abs(f-np.eye(len(l))))
    err2=np.max(abs(g-np.diag(l*(l+d-2))))
    print('surface harmonic projection and gradient max errors',err1,err2)
    assert err1<2.e-13 and err2<1.e-10

def refine(d,r):
    print('Maxwell static d',d)
    gaps=[]
    for L,g,H,R in [(3,6,3,2),(5,9,4,2),(7,11,5,2),(9,12,5,2),(7,11,5,3)]:
        tab,a,b=static_table(d,r,7.,L,g,H,R)
        print('  L,g,H,R %d %d %d %d aligned %.13f alt %.13f gap %.11g m² %.11g S %.10g gamma/k² %.10g'%(
           L,g,H,R,1+a,1+b,b-a,1+np.mean(tab),scaled_coefficient(tab),
           scaled_coefficient(tab)/(8*(1+np.mean(tab)))),flush=True)
        gaps.append(b-a)
    assert min(gaps)>0 and abs(gaps[-2]/gaps[-1]-1)<1.e-7
    for k in (.12,.06,.03,.015):
        rows,P=row(d,r,k,7.,6,10,3,'E')
        tb,_=windows(rows,P,2)
        a=-tb[0,1,0]/k
        b=-tb[10,1,0]/k
        print('  k %.4f aligned %.12f alt %.12f dynamic gap %.9g relative %.5g'%(
           k,a,b,b-a,(b-a)/gaps[-1]-1))
    assert abs((b-a)/gaps[-1]-1)<.001

def reflection(d,r,pol):
    k=.93
    ref=series_coeff(d,r,k,pol)[0]
    values=[]
    for contrast in [-.003,.003]:
        rows,P=row(d,r,k,contrast,6,10,4,pol)
        X=combined(rows,[0,0]);Y=combined(rows,[0,1])
        sign=-1 if (pol=='E' and d==2) else 1 # H to E reflected amplitude
        values.append(sign*(X[0][0,0]-Y[0][0,0])/(2j*k*contrast**2*np.exp(2j*k)))
    err=abs(np.mean(values)/ref-1)
    print('two-row reflection d pol leading finite-difference relative',d,pol,ref,np.mean(values),err)
    assert err<.0003

def boundary(d,r,pol,k,chi):
    rng=np.random.default_rng(3941+d)
    b=rng.integers(0,2,256,dtype=np.int8)
    print('d,pol,k,contrast',d,pol,k,chi,flush=True)
    direct=[]
    for L,g,H,R in [(4,7,2,1),(6,10,3,2),(8,12,3,3),(9,13,4,2)]:
        rows,P=row(d,r,k,chi,L,g,H,pol)
        T,det=tables(rows,P,R)
        mu,theta,diag=small_prediction(T[0])
        # Direct finite scattering composition, including all evanescent paths.
        s=combined(rows,b)
        truth=s[2][0,0]
        power=abs(truth)**2+abs(s[0][0,0])**2
        direct.append(truth)
        ret=press(np.r_[b[-R:],b,b[:R]],T,mu,1)[0]
        t=ret[3]+1j*ret[4]
        er=abs(t-truth)
        print('  L,g,H,R=%d,%d,%d,%d flux err %.3g t=(%.10g,%.10g) window err %.4g diagnostic %.8g'%(
            L,g,H,R,abs(power-1.),truth.real,truth.imag,er,diag),flush=True)
        assert abs(power-1.)<1.e-6
        if R==3:
            assert er<.001
    print('  last two direct calculations absolute t difference',abs(direct[-1]-direct[-2]))
    assert abs(direct[-1]-direct[-2])<.001

if __name__=='__main__':
    r=.226
    for d in [2,3]:
        ewald(d)
        refine(d,r)
        for pol in ['E','scalar']:
            reflection(d,r,pol)
            boundary(d,r,pol,.56,7.)
            k=2.25 if pol=='E' else (2.625 if d==2 else 2.125)
            boundary(d,r,pol,k,40.)
    print('All angular-momentum tests passed. Empirical checks only.')

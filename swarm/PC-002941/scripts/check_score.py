"""Finite chart integration for the second-difference score of Section 4X.
No unit-amplitude projection of cube proposals. We sample the uniform
section by rejection from its Euclidean circum-ball, then weight it by
the exact change of positions Jacobian evaluated by Fourier sums.
"""
import numpy as np
import math
from scipy.linalg import null_space
from stealth import cutoff
n=8
a=.006
M=131072
seed=2941928
rng=np.random.default_rng(seed)
j=np.arange(n)
t=2*np.pi*np.fft.fftfreq(n)
phase=np.exp(-1j*t[:,None]*j)
L=abs(t)<=1.
Q=null_space(np.concatenate([phase[L].real,phase[L].imag]),rcond=1.e-10)
filt=cutoff(t)
d=Q.shape[1]
D=-1j*t[:,None]
# Change with wavelengths in the high arc.
v=np.fft.ifft((~L).astype(float)).real
z=.32*v
assert abs(phase[L]@z).max()<1.e-11
def sample():
    while True:
        X=rng.normal(size=(8192,d))
        X*=((np.sqrt(n)*rng.random(len(X))**(1/d))/np.linalg.norm(X,axis=1))[:,None]
        Y=X@Q.T
        yield Y[np.max(abs(Y),axis=1)<=1]
# Taylor multipliers for solving the fixed point. The exact expm1
# expression is evaluated for the determinant and checked for the map.
ker=[]
for k in range(2,9):
    ker.append(np.fft.ifft(phase*(filt[:,None]*D**(k-1)),axis=0).real.T/math.factorial(k))
def solve(Y):
    c=a*Y.copy()
    for _ in range(9):
        s=np.zeros_like(c)
        m=c
        for A in ker:
            m=m*c
            s+=m@A
        c=a*Y-s
    cc=c[:,None,:]
    e=np.expm1(D*cc)
    jaco=np.eye(n)+np.fft.ifft(filt[:,None]*phase*e,axis=1).real
    w=1/np.linalg.det(jaco)
    mode=np.divide(e,D,out=np.zeros_like(e),where=D!=0.)
    mode[:,0]=c
    chk=c+np.fft.ifft(filt*np.sum(phase*(mode-cc),axis=2),axis=1).real-a*Y
    assert np.max(np.abs(chk))<1.e-14
    assert w.min()>.97 and w.max()<1.03
    # (4X.7) integrated by an exponential series. Subtract the value at c=0.
    q=t[1]
    P=-1j*q*c
    res=(c/a)**2*sum(2*P**k/(math.factorial(k)*(k+2)) for k in range(7))
    B=np.exp(-1j*q/2)*res@phase[1]
    return B,w
def feasible(X):
    return np.max(abs(X),axis=1)<=1
F=sample()
def chunk(Y):
    B,W=solve(Y)
    A=feasible(Y+z)&feasible(Y-z)
    S=-2*A.astype(float)
    L2=-2*B
    for sign in (-1,1):
        x=Y+sign*z
        H,V=solve(x)
        L2+=H
        S+=(V/W)*feasible(x)*feasible(Y+2*sign*z)
    op=np.exp(.5j*t[1])
    return np.array([W, W*A,W*S,W*S**2,W*abs(B)**2,W*S*B*op,W*A*L2*op])
def main():
    print("seed n dimension a samples",seed,n,d,a,M)
    Z=[];k=0
    while k<M:
        y=next(F)[:M-k]
        Z.append(chunk(y))
        k+=len(y)
    z=np.concatenate(Z,axis=1)
    mass=z[0].real.mean()
    u=z/mass
    m=u.mean(axis=1)
    print("mean weight, accepted fraction, score mean, score variance",mass,*m.real[1:4])
    e=(u[5]-u[6]).std(ddof=1)/np.sqrt(M)
    print("score identity: left, right, difference, complex standard error",m[5],m[6],abs(m[5]-m[6]),e)
    print("Cauchy bound check",abs(m[5])**2,(m[3]*m[4]).real)
    print("squared primitive response predicted at zero, rescaled",2*np.fft.fft(zshift()**2)[1])
    assert abs(m[5]-m[6])<=5*e
    assert m[6].real>0 and m[5].real>0 and abs(m[2])<.03
    assert abs(m[5])**2<=(m[3]*m[4]).real
def zshift():
    return z
if __name__=="__main__":main()

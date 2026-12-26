"""Energy-current continuity, alternating transfer and response. Numerical only."""
import numpy as np
from scipy.linalg import solve, eig
from scipy.special import zeta
from spin import H, ground, marshall, bits, coo_matrix, V, opnorm
from bethe import roots
from auxiliary import loc
from math import pi

TINF=(1-1.5*zeta(3))/4
EINF=.25-np.log(2)
def bond(n,i):
    s=np.arange(1<<n)
    j,k=i%n,(i+1)%n
    b=bits(n)
    t=s+0
    t[b[:,j]!=b[:,k]] ^= (1<<(n-j-1))+(1<<(n-k-1))
    return coo_matrix((-np.ones_like(s), (t,s)),shape=(len(s),)*2).tocsr()

def comm(x,y):
    return x@y-y@x

def currents(n):
    b=[bond(n,i) for i in range(n)]
    h=[-.5*x for x in b] # dropped -I/4, constant
    j=[.25j*comm(b[i-1],b[i]) for i in range(n)]
    t=[(comm(b[i-1],comm(b[i],b[(i+1)%n]))-2*b[i])/8 for i in range(n)]
    return b,h,j,t

def transfer(n,z):
    # column i uses (+/- z) at u=0 on output bond i-1
    m=np.eye(2).reshape(2,2,1,1)
    d=0*m
    for i in range(n):
        r=(-1)**(i-1)*z
        l=loc(r)
        k=loc(1)-loc(0)
        def mul(m,l):
            l=l.reshape(2,2,2,2).transpose(0,2,1,3)
            return np.einsum('abij,bckl->acikjl',m,l).reshape(2,2,2**(i+1),2**(i+1))
        d=mul(d,l)+mul(m,k)
        m=mul(m,l)
    g=marshall(n)
    r=(d[0,0]+d[1,1])@np.linalg.inv(m[0,0]+m[1,1])
    return g[:,None]*r*g[None,:]

def check(n):
    b,h,j,t=currents(n)
    err=[]
    for i in range(n):
        assert (1j*comm(H(n),h[i])-j[i]+j[(i+1)%n]).nnz==0
        assert (1j*comm(H(n),j[i])-t[i-1]+t[i]).nnz==0
    q=sum(b).toarray()
    d1=sum((-1)**i*comm(b[i],b[(i+1)%n]) for i in range(n)).toarray()
    d2=sum(2*b[i]-b[i]@b[(i+1)%n]@b[i]-(8*t[i]+2*b[i]) for i in range(n)).toarray()
    delta=.001
    qp,qm=transfer(n,delta),transfer(n,-delta)
    rp,rm=transfer(n,delta/2),transfer(n,-delta/2)
    err+=[opnorm(transfer(n,0)-q),opnorm((4*(rp-rm)-(qp-qm)/2)/(3*delta)-d1),
          opnorm((16*(rp+rm-2*q)-(qp+qm-2*q))/(6*delta**2)-d2)]
    assert max(err)<1e-7
    for k in range(2):
        sel=np.flatnonzero(bits(n).sum(axis=1)==n//2-k)
        val,P=np.linalg.eigh(q[np.ix_(sel,sel)])
        psi=np.zeros(2**n)
        psi[sel]=P[:,-1]
        coeff=-4*n*(psi@(t[0]@psi))
        pert=sum((-1)**i*(b[i]@psi) for i in range(n))/2
        assert np.linalg.norm(q@pert+d1@psi-val[-1]*pert)<1.e-11
        assert abs(psi@(d1@pert+d2@psi)-coeff)<1.e-10
        top=eig(qp[np.ix_(sel,sel)],right=False).real.max()
        small=eig(rp[np.ix_(sel,sel)],right=False).real.max()
        err.append(abs((16*(small-val[-1])-(top-val[-1]))/(3*delta**2)-coeff))
        assert err[-1]<2.e-6
    return err

def derivative(n,k):
    x=roots(n,k)
    s=2/(pi*(1+4*x*x))
    ds=-16*x/(pi*(1+4*x*x)**2)
    kernel=1/(pi*(1+(x[:,None]-x[None,:])**2))
    fp=n*s-kernel.sum(axis=1)
    rho=.5/np.cosh(pi*x)
    lower=np.min(fp/(n*rho))
    assert lower>.04
    G=np.diag(fp)+kernel
    dx=solve(G,n*ds/2,assume_a='pos')
    w=-pi/2*np.tanh(pi*x)
    defect=fp*(w-dx)
    stress=(1-2*pi*ds@dx/n)/4
    energy=.25-pi*s.sum()/n
    if n<=10:
        sel=np.flatnonzero(bits(n).sum(axis=1)==n//2-k)
        en,v=np.linalg.eigh(H(n)[sel][:,sel].toarray())
        psi=np.zeros(1<<n)
        psi[sel]=v[:,0]
        assert abs(energy-en[0]/n)<1e-12
        assert abs(stress-psi@(currents(n)[3][0]@psi))<1e-10
    scale=np.log(n)**2
    trace=n*n*scale*(stress-TINF-V**2*(energy-EINF))
    return lower, np.max(abs(defect))*np.log(n)**1.5, n*n*(stress-TINF),trace

if __name__=='__main__':
    print("N  errors in D(0), D'(0), D''(0)/2, and two eigenvalue coefficients")
    for n in [4,6,8]:
        print(n," ".join(f"{a:.5g}" for a in check(n)))
    print("k N min F'/(N rho)  max |W_i| log^1.5  N^2 stress offset   N^2 log^2 trace offset")
    for k in range(2):
        for n in [4,6,8,10,16,32,64,128,256,512,1024]:
            vals=derivative(n,k)
            print(k,n," ".join(f"{a:.8f}" for a in vals))
    print("PASS")


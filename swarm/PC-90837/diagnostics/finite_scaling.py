"""LIII. Finite tests of reconstruction, interpolation and the rank argument."""
import numpy as np
import mpmath as mp
from itertools import product
from math import log
mp.mp.dps=95

def P(n,t):
    return 2*F(n,t)-F(n,2*t)
def Q(n,t):
    return 2*F(n,t)-F(2*n,t)
def R(n,t):
    return F(n,t)+t*E(n)
def D(n,t):
    return 4*F(n,t)-F(2*n,2*t)
def test(a,tau):
    worst=0
    for n in range(2*a,8*a,2):
        for j in range(8,25):
            y=j*tau/4
            B=D(a,tau)
            def grid(t):
                for k in (n,2*n):
                    assert P(k,t)<=2*(k/a+2)*B+mp.mpf('1.e-80')
                    assert Q(k,t)<=2*(t/tau)*B+mp.mpf('1.e-80')
            grid(y);grid(2*y)
            s=sum(mp.mpf(2)**(-i-1)*P(n,2**i*y) for i in range(8))
            assert 0<=R(n,y)-s+mp.mpf("1.e-75")<=R(n,y)/256+mp.mpf("1.e-70")
            delta=E(2*n)-2*E(n)
            assert abs(y*delta-Q(n,y)+2*R(n,y)-R(2*n,y))<mp.mpf("1.e-44")
            assert 0<=y*delta<=D(n,y)+mp.mpf('1.e-60')
            # Keep the linear term when the varied direction is transverse.
            p_space=(abs(P(a,y))+4*Q(a,y)+2*Q(a,2*y))*2/a
            p_time=2*(P(n,tau)+P(n,tau))*(tau/4)/tau
            if n==8 and tau==mp.mpf('0.2') and j==8:
                wrong=(2*Q(a,y)+Q(a,2*y))*2/a
                r0=abs(P(n+2,y)-P(n,y))
                print("transverse increment",float(r0),"without linear term",float(wrong),"full",float(p_space))
                assert r0>1 and wrong<.04
            q_space=8*Q(a,y)/a
            q_time=(abs(Q(n,tau))+4*P(n,tau)+2*P(2*n,tau))*(tau/4)/tau
            for r,b in [(abs(P(n+2,y)-P(n,y)),p_space),
                        (abs(P(n,y+tau/4)-P(n,y)),p_time),
                        (abs(Q(n+2,y)-Q(n,y)),q_space),
                        (abs(Q(n,y+tau/4)-Q(n,y)),q_time)]:
                assert r<=b+mp.mpf('1.e-60'), (n,j,y,r,b,p_space,p_time,q_space,q_time)
                worst=max(worst,float(r/b))
    print("seed",a,float(tau),"defect",float(D(a,tau)),"worst quotient",worst)
def block():
    # first three odd octahedral functions.  Constant row orientation is a slow variable.
    sides=np.concatenate((np.eye(3),-np.eye(3)),axis=0)
    rows=sides[np.array(list(product(range(6),repeat=2)))]
    x=rows.reshape(-1,6)
    h=np.sum((rows-np.roll(rows,1,axis=1))**2,axis=(1,2))
    b=3.
    T=np.exp(b*(x@x.T-2-(h[:,None]+h[None,:])/4))
    l,V=np.linalg.eigh(T)
    T/=l[-1]; l/=l[-1]
    e=V[:,-1]
    # normalized linear functions with a norm bound sqrt(3) in this example
    f=np.sqrt(3)*rows[:,0,:]
    B=2
    M=np.linalg.matrix_power(T,B)
    A=[np.diag(g)@M for g in f.T]
    C=np.array([[e@a@M@c@e for c in A] for a in A])
    assert np.linalg.norm(C-np.eye(3),2)<.25
    fmax=np.sqrt(3)
    for j in range(1,4):
        m=np.linalg.norm(C[:j,:j]-np.eye(j),2)
        assert 1-m<=j*fmax**2*l[-1-j]**B+1.e-10
        print("rank",j,"bound",(1-m)/(j*fmax**2),"actual",l[-1-j]**B)
    for w in [2,4,8,16]:
        p=2*log(sum(l**w))-log(sum(l**(2*w)))
        assert p>=log(1+3*(1/(6*3))**(w/B))
        print("height",w,"purity defect",p)
def multiplicity():
    # finite sums at the level of positive weights with many nearly equal levels
    for x in [1024,4096,16384]:
        energy=[2+i*i/x**2 for i in range(4*x)]
        t=x**.55
        u=2*log(x)
        # after factoring out e^(-t g1)
        rat=sum(np.exp(-t*(np.array(energy)-2)))
        for j in [1,3,10]:
            assert rat>=j
            bound=(2*t-log(rat-(j-1)))/(t-u)
            assert energy[j-1]<=bound
        print("width",x,"ratio",rat,"upper on tenth",bound,"actual",energy[j-1])
if __name__=="__main__":
    # The transfer on a commuting two-symbol chain has eigenvalues 1+u and exp(-t/2)-u.
    def F(n,t):
        k=mp.exp(-t/2)
        u=2*k**6/(mp.sqrt((1-k)**2+4*k**6)+1-k)
        return n*mp.log1p(u)+mp.log1p(((k-u)/(1+u))**n)
    def E(n):return mp.mpf(0)
    for tau in [mp.mpf(".2"),mp.mpf("1.5"),mp.mpf(4)]:
        test(4,tau)
    block()
    multiplicity()


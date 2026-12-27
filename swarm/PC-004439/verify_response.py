#!/usr/bin/env python3
"""Pinching response, unitary conjugations and a rank test on finite matrices."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm,svd
from scipy.linalg import expm
from verify_sensitivity import spectrum,minsep
from verify_encoder import basis,project,dense
from verify_pulses import rand_her,local
from verify_tangents import X,Y,Z
from math import exp,log,pi
seed=443932
rng=np.random.default_rng(seed)
def response(U,A,O):
    z,Q=spectrum(U)
    result=np.zeros_like(U)
    for i,x in enumerate(Q.T):
        f=np.zeros(len(z),complex)
        mask=np.arange(len(z))!=i
        f[mask]=-1j*z[i]*(Q.conj().T@A@x)[mask]/(z[i]-z[mask])
        r=Q@f
        dp=np.outer(x,r.conj())+np.outer(r,x.conj())
        P=dense(x)
        result=result+dp@O@P+P@O@dp
    return result
def pinch(U,O):
    return project(spectrum(U)[1],O)
def diff(a,b):
    return a@b-b@a
def tests():
    worst=np.zeros(9)
    for d in (2,4,8):
        for i in range(20):
            U=basis(d)
            eta=min(1.,minsep(spectrum(U)[0]))
            A,F,O=(rand_her(d) for _ in range(3))
            h=eta**2*.0004
            V,Q=expm(-1j*h*A)@U,expm(1j*h*A)@U
            x=response(U,A,O)
            sol=pinch(U,O)
            deriv=(pinch(V,O)-pinch(Q,O))/(2*h)
            err=norm(pinch(V,O)-sol-h*x,2)
            worst[0]=max(worst[0],norm(x-deriv,2))
            worst[1]=max(worst[1],norm(x,2)*eta/(16*d))
            worst[2]=max(worst[2],err*eta**2/(500*d*h*h))
            worst[3]=max(worst[3],max(0.,eta-minsep(spectrum(V)[0]))/(2*h))
            worst[4]=max(worst[4],norm(response(U,A+.38*F,O)-x-.38*response(U,F,O),2))
            y=response(U,F-U@F@U.conj().T,O)
            w=-1j*diff(F,sol)+1j*pinch(U,diff(F,O))
            worst[5]=max(worst[5],norm(y-w,2))
            T=expm(-1j*h*F)
            worst[6]=max(worst[6],norm(pinch(T@U@T.conj().T,O)-T@pinch(U,T.conj().T@O@T)@T.conj().T,2))
            # nested boxes with a product environment: exact comparison
            R=basis(2)
            big=np.kron(U,R)
            p=lambda M: np.kron(M,np.eye(2))
            worst[7]=max(worst[7],norm(p(x)-response(big,p(A),p(O)),2))
            # test a non-tensor perturbation and the derivative comparison
            P=expm(-1j*.001*rand_her(2*d))@big
            lam=min(eta,minsep(spectrum(P)[0]))
            b=min(h,lam/12)
            big_shift=expm(-1j*b*p(A))@P
            delta=lambda t: norm(pinch(t,p(O))-p(pinch(expm(-1j*b*A)@U if t is big_shift else U,O)),2)
            ub=(delta(big_shift)+delta(P))/b+500*3*d*b/lam**2
            worst[8]=max(worst[8],norm(response(P,p(A),p(O))-p(x),2)/ub)
    print("derivative error and bound ratio, Taylor, gap, linearity, two conjugation identities,"
          " product and perturbed-box comparison",worst)
    assert worst[0]<2.e-5 and max(worst[4:8])<1.e-9 and max(worst)<1.000001

def ranks():
    worst=np.zeros(5)
    for n in (1,2,3,4):
        d=2**n
        W=basis(d)
        O0=np.kron(X,np.eye(d//2))
        # O has a nonzero off-diagonal entry for each value of the spectator labels.
        a=np.linspace(.1,1.,d//2)
        O=np.kron(X,np.diag(a))
        E=lambda M: np.diag(M.diagonal())
        F=np.array([[0,1],[0,0]])
        commutators=[]
        for i in range(d//2):
            P=np.zeros((d//2,d//2))
            P[i,i]=1.
            Y=np.kron(F,P)
            c=E(diff(Y,O))
            worst[0]=max(worst[0],norm(c-a[i]*np.kron(Z,P),2))
            commutators.append(c.diagonal())
        s=svd(np.array(commutators),compute_uv=False)
        print("spins",n,"commutator image rank",sum(s>1.e-8),"min %.5g"%min(s))
        # Rank-preserving matrix path, using its moving basis
        for _ in range(5):
            A,B=basis(d),basis(d)
            P=np.zeros((d,d))
            P[0,0]=1.
            D=rand_her(d)
            L=rand_her(d)
            M=A@P@B
            x=B.conj().T[:,-1]
            dx=-1j*(L@M+M@D)
            worst[1]=max(worst[1],norm(M@x))
            worst[2]=max(worst[2],norm((np.eye(d)-A@P@A.conj().T)@dx@x))
            h=.001
            Y=expm(-1j*h*L)@M@expm(-1j*h*D)
            worst[3]=max(worst[3],norm(Y@x/h-dx@x)/(2*h))
            worst[4]=max(worst[4],norm((np.eye(d)-A@P@A.conj().T)@Y@x/h)/(2*h))
    print("cylinder and rank identities, difference quotient and image ratios",worst)
    assert max(worst[:3])<1.e-11 and max(worst)<1.00001
def rates():
    K=100.
    a=1/(1.e4*K)
    p=(1/(32*K))*(1/(1.e4*K))/(2*K)
    T=1.e14
    r=100.
    ratio=(5*log(2)/T+10*p+log(1000)/(r*T))/(a/1000.)
    assert ratio<1.
    other=[.10/(1/4-1/8),.10/(1/8-1/1000),.03*a/.25]
    print("dimension versus derivative margin, two difference and locality ratios",ratio,*other)
    assert max(other)<1
if __name__=="__main__":
    print("seed",seed)
    tests()
    ranks()
    rates()

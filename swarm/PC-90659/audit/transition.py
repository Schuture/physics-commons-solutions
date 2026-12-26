"""Test the determinant polynomial against the full even graph formula.
X,Y,H,C,P need not be translation invariant. Vary both spin conventions,
include d=3 as a check on the symbolic multiplicity parameter.
"""
import numpy as np
from math import pi,sqrt
from graph import close

rng=np.random.default_rng(61475)
tr=np.trace
worst=np.zeros(4)
for d in (1,2,3):
    a=1/d
    for n,m in [(1,1),(3,2),(5,3),(12,17)]:
        I=np.eye(n)
        for j in range(30):
            H=rng.normal(size=(n,n))
            H=H+H.T
            H-=tr(H)/n*I
            C=rng.normal(size=(m,n))
            P=rng.normal(size=(m,m))
            P=P+P.T
            U=np.block([[H,C.T],[C,P]])
            X,Y=[rng.normal(size=(m,n))/sqrt(m+n+1) for _ in range(2)]
            K=np.linalg.solve(I+a*Y.T@X,Y.T)
            L=P@X-X@H
            F=X@C.T@X
            G=C.T@X
            x=tr(G)
            ell=lambda T:tr(K@T)
            base= -d*(x-ell(C))**2+tr(K@C@K@C)
            remainder=tr(C.T@F)+2*(x-ell(C))*ell(F)-a*ell(F)**2
            remainder+=2*ell(X@H@H-C@C.T@X-P@X@H)-2*a*ell(X@C.T@F)
            remainder+=2*a*tr(K@C@K@F)+a*a*tr(K@F@K@F)
            remainder+=ell(L)**2-a*tr(K@L@K@L)
            expected=base+remainder
            prob=[]
            for z in (1j*sqrt(a),-1j*sqrt(a)):
                top=np.vstack([I,z*X])
                bot=np.hstack([I,-z*Y.T])
                B=np.linalg.solve(bot@top,bot@U@top)
                worst[0]=max(worst[0],close(B,H+a*K@L+z*(G-K@C-a*K@F)))
                norm=max(1,np.linalg.norm(B)*sqrt(d))
                ts=np.exp((2j*pi/64)*np.arange(64))/norm
                pol=np.linalg.det(I+ts[:,None,None]*B)**d
                coeff=np.fft.fft(pol)/64
                worst[1]=max(worst[1],close(norm*coeff[1],d*tr(B)))
                answer=2*coeff[2]*norm**2
                worst[2]=max(worst[2],close(answer,(d*tr(B))**2-d*tr(B@B)))
                prob.append(answer+d*tr(H@H))
            worst[3]=max(worst[3],close(np.mean(prob),expected))
    print("checked d =",d,"using 120 examples")
print("max errors for transition, first and second derivatives, even sea-subtracted formula")
print(worst)


"""Uniform operator estimates without angular density hypotheses."""
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(1937)
pi=np.pi

def phase(p):
    z=p[:,0]+1j*p[:,1]
    return z*z/abs(z)**2

def band_test():
    mx=0.
    for n in [12,31,80]:
        for epsilon in [.001,.05,.19,.8,1.5]:
            ang=rng.uniform(0,2*pi,n)
            z=np.exp(1j*ang)
            t=(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))*(abs(z[:,None]-z)<=epsilon)
            c=t*(z[:,None]-z)
            ratio=norm(c,2)/(epsilon*norm(t,2))
            mx=max(mx,ratio)
    print("largest commutator ratio to phase range times norm",mx)
    assert mx<=12
def norm_test():
    mx=np.zeros(6)
    for n in [20,40,75]:
        for h in [.0001,.06,.22,.7]:
            for eta in [.0001,.0005,.003,.01]:
                r=2*np.sqrt(eta)
                ang=rng.uniform(0,2*pi,size=n)
                ang[n//2:n//2*2]=ang[:n//2]+pi+h*rng.uniform(-1,1,size=n//2)
                d=rng.choice([1,4,64,.01],size=n)*rng.uniform(-eta,eta,size=n)
                p=np.sqrt(1+d)[:,None]*np.stack([np.cos(ang),np.sin(ang)],axis=1)
                U=phase(p)
                q=norm(p[:,None]-p[None,:],axis=2)
                support=(q<=h)|(abs(q-2)<=h*h)
                w=(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))*support
                w+=w.T.conj()
                w*=eta/norm(w,2)
                s=np.minimum(1,np.sqrt(abs(d)))
                ratio=np.max(abs(U[:,None]-U)*support/(6*(s[:,None]+s[None,:]+h)))
                chi=np.clip(2-s/r,0,1)
                S=(1-chi**2)/d
                C=np.linalg.solve(np.eye(n)+w*S,w)
                T=chi[:,None]*C*chi
                J=np.diag(chi)-chi[:,None]*C*S
                def comm(M):
                    return M*(U[None,:]-U[:,None])
                err=norm(comm(T)-J@comm(w)@J.T.conj(),2)/eta
                # Patches j=0 for s<=2r, otherwise 2^j r<s<=2^(j+1)r
                z=np.maximum(0,np.ceil(np.log2(s/r)).astype(int)-1)
                arr=[]; arr1=[]
                for j in range(z.max()+1):
                    inds=z==j
                    b=norm(J[:,inds],2) if inds.any() else 0.
                    arr.append(b)
                    arr1.append(2**(j+1)*r*b)
                mx=np.maximum(mx,[ratio,err,norm(C,2)*.75/eta,sum(arr)/2,sum(arr1)/(4*r),norm(comm(T),2)/(1500*eta*(r+h))])
    print("phase geometry ratio, algebraic error, norm ratios C, sum, weighted sum, commutator",mx)
    assert mx[1]<1e-12 and all(mx<=1.000000001)
if __name__=="__main__":
    band_test()
    norm_test()

#!/usr/bin/env python3
"""Checks of the derivative and coupling stability estimates for field averages."""
from verify_rates import inverse, power_filter
from verify_hierarchy import kick, Z, pi, norm, eigen
from scipy.linalg import expm
import numpy as np
seed=443935
rng=np.random.default_rng(seed)
def unitary(d):
    q,r=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))
    return q*(np.diag(r)/abs(np.diag(r)))
def test():
    largest=np.zeros(4)
    for d in (2,4,6,8):
        A=np.diag(np.array([1.,-1.]*(d//2)))
        Y=unitary(d)
        B=Y@np.diag(np.linspace(-1.,1.,d))@Y.conj().T
        Tr=lambda X:norm(X,'nuc')
        for _ in range(12):
            U=unitary(d)
            z,V,f,b,k=inverse(U,A)
            P=A-V@b@V.conj().T
            K=V@k@V.conj().T
            a=np.diag(V.conj().T@A@V).real
            db=V.conj().T@B@V
            I=np.eye(d,dtype=bool)
            def step(x):
                return U.conj().T@x@U
            def dot(x):
                v=step(x)
                return 1j*(B@v-v@B)
            for N in (1,2,7,20):
                def derivative(x):
                    value=x
                    deriv=np.zeros_like(x,dtype=complex)
                    res=deriv.copy()
                    for _ in range(N):
                        res+=deriv/N
                        deriv=step(deriv)+dot(value)
                        value=step(value)
                    return res,deriv
                ff=power_filter(f,N)
                A1=V@(ff*(V.conj().T@dot(K)@V))@V.conj().T
                near=-derivative(K)[1]/N+A1
                test_near=derivative(A-P)[0]
                diag=np.zeros_like(k)
                diag[~I]=(ff[~I]-1)/(f[~I]-1)
                far=V@(1j*db*(a[None,:]-a[:,None])*diag)@V.conj().T
                bound=abs(a[None,:]-a[:,None])*np.minimum(N,2/(abs(1-f)+I))
                largest=np.maximum(largest,[
                    Tr(near-test_near)/(1+Tr(test_near)),
                    Tr(far-derivative(P)[0])/(1+Tr(far)),
                    Tr(near)/(4*Tr(K)),Tr(far)/(bound.sum()+1.e-14)])
    print("derivative identity errors and trace norm bound ratios",np.array2string(largest,precision=6))
    assert max(largest[:2])<1.e-11 and max(largest[2:])<1.0000001
def integrated():
    ratios=np.zeros(3)
    for d in (2,3,5,6):
        V=unitary(d)
        A=np.diag(np.array([1.,-1.]*d)[:d])
        def unit(t):
            return V*np.exp(-1j*t*np.diag(A))
        par=np.linspace(-pi,pi,1201)[:-1]
        N=np.array([1,2,7,100,1000])
        s=0.
        for t in par:
            z,W,f,b,k=inverse(unit(t),A)
            dif=np.diag(W.conj().T@A@W).real
            fp=abs(dif[:,None]-dif[None,:])
            s+=np.sum(fp[:,:,None]*np.minimum(N,(2/(abs(1-f)+np.eye(d)))[:,:,None]),axis=(0,1))*2*pi/len(par)
        # Angular integral <= 2*pi*(1+log N).
        ratios[0]=max(ratios[0],max(s/(4*d*d*2*pi*(1+np.log(N)))))
        for delta in (.1,.01,.001):
            Y=unitary(d)
            W=(Y*np.exp(-1j*delta*np.linspace(0,1,d)))@Y.conj().T@V
            # Compare the finite and infinite means using all powers in the list at once.
            def all_values(U):
                z,X,f,b,k=inverse(U,A)
                m=power_filter(f[:,:,None],N)
                p=X@np.diag(np.diag(X.conj().T@A@X))@X.conj().T
                return np.array([p]+[p+X@(filt*b)@X.conj().T for filt in m.transpose(2,0,1)])
            vals=[]
            for t in par[::5]:
                m=all_values(unit(t))-all_values(W*np.exp(-1j*t*np.diag(A)))
                vals.append(max(np.linalg.svd(m,compute_uv=False).sum(axis=1)))
            ratios[1]=max(ratios[1],np.mean(vals)/(delta*d*d*(1+np.log(1/delta))))
            ratios[2]=max(ratios[2],delta/(pi*norm(W-V,2)/2))
    print("coarea, join and angle ratios",np.array2string(ratios,precision=6))
    assert max(ratios)<1
def crossing():
    # Logarithmic growth from comparison with the commuting limit.
    for g in (.01,.001,.0001):
        s=np.sin(g)
        from scipy.integrate import quad
        actual=2*quad(lambda h:s/np.hypot(s,np.cos(g)*np.sin(h)),0,pi/2,points=[g,10*g,100*g])[0]/pi
        assert actual/g/np.log(1/g)>.25
        print("one-spin ratio error/(g log(1/g)), g=%g %.5f"%(g,actual/g/np.log(1/g)))
if __name__=="__main__":
    print("seed",seed)
    test()
    integrated()
    crossing()

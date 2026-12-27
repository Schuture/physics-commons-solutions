"""Finite probability tests for the avoidance and resampling inequalities.

Uses a three-letter alphabet with a forbidden equal adjacent rare letter.
This is a check of the probability argument. No numerical truncation of the
infinite list of Heisenberg tests is used to infer localization.
"""
import numpy as np
from itertools import product, permutations
from functools import lru_cache
from collections import Counter
from scipy.linalg import solve
from math import exp, factorial

p=.02
mu=np.array([1.-p,p/2,p/2])
lam=.3
# Toy weights for the witness and avoidance estimates.
x=.08
max_cond=.015
assert max_cond*exp(2*lam)*(1+x)**3<x
assert max_cond<x*(1-x)**2

@lru_cache(None)
def choices(n):
    # Include both exterior priorities as in the proof.
    possible=Counter()
    for perm in permutations(range(n+1)):
        minima=tuple(i for i in range(n-1) if perm[i+1]<min(perm[i],perm[i+2]))
        possible[minima]+=1
    return [(m,c/factorial(n+1)) for m,c in possible.items()]

def data(n,ratio,check=True):
    nu=np.array([1.-ratio*p,ratio*p/2,ratio*p/2])
    assert np.max(abs(nu/mu-1.))<=.5+1.e-14
    states=np.array(list(product(range(3),repeat=n)),dtype=int)
    d=len(states)
    P=np.prod(nu[states],axis=1)
    bad=((states[:,:-1]==states[:,1:])&(states[:,:-1]>0))
    ok=~bad.any(axis=1)
    if check:
        assert P[ok].sum()>=(1.-x)**(n-1)
        for mask in product([0,1],repeat=n-1):
            active=np.array(mask,dtype=bool)
            survivors=~bad[:,active].any(axis=1)
            for k in np.flatnonzero(~active):
                assert P[survivors&bad[:,k]].sum()<=x*P[survivors].sum()
    # Substochastic transition matrices on the transient states, with
    # exponential weights for the total number of entries redrawn.
    T=np.zeros((d,d))
    A=np.zeros((d,d))
    for k in np.flatnonzero(~ok):
        for allowed,prob in choices(n):
            R=tuple(i for i in allowed if bad[k,i])
            copy=np.ones(n,dtype=bool)
            for i in R: copy[i:i+2]=False
            dst=np.all(states[:,copy]==states[k,copy],axis=1)
            mass=prob*np.prod(nu[states[dst][:,~copy]],axis=1)
            T[k,dst]+=mass
            A[k,dst]+=mass*exp(lam*2*len(R))
    assert np.allclose(T[~ok].sum(axis=1),1.)
    def stopped(S):
        J=np.eye((~ok).sum())-S[~ok,:][:,~ok]
        M=np.zeros((d,ok.sum()))
        M[ok]=np.eye(ok.sum())
        M[~ok]=solve(J,S[~ok,:][:,ok])
        assert np.min(M)>-1.e-12
        return M
    out=P@stopped(T)
    assert abs(out.sum()-1.)<1.e-11
    if check:
        mgf=stopped(A)
        final=P@mgf
        assert np.max(final/P[ok])<=(1+x)**(n-1)
        # Single-coordinate versions of the witness root estimate.
        max_cond_mgf=0.
        for i in range(n):
            n_adj=1+(i>0 and i<n-1)
            for letter in range(3):
                event=states[ok,i]==letter
                assert out[event].sum()<=nu[letter]*(1.+x)**n_adj
                assert P[ok&(states[:,i]==letter)].sum()/P[ok].sum()<=nu[letter]*(1.-x)**(-n_adj)
                anchored=P*(states[:,i]==letter)/nu[letter]
                val=(anchored@mgf).sum()
                max_cond_mgf=max(val,max_cond_mgf)
                assert val<=(1+x)**(n-1)
        print("n",n,"good probability %.10g anchored mgf %.10g root upper %.10g"%
              (P[ok].sum(),max_cond_mgf,(1.+x)**(n-1)))
    return out[states[ok,n//2]!=0].sum()/p

def main():
    for n in range(2,6):
        data(n,1.)
    n=4
    fs=np.linspace(.55,1.45,11)
    changes=np.array([data(n,f,False)-f for f in fs])
    assert np.max(abs(changes))<.05
    lip=max(abs(np.diff(changes)/np.diff(fs)))
    assert lip<.10
    r=1.
    for steps in range(14):
        q=data(n,r,False)
        if abs(q-1.)<1.e-12: break
        r=1.-(q-r)
    assert abs(q-1.)<1.e-11 and abs(r-1.)<.05
    print("finite center tilt %.12g output ratio %.12g iterations %d sample Lip %.5g"%
          (r,q,steps,lip))
    # Geometric estimates used with the full interval family.
    for zeta in [1.e-2,1.e-5,1.e-15]:
        n=np.arange(1,401,dtype=float)
        XX=zeta*np.exp(-50.*n)
        assert (n@XX)<zeta
        # Work in logs with a factor e^(20 n) in the forest estimate.
        assert np.all(-100*n+20*n+(n+1)*zeta<=-50*n)
        assert np.all(-100*n<=-50*n-2*n*zeta)
        # First exponential moment bound minus one pays a factor zeta.
        for r0 in [1.,2.,7.,30.,300.,1500.]:
            assert np.expm1(zeta*r0) <= zeta*r0*exp(zeta*r0)
    print("interval weights and generating function margins passed")

if __name__=="__main__": main()


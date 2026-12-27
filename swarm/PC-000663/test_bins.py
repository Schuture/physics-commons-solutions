"""Moving the field distribution inside an unchanged random bin.

Tests for individual inverse tests with large field offsets, bin rarity,
weighted contraction, and exact reweighting in a finite alphabet model.
"""
from itertools import product
from math import exp,log
import numpy as np
from test_resampling import choices
from scipy.linalg import solve, eigh
from test_chain import hamiltonian,spins,norm

def gradients():
    rng=np.random.default_rng(74163)
    for n in range(1,4):
        offsets=np.exp(rng.uniform(0,70,(20,n)))
        threshold=.0001
        for ff in offsets:
            for i in range(n):
                ff[i]=threshold**(1./3.)
                df=rng.uniform(-1,1,n)
                dt=.05*threshold**(1./3.)
                mid=ff+.3*dt*df
                assert np.min(mid)>=.9*threshold**(1./3.)
                assert np.prod(mid)>.5*threshold
                reciprocal=1/np.prod(mid)
                assert abs(reciprocal*np.sum(df/mid))<10*threshold**(-2.)
                assert abs(1./np.prod(ff+dt*df)-1./np.prod(ff))<=10*dt*threshold**(-2.)
    for n in range(2,8):
        h0=2.**np.arange(n)*200.
        w=1000.
        x=spins(n)
        v=2.**(-np.arange(n))
        h=h0+rng.uniform(0,.5,n)
        H=hamiltonian(h*4*w)[0]/(2*w)
        bare=x@h
        e,u=eigh(H)
        assert np.min(np.diff(e))>=199.
        order=np.argsort(bare)
        assert np.max(abs(e-bare[order]))<n/w
        b=x@v
        deriv=np.diag(u.T@(b[:,None]*u))
        assert np.min(np.diff(np.sort(deriv)))>=2.**(-n)
        assert np.max(abs(deriv-b[order]))<1./w
    print("unbounded shifts, reciprocal derivatives, bare separations and slopes passed")

def rarity():
    for bins in [4,16,53,399]:
        for n in range(1,4):
            # Condition on all but one bin. Only O(n) choices for the last one.
            possible=bins/4.+np.arange(bins)*.5+.25
            targets=np.linspace(0.,bins,251)
            m=np.sum(abs(targets[:,None]-possible)<=1.25*n,axis=1)
            assert max(m)<=1+5*n
            assert (3.**n)*(1.+5*n)*n*np.exp(-50*n)<1.
    C=1.15; c=.62; eps=.002
    for pad in range(1,501):
        x=np.arange(pad)
        v=eps*C*sum(np.exp(-c*x/2))
        assert v<1/3.
    for L in [40.,100.,3000.,10000.]:
        a=1./np.sqrt(np.log(L))
        assert a*(np.log(L)+np.log(a))>.65*np.sqrt(np.log(L))
    print("bin count and exponentially weighted iteration margins passed")

def solve_chain(bins,ratio):
    # Toy fine field with 3 letters. A violation needs equal neighboring
    # bin labels and equal nonzero letters. Tilt separately at each site.
    n=len(bins)
    alphabet=np.array([.98,.01,.01])
    inputs=np.c_[1-.02*ratio,.01*ratio,.01*ratio]
    X=np.array(list(product(range(3),repeat=n)))
    P=np.prod(inputs[np.arange(n),X],axis=1)
    base=np.prod(alphabet[X],axis=1)
    active=np.diff(bins)==0
    bad=(X[:,1:]==X[:,:-1])&(X[:,1:]!=0)&active
    ok=~bad.any(axis=1)
    if np.all(ok):
        return ratio.copy(),0.,np.ones(n)*0.,0.,0.
    # Exact absorbing probabilities and expected redraw counts.
    ID=np.flatnonzero(~ok)
    T=np.zeros((len(ID),len(X)))
    updates=np.zeros((len(ID),n))
    for a,k in enumerate(ID):
        for chk,wt in choices(n):
            selected=tuple(i for i in chk if bad[k,i])
            copy=np.ones(n,dtype=bool)
            for i in selected: copy[i:i+2]=False
            updates[a]+=wt*(~copy)
            feasible=np.all(X[:,copy]==X[k,copy],axis=1)
            values=X[feasible][:,~copy]
            T[a,feasible]+=wt*np.prod(inputs[~copy][np.arange((~copy).sum()),values],axis=1)
    assert np.max(abs(T.sum(axis=1)-1.))<1.e-13
    J=np.eye(len(ID))-T[:,~ok]
    visit=solve(J.T,P[~ok])
    out=P[ok]+visit@T[:,ok]
    m=visit@updates
    marg=np.array([out[X[ok,i]!=0].sum()/.02 for i in range(n)])
    assert abs(out.sum()-1)<1.e-12
    upper=np.exp(.08*active.sum())
    assert np.max(out/P[ok])<=upper
    kl=out@np.log(out/base[ok])
    residual=out@np.log(P[ok]/base[ok])
    return marg,kl,m,residual,.08*active.sum()

def main():
    gradients()
    rarity()
    n=4
    KL=cost=upd=tv=0.
    fcache={}
    maxiter=0
    for bins in product([0,1,2],repeat=n):
        mask=tuple(np.diff(bins)==0)
        if mask not in fcache:
            ratio=np.ones(n)
            for it in range(20):
                m,k,u,l,z=solve_chain(bins,ratio)
                if np.max(abs(m-1.))<1.e-12: break
                ratio=1.+(ratio-m)
                assert np.max(abs(ratio-1))<.2
            assert k<=z+1.e-11 and l<=1.e-11
            assert np.all(.02*abs(ratio-1.)<=u+1.e-10)
            assert np.max(abs(m-1.))<1.e-11
            fcache[mask]=(ratio,k,u,l,z)
            maxiter=max(it,maxiter)
        ratio,k,u,l,z=fcache[mask]
        tv+=sum(abs(ratio-1.))*.02/3**n
        upd+=sum(u)/3**n
        KL+=k/3**n
        cost+=z/3**n
    assert tv<=upd+1.e-12 and KL<=cost+1.e-12
    print("conditional tilts for all",3**n,"bin patterns passed in <=",maxiter,"iterations")
    print("KL %.7g bound %.7g total site TV %.7g expected redraws %.7g"%(KL,cost,tv,upd))

if __name__=="__main__": main()

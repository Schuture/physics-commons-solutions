"""Stress tests for block stopping, variable cuts, weighted suffix estimate.
Uses U to carry stopped outputs instead of identity, an isometric identification.
Run in submission/code or as 'python submission/code/blocks.py' from the root.
"""
from functools import lru_cache
from collections import Counter
import numpy as np
from scipy.linalg import norm, expm, eigvalsh
from audit import make_tree

def dyadic(lo,hi):
    if hi-lo>1:
        m=(lo+hi)//2
        yield from dyadic(lo,m)
        yield from dyadic(m,hi)
    yield lo,hi

def stress(seed,xi,kappa,length):
    d,n=4,16
    H,U=make_tree(seed,n,d,True)
    # Preserve the zero-null branch for a few additional steps.
    size=[U[0].shape[1]]+[op.shape[0] for op in U]
    width=np.array(size)//d
    unit=[np.eye(m,dtype=complex) for m in size]
    def descendants(i,t,j):
        return range(j*width[t]//width[i],(j+1)*width[t]//width[i])
    def sl(h):
        return slice(h*d,(h+1)*d)
    def ancestor(i,t,j):
        return j*width[i]//width[t]
    V=[]
    for t in range(n):
        angle=length*np.cos(.94+xi*(t+.5)*length)*np.sinc(xi*length/(2*np.pi))
        V.append(U[t]@expm(-1j*angle*H[t]))
    @lru_cache(None)
    def prod(i,t,signal=False):
        if i==t: return unit[i]
        return (V if signal else U)[t-1]@prod(i,t-1,signal)
    null=[prod(0,t)[:,0] for t in range(n+1)]
    weights=[norm(z.reshape(-1,d),axis=1) for z in null]
    back=[prod(t,n,True).conj().T@null[n] for t in range(n+1)]
    f={}
    gs=fs=0.
    middle={}
    for i,j in dyadic(0,n):
        if j-i>1: middle[(i+j)//2]=j
        sums=[np.zeros((size[n],size[i]),complex)]
        for t in range(i,j):
            e=prod(t+1,n)@(V[t]-U[t])@prod(i,t)
            sums.append(sums[-1]+e)
        fm=np.zeros((size[n],size[i]))
        gm=np.zeros(size[n])
        for ti,L in enumerate(sums):
            for R in sums[ti+1:]:
                fm=np.maximum(fm,abs(R-L)**2)
                gm=np.maximum(gm,abs((R-L)@null[i])**2)
        f[i,j]=fm.sum(axis=0).reshape(-1,d).sum(axis=1)
        gs+=gm.sum()
        fs+=f[i,j]@(weights[i]**2)
    todo=[(0,0)]
    exits=Counter()
    total=exitmass=exitcost=budget=0.
    paired=0j
    diag=np.zeros(6)
    delta=1/np.sqrt(d)
    while todo:
        r,h0=todo.pop()
        z=np.zeros(size[r],complex)
        z[sl(h0)]=null[r][sl(h0)]
        active=[np.zeros(w,bool) for w in width]
        fees=[np.zeros(w) for w in width]
        running=[np.zeros(w) for w in width]
        active[r][h0]=True
        states=[None]*r+[z]
        blockerr=0.
        local=list(U)
        for t in range(r,n):
            local[t]=U[t]+(V[t]-U[t])*np.repeat(active[t],d)
            states.append(local[t]@states[t])
            m=t+1
            for h in range(width[m]):
                prior=ancestor(t,m,h)
                running[m][h]=running[t][prior]
                if not active[t][prior]: continue
                e=states[m][sl(h)]-null[m][sl(h)]
                w=weights[m][h]
                charge=f[m,middle[m]][h] if m<n else 0.
                if m==n: reason='end'
                elif norm(e)>delta*w: reason='state'
                elif running[m][h]+charge>kappa: reason='budget'
                else:
                    active[m][h]=True
                    running[m][h]+=charge
                    fees[m][h]=charge
                    continue
                exits[reason]+=1
                if m<n:
                    todo.append((m,h))
                    exitmass+=w*norm(e)
                    if reason=='budget': budget+=w*w
                blockerr+=norm(e)**2
                paired+=np.vdot(back[m][sl(h)],e)
        total+=blockerr
        # Verify matrix inequalities, not just a single random dual vector.
        @lru_cache(None)
        def add(i,j):
            if j-i==1: return local[i]-U[i]
            m=(i+j)//2
            return prod(m,j)@add(i,m)+add(m,j)@prod(i,m)
        A=add(0,n)
        # Supplied starting vector at r (pre-start slots are all idle).
        first=add(r,n)@z
        err=states[-1]-prod(r,n)@z-first
        new=np.zeros_like(err)
        gram=np.zeros((size[n],size[n]),complex)
        defect=0.
        def traverse(i,j,suffix):
            nonlocal new,gram,defect
            if j-i==1 or j<=r: return
            m=(i+j)//2
            traverse(m,j,suffix)
            if m<=r: return
            W=prod(m,j)+add(m,j)
            traverse(i,m,suffix@W)
            Q=np.repeat(active[m],d)
            Y=(suffix@add(m,j))*Q
            gram+=Y@Y.conj().T
            Z=Q*(add(max(i,r),m)@states[max(i,r)])
            defect+=norm(Z)**2
            new+=Y@Z
        traverse(0,n,unit[n])
        theory=np.diag(np.repeat(2*running[n],d))
        diag=np.maximum(diag,[norm(new-err),eigvalsh(gram-theory,subset_by_index=[size[n]-1]*2)[0],
            norm(err)**2-2*kappa*defect,
            abs(blockerr-norm(states[n]-prod(r,n)@z)**2), np.max(running[n])-kappa,
            blockerr-2*norm(first)**2-4*kappa*defect])
    full=norm(prod(0,n,True)[:,0]-null[-1])**2
    bounds=np.array([total-2*gs-8*kappa*(gs+delta**2*fs),
             abs(full+2*paired.real),full-total-4*exitmass,budget-fs/kappa])
    err=max(max(diag),max(bounds))
    print(seed,xi,kappa,length,dict(exits),'residual',f'{err:.3g}','distance^2',f'{full:.5g}')
    assert err<1.e-10
    return exits

if __name__=='__main__':
    count=Counter()
    for j,(xi,k,L) in enumerate([(2.,.5,.2), (3.1,.48,.07),(.01,.32,.09),
                                    (0.,.5,.54),(6.,.12,.19),(.21,.5,.26),
                                    (1.13,.5,.8),(0.,.03,.1)]):
        count.update(stress(992+j,xi,k,L))
    print('stopping reasons',dict(count))
    assert count['state'] and count['budget'] and count['end']

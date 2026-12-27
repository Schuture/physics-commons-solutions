"""Resample a remote exterior and keep all block output angles fixed.
Small finite, padded periodic check for Section 4A. Columns concern the
Jacobian at fixed angles rather than the derivative of the whole product."""
import numpy as np
from check_angles import mat, jac, angle, diff, ray, monodromy

def experiment(p,W,b,nblocks,seed):
    rng=np.random.default_rng(seed)
    eps=W**2/p
    L=int(np.ceil(eps**(-.4)))
    A=rng.uniform(.01,.02,(5+nblocks)*L)
    start=2*L
    stop=start+nblocks*L
    A1=A.copy()
    A1[stop+L//4:stop+2*L]=.015
    def blocks(a,x):
        z=a.copy()
        z[start:stop]+=np.repeat(x,L)
        mats=mat(z,p,W,b)[0][start:stop]
        return np.array([monodromy(g) for g in mats.reshape(nblocks,L,2,2)])
    x=np.zeros(nblocks)
    inputs=[rng.uniform(0,np.pi)]
    for m in blocks(A,x):
        inputs.append(angle(m@ray(inputs[-1])))
    def F(a,x):
        u=np.einsum('bij,bj->bi',blocks(a,x),ray(np.array(inputs[:-1])))
        return diff(angle(u),np.array(inputs[1:]))
    def D(a,x):
        return jac(lambda z:F(a,z),x,h=2.e-5)/(eps*L)
    a=D(A,x)
    g=F(A1,x)/(eps*L)
    # One Newton displacement with the old derivative, then two corrections
    y=-np.linalg.solve(a,g)
    for _ in range(2):
        y-=np.linalg.solve(D(A1,y),F(A1,y)/(eps*L))
    a1=D(A1,y)
    off=np.abs(a-np.diag(a.diagonal()))
    v=off.sum(0).max()
    u=off.sum(1).max()
    r=np.abs(np.linalg.det(a1)/np.linalg.det(a))
    lower=a.diagonal().min()-max(u,v)
    assert lower>.40
    assert np.abs(F(A1,y)).max()<2.e-12
    assert np.abs(y).sum()<=np.abs(g).sum()/lower+1.e-9
    assert r<=np.exp(np.abs(a1-a).sum()/lower)
    print(f"p={p} W={W} b={b} L={L} blocks={nblocks} min_margin={lower:.5f} off.col={v:.3g} off.row={u:.3g} sum.err={np.abs(g).sum():.3g} sum.shift={np.abs(y).sum():.3g} det.ratio={r:.10g}")
if __name__=="__main__":
    for n in (2,5,12):
        for p,W,b in ((.31,.008,0.),(.4,-.004,.01),(.24,-.0016,.01)):
            experiment(p,W,b,n,178+n)
    print('exterior checks passed')

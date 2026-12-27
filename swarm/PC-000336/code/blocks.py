"""Small tests of the random physical cube construction, with exaggerated strain."""
import numpy as np
import math
rng=np.random.default_rng(424216)
for K in [1,4,16]:
    A=101.0
    g=(A-1)/(16*K)
    w=A-g
    eps=1/(2000*K) # much too large for a gap, tests geometry
    for j in range(1000):
        J=rng.normal(size=(3,3))
        J=np.eye(3)+eps*J/np.linalg.norm(J,2)
        Q=J@J.T/np.linalg.det(J)
        assert np.linalg.norm(Q-np.eye(3),2)<6*eps
        v=rng.uniform(-g/16,g/16,3)
        for x in np.ndindex(2,2,2):
            vertex=w*(np.array(x)-.5)+v
            assert np.max(abs(J@vertex)) < (A-g/2)/2
        # electric mass, cross-product and transferred trial source
        E,H,a,b=rng.normal(size=(4,3))
        assert np.isclose(np.linalg.norm(J.T@E)**2,np.linalg.det(J)*E@Q@E)
        assert np.allclose(np.cross(J.T@a,J.T@b),np.linalg.det(J)*np.linalg.solve(J,np.cross(a,b)))
        lam,V=np.linalg.eigh(Q)
        S=(V*np.sqrt(lam))@V.T
        X=np.linalg.solve(J.T,H)
        assert np.isclose((S@X)@(S@X)*np.linalg.det(J),H@H)
    assert .75*np.pi*(3*(A-1)/128-A/128)>A/64
    print('K side gap epsilon',K,A,g,eps)
for radius in (4,20,100):
    vals = rng.random((40000,radius)).sum(axis=1)-radius*.5
    share=np.mean(abs(vals)<.5)
    assert share < 2/math.sqrt(radius)
    print('independent separating marks and central share',radius,share)
n=10000
rank=1.e4*6*(1+6.e5*n**2)**3*n*300**2*2*n/(2**100*float(n)**10)
assert rank<1/n**2
print('rank bound * n^2',rank*n*n)


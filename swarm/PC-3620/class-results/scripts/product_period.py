"""Count fibre gaps, test the boundary-cover estimate, and check index scales."""
from itertools import product
import numpy as np
import scipy.linalg as la
rng=np.random.default_rng(398513)
# Low-lying spectrum, using large finite outer cutoffs. Schur formula, monotonicity
# and counts at k with all inner or exterior points included.
for d in (1,2,3):
    n=(12,5,2)[d-1]
    Q=np.array(list(product(range(-n,n+1),repeat=d)))
    D=Q[:,None,:]-Q[None,:,:]
    H=(np.abs(D).sum(axis=-1)==1).astype(float)*.3/d
    delta=.095
    B=np.eye(d)*1.05+.07*rng.normal(size=(d,d))
    N=np.abs(la.det(B))
    rev=la.inv(B).T
    err=[]
    for test in range(14):
        k=rev@rng.uniform(-.5,.5,d)
        f=((k+Q@rev.T)**2).sum(axis=1)
        e=la.eigvalsh(np.diag(f)-delta*H)
        i,j=np.nonzero(f<=1.9**2)[0],np.nonzero(f>1.9**2)[0]
        M=np.diag(f)-delta*H
        def schur(u):
            a=M[np.ix_(i,i)]-u*np.eye(len(i))
            b=M[np.ix_(j,i)]
            c=M[np.ix_(j,j)]-u*np.eye(len(j))
            Z=la.solve(c,b,assume_a='pos')
            return a-b.T@Z,-np.eye(len(i))-Z.T@Z
        for E in [.25,.5,.75,1]:
            count=(e<E).sum()
            assert (f<E-delta).sum()<=count<=(f<=E+delta).sum()
            A,G=schur(E)
            assert (la.eigvalsh(A)<0).sum()==count
            assert max(la.eigvalsh(G))<=-1+1.e-12
            fd=(schur(E+1.e-5)[0]-schur(E-1.e-5)[0])/2.e-5
            err.append(abs(fd-G).max())
    print('d',d,'worst Schur derivative %.6g'%max(err))
    assert max(err)<1.e-9
    # Integrate free counts on a regular grid in a skew reciprocal cell.
    m=[1024,128,36][d-1]
    K=np.array(list(product((np.arange(m)+.5)/m-.5,repeat=d)))@rev.T
    for E in (.25,.75,1.):
        r=E**.5
        b=np.array(list(product(range(-3,4),repeat=d)))@rev.T
        val=sum(np.count_nonzero(((K+u)**2).sum(axis=1)<E) for u in b)/len(K)
        pred=N*[0,2,np.pi,4*np.pi/3][d]*r**d
        print(' ball E',E,'integrated count %.8g predicted %.8g'%(val,pred))
        assert abs(val-pred)<.02
# Arbitrary interlaced closed sets with resolvable distances.
for n in (1,3,10,40,101,509):
    gap=1/(2*n)
    J=.25+gap*np.arange(n)
    atom=J+rng.uniform(.0,.15,n)*gap
    low1=atom
    hi1=low1+rng.uniform(.1,.35,n)*gap
    low2=hi1+rng.uniform(.02,.2,n)*gap
    hi2=low2+rng.uniform(.05,.25,n)*gap
    assert np.max(hi2-J)<gap
    for h in [.01*gap,.27*gap,.52*gap]:
        def near(L,U):
            return np.c_[L-h,U+h]
        x=np.linspace(.25,.75,3001)
        def dA(L,U):
            return np.maximum(0,np.maximum(L-x[:,None],x[:,None]-U)).min(axis=1)
        dist1=dA(low1,hi1)
        dist2=dA(low2,hi2)
        G=(dist1<=h)&(dist2<=h)
        for a,b in [(low1,hi1),(low2,hi2)]:
            edge=np.r_[a,b]
            assert np.all(np.min(abs(x[G,None]-edge),axis=1)<=h+1.e-12)
            assert np.trapezoid(G.astype(float),x)<=4*h*(len(edge)//2)+.001
    print('intervals',n,'near measure %.6g endpoint bound %.6g'%(np.trapezoid(G.astype(float),x),4*h*n))
# Public constants for the nonvacuous range.
assert .5-2*3000/1.e5>.43
assert .43/(4*100002)>1.e-6
assert .43/(4*100002*4)>2.5e-7
assert .43/(4*100002*2)>5.e-7
assert 4*np.pi/3*.5**1.5>1
assert np.pi*.5>1
assert 4*np.pi/3*1.5**1.5<8
print('PASS')
# All three axes through the requested cutoff, with arbitrary added high modes.
for R in [4,6,10,1.e3,1.e7,1.e12]:
    alpha=1/(R**2/4-1)
    assert alpha<=6/R**2 and 4*alpha*(1+2*5**2)<2000/R**2
for delta in np.geomspace(1.e-24,.5,140):
    Y=np.log(2/delta)
    R=1.e7*Y**.5
    assert R*3**.5<2*R
    assert 2000/R**2<1.e-10/Y
    assert (2+1/64)/(R**2-1)<2.1e-10/Y
    assert 1.e-11<.5**.5/4000/1.e7 and 2.e-10>3**.5/2000/1.e7
    if delta>1.e-5:
        assert 1.e-11/delta**2<.25 and (1.e-11/delta**2)**3<1
    else:
        assert 5.e-7/25>1.e-8
print('high mode period and binary layer constants passed')

#!/usr/bin/env python3
"""Small checks for the quantitative version of the layer construction.

These are separate from the continuum gap and single-defect certificates.
Where the algebra below uses integers or Fraction its tests are exact.
"""
import itertools as it
from fractions import Fraction as F
from math import factorial,comb
import numpy as np
import scipy.linalg as la

rng=np.random.default_rng(1202336)
def rot_rule(K):
    # Symmetric pairs of rational rotations. Test all moments through K.
    g=[]
    for j in range(K+1):
        t=F(float(np.tan(np.pi*j/(2*K+1)))).limit_denominator(20000)
        x=(1-t*t)/(1+t*t);y=2*t/(1+t*t)
        assert x*x+y*y==1
        g.append((x,y))
    expectation=[F(comb(2*j,j),4**j) if k%2==0 else F(0)
                 for k in range(K+1) for j in [k//2]]
    weights=[]
    for j,(x,y) in enumerate(g):
        # coefficient vector of the jth Lagrange basis polynomial
        v=[F(1)]
        for i,(z,_) in enumerate(g):
            if i==j: continue
            v=[(a-b*z)/(x-z) for a,b in zip([F(0)]+v,v+[F(0)])]
        weights.append(sum(a*b for a,b in zip(v,expectation)))
    assert sum(weights)==1 and min(weights)>0
    for k in range(K+1):
        assert sum(w*x**k for w,(x,y) in zip(weights,g))==expectation[k]
    print('rational rotation weights, degree, min, max',K,float(min(weights)),float(max(weights)))
    return g,weights

def top(x):
    z=0*x
    return np.block([[z,x],[z,z]])
def low(x):
    z=0*x
    return np.block([[z,z],[x,z]])
def bracket(x,y): return x@y-y@x

def block_identities():
    # The third-order synthetic rotation, verified in Fourier symbols.
    S=np.diag([1,-1]);T=np.eye(2,dtype=int)[::-1];I=np.eye(2,dtype=int)
    J=S@T
    def hess(k):return np.outer(k,k)
    for u in it.product(range(-3,4),repeat=4):
        p=np.array(u[:2]);q=np.array(u[2:])
        P=np.outer(p,q)
        X=J@P@J.T
        expr=S@P@S+T@P@T+3*P-2*(hess(p)+hess(q))+2*hess(p-q)
        assert np.array_equal(expr,X)
        assert np.array_equal(hess(J@p)@hess(J@p),
            S@hess(p)@hess(p)@S+T@hess(p)@hess(p)@T-hess(p)@hess(p))
    print('integer transverse and square identities',7**4)
    for _ in range(160):
        n=5
        A,B,X,Q=[rng.integers(-3,4,size=(n,n)) for k in range(4)]
        D=top(np.eye(n,dtype=int))+low(Q)
        L=low(np.eye(n,dtype=int))
        H=bracket(D,L)
        assert np.array_equal(bracket(H,top(X)),2*top(X))
        assert np.array_equal(bracket(H,low(X)),-2*low(X))
        assert np.array_equal(bracket(top(X),bracket(L,top(A))),top(X@A+A@X))
        assert np.array_equal(bracket(low(X),bracket(D,low(A))),low(X@A+A@X))
        assert np.array_equal(bracket(low(X),bracket(top(A),low(X))),2*low(X@A@X))
        R=lambda Z: bracket(D,bracket(D,Z))
        u=Q@X+X@Q
        assert np.array_equal(R(low(X)),low(u)-2*top(X))
        assert np.array_equal(R(R(low(X))),low(Q@Q@X+6*Q@X@Q+X@Q@Q)-4*top(u))
        assert np.array_equal(bracket(bracket(A,B),X),
               bracket(A,bracket(B,X))-bracket(B,bracket(A,X)))
    print('noncommuting block samples',160)

def signature(word,nletters,K,slot=-1):
    # truncated chronological prefix, then mean throughout a zero-probe slot.
    S={():F(1)}
    for i,(j,z) in enumerate(word):
        T={}
        for ix,c in S.items():
            for r in range(K+1-len(ix)):
                k=ix+(j,)*r
                T[k]=T.get(k,0)+c*z**r/factorial(r+(i==slot))
        if i==slot:return T
        S=T
    return S

def full_prefix():
    from sympy import Matrix
    letters=2; K=2
    # Smallest nontrivial instance. Insert a zero-probe pulse at each cut.
    idx=[q for k in range(K+1) for q in it.product(range(letters),repeat=k)]
    base=[(1,F(1)),(0,F(2)),(0,F(1)),(1,F(1)),(1,F(2)),(0,F(2)),(1,F(3))]
    word=[]
    for x in base:word+=[(0,F(1,10)),x]
    word.append((0,F(1,10)))
    mat=Matrix([[S.get(j,0) for j in idx] for i in range(0,len(word),2)
                for S in [signature(word,letters,K,i)]])
    assert mat.rank()==len(idx)
    print('exact prefix-slot rank',mat.rank(),'of',len(idx))
    # Isolate a nested commutator as the first change to a palindromic path.
    v=Matrix([int(a==(0,1)) for a in idx])
    jj=mat.T.rref()[1]
    c=mat[list(jj),:].T.inv()*v
    w=[F(0)]*((len(word)+1)//2)
    for j,x in zip(jj,c): w[j]=F(int(x.p),int(x.q))
    n=3
    A,B,Y=[rng.integers(-2,3,size=(n,n)).astype(object) for _ in range(3)]
    T=np.eye(n,dtype=object);Z=T*0
    strength=[F(0)]*len(word)
    for k in range(0,len(word),2):strength[k]=10*w[k//2]
    def mul(x,y):
        return [sum((x[j]@y[k-j] for j in range(k+1)),Z) for k in range(4)]
    full=list(zip(word,strength));full+=full[::-1]
    total=[T]+[Z]*3;diff=[Z]*4
    for (i,t),a in full:
        vals=[T];der=[Z]
        for j in range(1,4):
            X=A if i==0 else B
            der.append((der[-1]@X+vals[-1]@(a*Y))*t*F(1,j))
            vals.append((vals[-1]@X)*t*F(1,j))
        diff=[x+y for x,y in zip(mul(der,total),mul(vals,diff))]
        total=mul(vals,total)
    assert all(np.array_equal(d,Z) for d in diff[:3])
    assert np.array_equal(diff[3],2*bracket(A,bracket(B,Y)))
    print('prefix signs, reflection and cubic rank tested exactly')

def interpolate():
    # A length-nine right-nested bracket, one labelled shift varying,
    # last shift always chosen to keep total fixed. Polynomial identity
    # tested on each coordinate exactly by interpolation from 0..18.
    j=9
    def eval_word(a):
        total=np.array([3,-1],dtype=object)
        shifts=[np.array([a,2],dtype=object)]
        shifts.extend([np.array([i%3-1,i%5-2],dtype=object) for i in range(1,j-1)])
        shifts.append(total-sum(shifts))
        def atom(i,p):
            if i%2==0:return top(np.outer(p+shifts[i],p))
            return low(np.array([[i,1],[1,-1]],dtype=object))
        def val(i,p):
            if i==j-1:return atom(i,p)
            return atom(i,p+sum(shifts[i+1:]))@val(i+1,p)-val(i+1,p+shifts[i])@atom(i,p)
        return val(0,np.array([1,3],dtype=object))
    V=list(map(eval_word,range(19)))
    for x in (-7,F(3,2),40):
        out=np.zeros_like(V[0])
        for i,v in enumerate(V):
            w=F(1)
            for l in range(19):
                if i!=l:w*=(F(x)-l)/(i-l)
            out+=w*v
        assert np.array_equal(out,eval_word(x))
    print('shift interpolation (degree bound 18, length 9) checked at',-7,'3/2',40)

def cheap_words():
    # Joint noncommuting Fourier modes. Check reduced probe-count brackets.
    # t=1,2,3 with rational arithmetic, arbitrary real convolution.
    for _ in range(20):
        n=4; N=n*2
        p=rng.integers(-3,4,size=(n,2)).astype(object)
        L=np.zeros((N,n),dtype=object)
        for j in range(n):L[2*j:2*j+2,j]=p[j]
        S=np.kron(np.eye(n,dtype=object), np.diag([1,-1]))
        T=np.kron(np.eye(n,dtype=object), np.eye(2,dtype=object)[::-1])
        I=np.eye(N,dtype=object)
        P=L@L.T;Q=S@T@P@T@S
        v=rng.integers(-2,3,size=(n,n)).astype(object)
        M=L@v@L.T;X=S@T@M@T@S
        V=np.kron(v,np.eye(2,dtype=object))
        K=np.zeros_like(P)
        for i,j in it.product(range(n),repeat=2):
            r=p[i]-p[j]
            K[2*i:2*i+2,2*j:2*j+2]=v[i,j]*(np.outer(r,r)-F(1,2)*(r@r)*np.eye(2,dtype=object))
        XR=M+K-P@V-V@P+F(1,2)*((P+Q)@V+V@(P+Q))
        assert np.array_equal(XR,X)
        for t in (1,2,3):
            A=top(I-P*F(1,t))+low(Q-t*I)
            H=bracket(A,low(I)+F(1,t*t)*top(P))
            assert np.array_equal(H,bracket(top(I),low(I)))
            R=lambda Y:bracket(A,bracket(A,Y))
            assert np.array_equal(bracket(top(M),bracket(A,top(P))),-t*top(P@M+M@P))
            assert np.array_equal(R(top(M)),top(P@M+M@P-2*t*M)-2*t*t*low(M))
            def two(B):
                return t*(2*low(V)-bracket(low(B),bracket(A,low(V@B))))
            assert np.array_equal(two(I),low(P@V+V@P))
            assert np.array_equal(two(S)+two(T),low((P+Q)@V+V@(P+Q)))
            D=Q-t*I
            assert np.array_equal(R(low(X)),low(D@X+X@D)-2*top(X))
            assert np.array_equal(R(R(low(X))),low(D@D@X+6*D@X@D+X@D@D)-4*top(D@X+X@D))
            B1=R(low(I))
            def square(B): return -F(1,4)*bracket(low(B),bracket(B1,low(B)))
            B2=(square(S)+square(T)-square(I))
            assert np.array_equal(B2,F(1,t*t)*low(D@D))
            assert np.array_equal(t*t*bracket(B2,bracket(A,low(X))),low(D@D@X+X@D@D))
            assert np.array_equal(bracket(low(X),bracket(A,low(X))),2*low(X@X))
    print('reduced probe cost identities on twisted shift matrices, exact trials',20*3)

def count_orders():
    # Factor-order test after expanding each product in the transfer.
    for r in range(1,5):
        n=2*r+1
        words=[w for w in it.product(range(2),repeat=n)
               if all(w[i]*w[i+1]==0 for i in range(n-1))]
        assert max(map(sum,words))==r+1
        lead=[w for w in words if sum(w)==r+1]
        assert lead==[(1,0)*r+(1,)]
        trans=[w for w in words if w[0]==w[-1]==0]
        assert [w for w in trans if sum(w)==r]==[(0,1)*r+(0,)]
        print('radial degree case',r,len(words),'terms before cancellation')
    for l in range(1,221):
        # Controls cost e^(1-3*l). Each other control factor in (A5)
        # can be any grid probe at price e^-1. Drift letters cost zero.
        for q in range(1,10):
            assert q-3*l-(q-1)==1-3*l
        for i in range(1,l):assert (1-3*i)+(1-3*(l-i))==2-3*l
    assert 221*(7-6)>10*20
    for r in range(5):
        for k in range(1,7):
            if r+k>4: assert 20*(2*r+1)+47*k>=11*20
            else:
                j=2*r+1+2*k
                assert 20*(2*r+1)+47*k==20*j+7*k
                assert (0 if r==0 else 2)>=(j+1)//2-3*k
    print('double expansion, probe counts and truncation through column 220 passed')

if __name__=='__main__':
    rot_rule(24)
    block_identities()
    full_prefix()
    interpolate()
    cheap_words()
    count_orders()

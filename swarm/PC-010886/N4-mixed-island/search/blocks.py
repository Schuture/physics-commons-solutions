"""Exploratory, floating point radial blocks and state kernels, 3d."""
import numpy as np
import math
from functools import lru_cache

F = np.longdouble
rt = np.sqrt(F(2))
R = 3 - 2*rt

# d=3. Local recursion by projecting onto Legendre polynomials.
# W=1-2rt+r^2, V=1+2rt+r^2, Q=WV, L=1-r^2.
# (LWQ)(C_n B) =
# -[4 LW r^2(1-2t^2+r^2)-2WQ r^2] E B
# -8 LW r^2 t(1-t^2)d_t B + 4 LV (rt-2r^2+r^3 t) q B.
# WLOG, all polynomials in r,t are integral.
@lru_cache(None)
def terms():
    import sympy as sp
    r,t = sp.symbols('r t')
    L, W, V = 1-r*r, 1-2*r*t+r*r, 1+2*r*t+r*r
    Q = W*V
    return [sp.Poly(a,r,t).as_dict() for a in [1-L*W*Q, -4*L*W*r*r*(1-2*t*t+r*r)+2*W*Q*r*r,
                           -8*L*W*r*r*t, 4*L*V*(r*t-2*r*r+r**3*t)]]

@lru_cache(None)
def transitions(sz):
    # for left multiplication on vector of B_j
    j = np.arange(sz,dtype=F)
    t = np.diag((j[1:]/(2*j[1:]+1)),1) + np.diag((j[:-1]+1)/(2*j[:-1]+1),-1)
    dt = np.diag(j[1:],1)-t*j # (1-t^2)d_t
    M = [np.eye(sz, dtype=F)]
    for _ in range(5):
        M.append(M[-1]@t)
    ret = np.zeros((9,4,sz,sz),dtype=F)
    for i,a in enumerate(terms()):
        for (k,p),v in a.items():
            ret[k,i] += int(v)*(M[p] if i!=2 else M[p]@dt)
    return ret

def radial(l,D,q,N):
    """B[n, j, i] evaluated at D[i]. For l>=1 and mixed (q!=0) B is multiplied by
    D-l-1, at zero interpreted by continuity. Only requested descendants returned."""
    D = np.atleast_1d(D).astype(F)
    q = np.asarray(q,dtype=F)
    mixed = np.any(q!=0)
    J = l+N+1
    sz = 8*((J+12)//8)
    trans = transitions(sz)
    B = np.zeros((N+1,J,len(D)),dtype=F)
    B[0,l] = (D-l-1 if l and mixed else 1)
    spins = [np.arange(max(l-n,(l+n)%2),l+n+1,2) for n in range(N+1)]
    eig = [n*(2*D+n-3) + (j*(j+1)-l*(l+1))[:,None] for n,j in enumerate(spins)]
    for n in range(1,N+1):
        j = spins[n]
        current = np.zeros((len(j),len(D)),dtype=F)
        for k in range(1,min(n,8)+1):
            old = spins[n-k]
            c,e,a,m = trans[k][:,j[:,None],old]
            b = B[n-k,old,:]
            current += c@(eig[n-k]*b) + (e@b)*(D+n-k) + a@b + (m@b)*q
        if l and n==1:
            B[1,l-1] = (2*F(l)/(2*l+1)*q if mixed else 0)
            B[n,j[1:]] = current[1:]/eig[n][1:]
        else:
            B[n,j] = current/eig[n]
    return B

@lru_cache(None)
def monoms(L):
    return [(a,b) for b in range(L//2+1) for a in range(L-2*b+1)]
@lru_cache(None)
def derivs(L, parity):
    return [(n-m,m) for n in range(parity,L+1,2) for m in range(n//2+1)]

# Moments of m from P_j(cosh t)=<exp(mt)>. (1/(2k)!) <m^(2k)>
@lru_cache(None)
def angular(L):
    # Legendre polynomial at 1+x, coeff product (J-(r-1)r)/(2^r r!^2)
    h = L//2
    Z = np.array([0]+[1/F(math.factorial(2*i)) for i in range(1,h+1)],dtype=F)
    Y = np.ones(1, dtype=F)
    X = Y
    A = np.zeros((h+1,h+1),dtype=F)
    for k in range(h+1):
        if k:
            X = np.convolve(X,[-(k-1)*k,1])/(2*k*k)
            Y = np.convolve(Y,Z)[:h+1]
        A[:len(Y),:len(X)] += np.outer(Y,X)
    return A*np.array([math.factorial(2*i) for i in range(h+1)],dtype=F)[:,None]

@lru_cache(None)
def angular_map(L):
    # products X^i Y^k = 2^(-i-k) <(E+m)^i(E-m)^k>
    M = np.zeros((L+1,L+1,len(monoms(L))),dtype=F)
    A = angular(L)
    for i in range(L+1):
        for k in range(L-i+1):
            mm = np.convolve([math.comb(i,r) for r in range(i+1)],
                             [(-1)**r * math.comb(k,r) for r in range(k+1)])
            for j,w in enumerate(mm[::2]):
                for l in range(j+1):
                    M[i,k,monoms(L).index((i+k-2*j,l))] += F(w)*A[j,l]/(2**(i+k))
    return M

def fcoeff(L,p):
    # f=(1-x)^p * exp(X log(rho((1+x)/2)/R))
    # (log f)' = -p/(1-x) + sqrt(2) X/(1+x)/sqrt(1-x)
    X = np.zeros((L+1,L+1),dtype=F)
    X[0,0] = 1
    h = [rt]
    for i in range(1,L):
        h.append(rt*math.comb(2*i,i)/(4**i)-h[-1])
    for i in range(1,L+1):
        X[i,:] = -p*X[:i].sum(axis=0)
        X[i,1:] += np.array(h[:i][::-1],dtype=F)@X[:i,:-1]
        X[i] /= i
    return X

def kernel(L,p):
    X = fcoeff(L,F(p))
    A = angular_map(L)
    # transform index i then k
    Y = (X@A.reshape(L+1,-1)).reshape(A.shape)
    return [(np.stack([X[m]@Y[n] for n,m in derivs(L,h)]).T) for h in range(2)]

def moments(L,l,D,q,N,B=None):
    D = np.atleast_1d(D).astype(F)
    if B is None:
        B = radial(l,D,q,N)
    n = np.arange(N+1,dtype=F)
    j = np.arange(l+N+1,dtype=F)
    w = (R**n)[:,None,None]*B
    E = n[:,None] + D
    rows = []
    for k in range(L//2+1):
        Y = ((j*(j+1))**k)@w
        for i in range(L-2*k+1):
            rows.append(Y.sum(axis=0))
            Y *= E
    return np.stack(rows,axis=1)

def tail(L,K,split=1):
    """Bernstein coeffs on t in [0,1], x in [0,1] for t^L P(K/t,x E^2)."""
    mon = monoms(L)
    h = L//2
    Y = np.zeros((L+1,h+1,len(mon)),dtype=F)
    for i,(a,b) in enumerate(mon):
        # convert u^(L-a-2b) K^(a+2b)
        c = np.array([F(K)**(a+2*b)])
        v = np.array([sum(F(math.comb(m,r+L-a-2*b))*d/math.comb(L,r+L-a-2*b) for r,d in enumerate(c)) for m in range(L+1)])
        for m in range(b,h+1):
            Y[:,m,i] = v*math.comb(m,b)/math.comb(h,b)
    if split>1:
        # de Casteljau segmentation x-direction
        def sub(Y,levels):
            if levels==1:
                return [Y]
            T = [Y]
            for i in range(h):
                T.append((T[-1][:,1:]+T[-1][:,:-1])/2)
            return (sub(np.stack([t[:,0] for t in T],axis=1),levels//2)+
                    sub(np.stack([t[:,-1] for t in T[::-1]],axis=1),levels//2))
        Y = np.stack(sub(Y,split))
    return Y.reshape(-1,len(mon))

if __name__=='__main__':
    np.set_printoptions(linewidth=140,precision=9,suppress=True)
    for l,D,q in [(0,[.51,.55,1.,1.41,3],0),(0,[.51,.55,1.,1.41,3],.89**2),(1,[2,2.01,3,4],.89**2),
                  (2,[3,3.01,4],0),(2,[3,3.01,4],.89**2),(4,[5,5.01,6],.89**2)]:
        B=radial(l,D,q,15)
        print('ell',l,'D',D,'q',q)
        print('levels', B[:6].sum(axis=1).T,'min',B.min())
    print('angular',angular(7))
    print('kernel1',kernel(5,.55)[1])

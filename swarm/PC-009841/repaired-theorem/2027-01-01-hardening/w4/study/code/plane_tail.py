"""Finite, rational test of the C9 comparisons at different Takagi spectra.
No random matrix generation. Tests the algebra for a symmetric pair amplitude D.
"""
from math import comb,prod,factorial as fact
from fractions import Fraction as F
from finite_spin import blocks,occ,normal,up,dim
import sympy as s
assert __debug__
def GF(lam,N,sqrt=True):
    # independent geometric series multiplied coefficient by coefficient
    ans=[F(1)]+[F(0)]*N
    for x in lam:
        add=[x**i*(F(comb(2*i,i),4**i) if sqrt else 1) for i in range(N+1)]
        ans=[sum(a*b for a,b in zip(ans,add[i::-1])) for i in range(N+1)]
    return ans

def direct(n,D):
    # unnormalised pair amplitudes in the monomial basis
    def A(x):
        if any(i%2 for i in x): return 0
        return prod(d**(i//2)/fact(i//2) for i,d in zip(x,D))/2**(n//2)
    p=[s.S.Zero]*(n+1)
    for B,W,P in blocks(n,len(D)):
        u=s.Matrix([A(x)*A(y) for x,y in B])
        for j,Q in enumerate(P): p[j]+=(u.T*W*Q*u)[0]
    return list(map(F,p))

def run(D,n):
    N=n//2
    h=len(D)
    x=[v*v for v in D]
    g=GF(x,n)
    H=GF(x[::2],n,False)
    p=direct(n,D)
    assert sum(p)==g[N]**2 and min(p)>=0
    assert all(g[i]<=H[i]<=(2*i+1)*g[i] for i in range(n+1))
    assert all(H[i]**2>=H[i+1]*H[i-1] for i in range(1,n))
    m=3*h; k=h
    G=[up(F(k,2),i)*dim(2*i,h)/(fact(i)*dim(2*i,m)) for i in range(n+1)]
    M0=max(g[i]/g[N]*G[N]/G[i] for i in range(n+1))
    U=[]
    for l in range(N+1):
        S=1
        for d in range(1,l+1): S*=G[N+1]/G[N]
        # use steps of length 1 to exercise every ratio in the splitting argument
        V=((4*N+1)*M0)**(l+2)*G[N-l]/G[N]*S
        assert g[N+l]*g[N-l]/g[N]**2<=V
        U.append(V)
    for u in (F(1),F(11,10),F(4,3),F(2),F(7)):
        c2=(u+2+1/u)/4
        s2=c2-1
        def P(j):return sum(comb(j,i)**2*c2**(j-i)*s2**i for i in range(j+1))
        matrix=sum(v*P(j) for j,v in enumerate(p))
        upper=sum(g[N+l]*g[N-l]*u**(2*l) for l in range(-N,N+1))
        assert matrix<=upper
        for j in range(n+1):
            assert sum(p[j:])*u**j/(2*n+1)<=matrix
            assert sum(p[j:])/g[N]**2 <= (2*n+1)*u**(-j)*sum(u**(2*l)*U[abs(l)] for l in range(-N,N+1))
    print("n",n,"Takagi",*map(str,D),"| g_N",g[N],"p_W(n)",p[-1]/g[N]**2,flush=True)

if __name__=='__main__':
    for D,n in [([1,0],6),([1,1],8),([1,F(2,3)],10),
                ([1,F(1,2),F(1,2)],6),([F(3,4),F(2,3),F(1,4)],4),
                ([1,F(3,5),F(1,2),F(1,3)],4)]:
        run(list(map(F,D)),n)
    print("Exact C9 algebra checks passed.")

"""Exact rational check of B.3 via a different pinning and of B.5's cancellation.

With q_0 fixed there is no determinant for the direction of the mean.
Use the permanent of an integer covariance to evaluate independent
two-component real Gaussians, equivalently one circular complex Gaussian.
Python 3 standard library.
"""
from fractions import Fraction as Rat
from functools import lru_cache
from itertools import permutations
from math import lcm, prod

class Square:
    def __init__(self,n):
        self.n=n
        self.v=v=n*n
        self.x=range(v)
        self.steps=(n,n*(n-1),1,n-1)
        self.edges=[(i,self.plus(i,s)) for i in self.x for s in (n,1)]
        self.neg=[(n-i//n)%n*n+(-i)%n for i in self.x]
        # K G = delta_0 -1/v and sum G=0, in dihedral orbits
        def rep(i):
            a,b=divmod(i,n)
            return tuple(sorted((min(a,n-a),min(b,n-b))))
        reps=sorted(set(map(rep,self.x)))
        m=len(reps)
        ind=[reps.index(rep(i)) for i in self.x]
        mat=[[Rat(0) for _ in range(m+1)] for _ in reps]
        for j,l in enumerate(reps):
            if j==0:
                for k in ind: mat[0][k]+=1
                continue
            i=ind.index(j)
            mat[j][j]=4*Rat(1)
            for s in self.steps: mat[j][ind[self.plus(i,s)]]-=1
            mat[j][-1]=Rat(-1,v)
        for i in range(m):
            div=mat[i][i]
            mat[i]=[a/div for a in mat[i]]
            for j in range(m):
                if i==j: continue
                mat[j]=[a-b*mat[j][i] for a,b in zip(mat[j],mat[i])]
        self.G=G=[mat[k][-1] for k in ind]
        assert sum(G)==0
        for i in self.x:
            assert v*(4*G[i]-sum(G[self.plus(i,s)] for s in self.steps))==v*(i==0)-1
        grad=[[G[self.plus(i,s)]-G[i] for s in self.steps] for i in self.x]
        self.j0=sum(sum(x*x for x in row)**2 for row in grad)
        self.j1=sum(grad[i][a]**2*(grad[self.plus(i,s)][d]-grad[i][d])**2
                for i in self.x for a,s in enumerate(self.steps) for d in range(4))
        g=G[0]
        self.A=Rat((v-1)**2,8*v)-g
        self.B=v*(self.j0/8+self.j1/16+Rat(1,64))-g*g/2-g/4+g/(4*v)-Rat(3,64)+Rat(3,64*v)-Rat(1,64*v*v)
    def plus(self,i,j):
        n=self.n
        return (i//n+j//n)%n*n+(i+j)%n
    def pinned(self):
        v=self.v
        G=self.G
        den=lcm(*(z.denominator for z in G))
        V=[int(den*z) for z in G]
        cov=[[V[self.plus(i,self.neg[j])]-V[i]-V[j]+V[0] for j in self.x] for i in self.x]
        for i in range(1,v):
            for j in range(1,v):
                assert 4*cov[i][j]-sum(cov[self.plus(i,s)][j] for s in self.steps)==den*(i==j)
        @lru_cache(None)
        def mom(L):
            return Rat(2**len(L)*sum(prod(cov[i][j] for i,j in zip(L,perm)) for perm in permutations(L)),
                       den**len(L))
        first,second={},{}
        def add(h,I,a):
            if 0 in I: return
            I=tuple(sorted(I))
            h[I]=h.get(I,0)+a
        for i in self.x:
            add(first,[i],4)         # 8 L1
            add(second,[i,i],4)      # 16 L2
        for i,j in self.edges:
            for a,k in [(i,1),(j,-1)]:
                for b,h in [(i,1),(j,-1)]:
                    add(first,[a,b],-k*h)
                    for c in (i,j):
                        add(second,[a,b,c],-k*h)
        A=sum(a*mom(I) for I,a in first.items())/8
        L2=sum(a*mom(I) for I,a in second.items())/16
        B=L2+sum(a*b*mom(tuple(sorted(I+J))) for I,a in first.items() for J,b in first.items())/128-A*A/2
        return A,B

for n in [4,5,6,8]:
    z=Square(n)
    t=Square(2*n)
    A,B=z.pinned()
    print("n",n,"pinned",A,B,"B.3",z.A,z.B)
    assert (A,B)==(z.A,z.B)
    v=z.v
    x,y=z.G[0],t.G[0]
    lhs=4*z.B-t.B+(4*A-t.A)**2/6
    rem=lhs-v*(z.j0-t.j0)/2-v*(z.j1-t.j1)/4
    rhs=2*(x-y)**2/3+3*(4*x+y)/(32*v)-Rat(3,64)+Rat(15,256*v)-Rat(51,2048*v*v)
    print("B.5 regular part",rem,"discrepancy",rem-rhs)
    assert rem==rhs


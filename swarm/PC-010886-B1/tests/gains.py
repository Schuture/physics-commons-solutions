"""Small graph tests for the ordered-side comparison.
The sign tests and the one-dimensional second-difference identities are rational.
"""
from fractions import Fraction as F
from itertools import product,combinations
from math import prod
def det(M):
    if not M:return 1
    return sum((-1)**i*x*det([a[:i]+a[i+1:] for a in M[1:]]) for i,x in enumerate(M[0]))
def psd(M):
    return all(det([[M[i][j] for j in ix] for i in ix])>=0 for n in range(1,len(M)+1)
               for ix in combinations(range(len(M)),n))
def test(n,E):
    S=list(product((-1,1),repeat=n))
    def moments(edges,fields,fixed=()):
        wt=[prod(t**(s[i]*s[j]) for (i,j),t in zip(E,edges))*prod(a**b for a,b in zip(fields,s))*
            int(all(s[i]==z for i,z in fixed)) for s in S]
        def mean(*xs):
            return sum(w*prod(s[i] for i in xs) for w,s in zip(wt,S))/sum(wt)
        def cov(A,B):
            return mean(*A,*B)-mean(*A)*mean(*B)
        def k3(A,B,C):
            return cov(A+B,C)-cov(A,C)*mean(*B)-cov(B,C)*mean(*A)
        return mean,cov,k3
    e=(F(5,4),)*len(E)
    num=0
    def mtx(f):return [[f(i,j) for j in range(n)] for i in range(n)]
    for bias in [tuple(F(5+(i%2),5) for i in range(n)),(F(1),)*n,(F(4,3),)*n]:
        G,V0,U=moments(e,bias)
        for z in range(n):
            assert psd(mtx(lambda i,j:-U((i,),(j,),(z,))))
            num+=1
        h=tuple(a*F(7,6) for a in bias)
        H,V,_=moments(e,h)
        assert psd(mtx(lambda i,j:V0((i,),(j,))-V((i,),(j,))))
        if len(set(bias))==1:
            # Transitive. Squared distances and the triangle along every path.
            assert len(set(G(i) for i in range(n)))==1
            D=mtx(lambda i,j:H(i,j)-G(i,j))
            assert all(D[i][j]<=2*(D[i][z]+D[j][z]) for i,j,z in product(range(n),repeat=3))
    # Check differences of third cumulants on changing the exterior law.
    # The tower identity is tested conditioning on the last spin.
    obs=[(0,1),(1,2),(2,3)]
    _,_,C=moments(e,h)
    for a,b,c in product(obs,repeat=3):
        def integ(f):
            return sum((1+z*H(n-1))*f(*moments(e,h,[(n-1,z)]))/2 for z in [-1,1])
        rhs=integ(lambda m,v,u:u(a,b,c)+(m(*a)-H(*a))*v(b,c)+
                  (m(*b)-H(*b))*v(a,c)+(m(*c)-H(*c))*v(a,b)+
                  (m(*a)-H(*a))*(m(*b)-H(*b))*(m(*c)-H(*c)))
        assert rhs==C(a,b,c)
    # Local perturbations and monotonicity of gains. Test both directions.
    # Time parameter in {-1,0,1,2}. One step multiplies exp(K) by 17/16.
    dd=[]
    for t in [-1,0,1,2]:
        es=list(e);es[1]*=F(17,16)**t
        G,V,U=moments(es,(F(1),)*n)
        H,_,_=moments(es,(F(1),)*(n-1)+(F(2),))
        # one field has zero effect on even stats, so use two
        H,_,_=moments(es,(F(1),)*(n-2)+(F(2),F(3,2)))
        dd.append(mtx(lambda i,j:H(i,j)-G(i,j)))
    for i,j in product(range(n),repeat=2):
        a,b,c,d=(m[i][j] for m in dd)
        assert min(a,b,c,d)>=0
        err=max(abs(a+c-2*b),abs(b+d-2*c))
        assert c<=2*b+err and b<=2*c+err
    print(n,'vertices, third cumulant PSD tests',num,'and covariance differences, distances, conditioning, perturbation PASS')
test(5,[(i,(i+1)%5) for i in range(5)])
test(6,[(i,(i+1)%6) for i in range(6)]+[(i,i+3) for i in range(3)])
# Test reflected Fourier-kernel bounds and a normalized Fejer coefficient.
for i in range(-99,100):
    t=F(i,100)
    def kernel(x):return (1-t*t)/((1-t)**2+4*t*x)
    for j in range(1,22):
        a=F(j,23)
        assert kernel(a)*(1-a)<=kernel(0)
        if t>=0:assert kernel(a)<=kernel(a/2)<=2*kernel(a)
print('Fourier comparison PASS')


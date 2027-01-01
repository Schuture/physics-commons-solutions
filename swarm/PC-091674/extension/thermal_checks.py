"""Rational finite checks of identities in A13--A15."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, comb
from collections import Counter


def wick(indices,conjugates):
    return (prod_fac(Counter(indices)) if sorted(indices)==sorted(conjugates) else 0)


def prod_fac(count):
    out=1
    for n in count.values():
        out*=factorial(n)
    return out


def quadratic_product(kernels):
    """Independent circular complex normals of unit variance, explicit moments."""
    n=len(kernels[0])
    out=Q(0)
    for ij in product(range(n),repeat=2*len(kernels)):
        w=wick(ij[::2],ij[1::2])
        if w:
            for k,A in enumerate(kernels):
                w*=A[ij[2*k]][ij[2*k+1]]
            out+=w
    return out


def quadratic_checks():
    # Nonuniform source probabilities with rational square roots.
    x=[Q(-2,3),Q(1,5),Q(1)]
    sq=[Q(1,3),Q(2,3),Q(2,3)]
    w=[p*p for p in sq]
    assert sum(w)==1
    n=range(3)
    K=[[Q(1,1+(i-j)**2) for i in n] for j in n]
    def A(j):
        return [[sq[i]*sq[k]*K[i][k]*(x[i]**j+x[k]**j)/2 for i in n] for k in n]
    def m(j):
        return sum(w[i]*x[i]**j for i in n)
    for i,h,f in [(0,0,0),(1,1,2),(2,3,4),(3,5,2),(6,8,3)]:
        a,b,c=[A(j) for j in [i,h,f]]
        assert quadratic_product([a])==m(i)
        ab=quadratic_product([a,b])
        lhs=2*(ab-m(i)*m(h))
        rhs=sum(w[j]*w[k]*K[j][k]**2*(x[j]**(i+h)+x[j]**i*x[k]**h)
                for j,k in product(n,repeat=2))
        assert lhs==rhs
        lhs=quadratic_product([a,b,c])-ab*m(f)-m(i)*quadratic_product([b,c])
        lhs+=2*m(i)*m(h)*m(f)-m(h)*quadratic_product([a,c])
        rhs=sum(w[j]*w[k]*w[l]*K[j][k]*K[k][l]*K[l][j]
                *(x[j]**i+x[k]**i)*(x[k]**h+x[l]**h)*(x[l]**f+x[j]**f)
                for j,k,l in product(n,repeat=3))/4
        assert lhs==rhs
    # (R12) as a polynomial identity in the twist weights.
    z=[Q(3,4),Q(2,5),Q(-1,2)]
    def mu(k):
        return sum(w[i]*z[i]**2*x[i]**k for i in n)
    def edge(j):
        return [[sq[i]*sq[k]*z[i]*z[k]*sum(x[i]**p*x[k]**(j-p)
                    for p in range(j+1)) for i in n] for k in n]
    for i in range(8):
        assert quadratic_product([edge(i)])==(i+1)*mu(i)
        for j in (i,i+1):
            assert (quadratic_product([edge(i),edge(j)])
                    ==(i+1)*(j+1)*mu(i)*mu(j)+
                    sum(mu(p+q)*mu(i+j-p-q)
                        for p in range(i+1) for q in range(j+1)))


def disk_moments():
    # Constant harmonic of cos(t)^j sin(t)^(2k+2) in the cap proof
    # from raw Laurent polynomial coefficients. The full disk moment
    # divided by pi-normalization follows alternatively by polar coordinates.
    for j in range(28):
        for k in range(14):
            d=j+2*k+2
            if j%2:
                continue
            h=j//2
            const=Q(sum(comb(j,i)*comb(2*k+2,d//2-i)*(-1)**(k+1+d//2-i)
                       for i in range(j+1) if 0<=d//2-i<=2*k+2),2**d)
            full=Q(factorial(2*h)*factorial(2*k),
                   4**(h+k)*factorial(h)*factorial(k)*factorial(h+k+1))
            assert 2*const/(2*k+1)==full
    # Euler recursion and power-series identity (B16).
    m=66
    D=[Q(1,4**i*factorial(i)*factorial(i+1)) for i in range(m+1)]
    A=[Q(1),Q(-1,4),Q(0)]
    for j in range(2,m):
        right=(2*D[j-1]-8*j*D[j])/4
        A.append((A[j]+right)/((2*j+2)*(2*j-2)))
    for j in range(m):
        lhs=sum(A[k]*D[j-k] for k in range(j+1))
        lhs-=sum(4*k*(j+1-k)*A[k]*D[j+1-k] for k in range(1,j+1))
        lhs+=sum(k*(j-k)*D[k]*D[j-k] for k in range(1,j))
        assert lhs==int(j==0)


def count_scores():
    # Posterior gamma moments with M unresolved cells in one detector.
    # Integrate the two terms in (T4) and compare the derivative of the
    # negative binomial marginal. This also includes a zero-count result.
    for M,r,B in product((1,2,5,40),(Q(1,3),Q(1)),(Q(1,128),Q(1),Q(61,3))):
        for n in range(12):
            EY=(M+n)/(1/r+B)
            n_inv=(1/r+B)*n/(M+n-1) if n else 0
            loc=(n-1)*n_inv-2*n*B+B*B*EY
            mean=M*(n_inv-B)
            assert loc+mean==n/r-(n+M)*B/(1+B*r)
    # Merging before covariance subtraction, test over all bit records.
    for M in (1,2,3,4):
        total=Q(0)
        for row in product((0,1),repeat=2*M):
            bins=[]; internal=[]
            for s in (row[:M],row[M:]):
                allclicks=[1+y for y in s for _ in range(1+y)]
                bins.append(sum(allclicks))
                internal.append(sum(allclicks)**2-sum(x*x for x in allclicks))
            total+=Q(sum(internal)-2*bins[0]*bins[1],2*M)
        # Each cell gives one click of weight 1 or two of weight 2.
        assert total/2**(2*M)==4-Q(5,2)**2


def check():
    disk_moments()
    quadratic_checks()
    count_scores()
    print("thermal Gaussian products, cap moments and binned score checks passed")
    print("disk generating-series inverse verified through degree 130")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()


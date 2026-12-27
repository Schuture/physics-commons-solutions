"""Checks for the generalized-free-field obstruction in NOTES.md."""
from math import factorial
from fractions import Fraction as F
from radial import require
from test_blocks import wick,angular_coeff


def kernel(N):
    # Series coefficients of (1-2*r*z+r^2)^(-1).
    u=[F(1)];v=[]
    for n in range(N+1):
        terms=[]
        for j in range(n+1):
            terms.append(sum(q*angular_coeff(h,j) for h,q in enumerate(u)))
        require(min(terms)>=0 and sum(terms)==n+1,'inversion Gram matrix')
        require(terms[-1]>0,'top spin')
        v,u=u,[a-b for a,b in zip([0]+[2*q for q in u],v+[0,0])]
    print('PASS nonnegative angular coefficients at levels 0 through',N)


def H(q,r):
    lengths=(2*r,1+r,1-r,1-r,1+r,F(2))
    value=F(0)
    for edge,f in wick(q):
        for L,n in zip(lengths,edge):f/=L**(2*n)
        value+=f
    return value*2**sum(q)*r**(q[0]+q[1])


def main():
    kernel(20)
    orders=((1,1,1,1),(2,2,2,2),(1,1,2,2),(2,1,1,2),(1,2,1,2))
    for p in (F(1,7),F(3,8),F(7,9),F(22,25)):
        a=(1-p*p)/(1+p*p)
        b=2*p/(1+p*p)
        r=(a/(1+b))**2
        s=(b/(1+a))**2
        for q in orders:
            z=q[2],q[1],q[0],q[3]
            require(b**sum(q)*H(q,r)==a**sum(q)*H(z,s),'Wick crossing')
    # The only three-point edges are fixed by the number of field lines.
    def square(a,b,c):
        n=(a+b-c)//2
        m=(a+c-b)//2
        l=(b+c-a)//2
        require(n+m==a and n+l==b and m+l==c,'edge degrees')
        return F(factorial(a)*factorial(b)*factorial(c),(factorial(n)*factorial(m)*factorial(l))**2)
    require(square(1,1,2)==2 and square(2,2,2)==8,'Wick OPE constants')
    require(F('1.2')**2<2 and F('2.4')**2<8,'counterexample comparison')
    print('PASS five Wick orderings at four points and squared OPE coefficients 2, 8')


if __name__=='__main__':main()

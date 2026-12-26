"""Exact verification of the two signs in XXX.2. No floating-point steps."""
from helix_powers import generate
from fractions import Fraction

def polynomial(c):
    # z^j+z^(-j) at x=(z+z^(-1))/2
    u,v=[2],[0,2]
    p=[c[0]]+[0]*(len(c)-1)
    for a in c[1:]:
        for j,x in enumerate(v):
            p[j]+=a*x
        w=[0]+[2*x for x in v]
        for j,x in enumerate(u):
            w[j]-=x
        u,v=v,w
    return p

def discriminant(p):
    n=len(p)-1
    m=2*n-1
    a=p[::-1]
    b=[x*(n-j) for j,x in enumerate(a[:-1])]
    mat=[]
    for f in [a,b]:
        for j in range(m+1-len(f)):
            mat.append([Fraction(x) for x in [0]*j+f+[0]*(m-j-len(f))])
    d=Fraction((-1)**(n*(n-1)//2),a[0])
    for j in range(m):
        if mat[j][j]==0:
            i=next(i for i in range(j+1,m) if mat[i][j])
            mat[i],mat[j]=mat[j],mat[i]
            d=-d
        d*=mat[j][j]
        for i in range(j+1,m):
            q=mat[i][j]/mat[j][j]
            for k in range(j,m):
                mat[i][k]-=q*mat[j][k]
    assert d.denominator==1
    return d.numerator

def verify():
    for k,a,b in generate(2,4,32):
        if k in (17,32):
            c=a if k==17 else b
            p=polynomial(c)
            assert len(p)==1+k//4
            d=discriminant(p)
            print('k',k,'endpoint','A' if k==17 else 'B')
            print('Fourier',c,'\npolynomial ascending',p)
            print('discriminant',d)
            assert d<0
if __name__=="__main__":
    verify()


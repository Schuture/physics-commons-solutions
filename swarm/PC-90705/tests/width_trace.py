"""Padded strips, matched column weights and reflection for a width step. Numerical."""
from spin import *
from math import pi
from auxiliary import half
from width import difference,pair

def strip(m,l,a):
    # Stack m vertices. A contraction occupies l vertical spins at the seam.
    T0=half(m,.5)
    base=2**m
    def build(A,k):
        if k==0:return np.eye(base)*A[0,0]
        B=A.reshape(2,2**(k-1),2,2**(k-1))
        return sum(T0[s,t]@build(B[t,:,s,:],k-1) for s in range(2) for t in range(2))
    return build(a,l)

def flipped(a,l):
    ix=bits(l)[:,::-1]@(1<<np.arange(l-1,-1,-1))
    return a.conj()[np.ix_(2**l-1-ix,2**l-1-ix)]

def check(n,m,l,rng):
    a=randmat(rng,2**l,2**l)
    a/=opnorm(a)
    c=strip(m,l,a)
    t=T(m)
    p=lambda x,k:np.linalg.matrix_power(x,k)
    z=np.trace(p(t,n))
    aa=np.kron(a,np.eye(2**(n-l)))
    hs=np.linalg.norm(c)**2
    Z=np.trace(p(t,2*l))
    assert hs<=Z+1.e-10
    mat=np.kron(a,flipped(a,l))
    direct=np.trace(p(T(2*l),m)@mat)
    assert abs(hs-direct)<Z*1.e-10
    vertical=lambda y:np.trace(p(pair(n,n-2,y),m)@aa)
    cols=lambda y:p(t,n-l-2)@T(m,.5-1j*y)@T(m,.5+1j*y)
    hor=lambda y:np.trace(c@cols(y))
    errors=[abs(vertical(y)-hor(y))/z for y in (0,.031,.121,.219)]
    assert max(errors)<1.e-10
    # Normalize the two displaced columns by their own vacuum eigenvalues.
    x=marshall(m)*ground(m)[1]
    def R(y):
        v=T(m,.5+1j*y)
        return v/(x@v@x)
    U=R(0)
    F=lambda y:R(y)@R(-y)
    assert np.linalg.norm(F(.029)-F(-.029))<1.e-11
    c2=difference(F)
    D=p(U,4)-p(U,2)-2/pi**2*c2
    err=np.linalg.norm(p(U,n-l-2)@D)
    shift1=abs(np.trace(c@p(U,n-l-2)@D))
    assert shift1<=np.sqrt(Z)*err+1.e-10
    angles=np.exp(2j*pi*np.arange(9)/9)/4
    for w in angles:
        v=R(w)
        assert opnorm(v)<=1.+1.e-10
    d2=difference(lambda y:c@p(U,n-l-2)@F(y))
    assert np.linalg.norm(d2-c@p(U,n-l-2)@c2)<1.e-7
    print(n,m,l,' '.join(f'{f:.6g}' for f in [max(errors),hs/Z,shift1/(np.sqrt(Z)*err)]))
def window(m):
    x=ground(m)[1]*marshall(m)
    def R(y):
        v=T(m,.5+1j*y)
        return v/(x@v@x)
    U=R(0)
    F=lambda y:R(y)@R(-y)
    c2=difference(F)
    d,R=np.linalg.eigh(U)
    test=(abs(d)>np.exp(-2.))&(abs(d)<1-1.e-6)
    vals=-np.log(abs(d[test]))
    coeff=np.diag(R[:,test].T@c2@R[:,test]).real
    approx=-pi**2*vals*d[test]**2
    err=np.max(abs(coeff-approx)/(vals**2))
    err2=np.max(abs((d[test]**2-1)*d[test]**2-2/pi**2*coeff)/vals**2)
    assert err<10 and err2<4
    print(m,"%.8g %.8g"%(err,err2))
if __name__=="__main__":
    rng=np.random.default_rng(953)
    print("N M padding   rotated trace error, strip squared norm bound ratio, interpolation Cauchy-Schwarz ratio")
    for n in (4,6,8):
        for l in (n//2,n//2+1):
            if l>n-2 or l>4:continue
            for m in (4,6):check(n,m,l,rng)
    print("M   largest normalized column coefficient error and step error")
    for m in (4,6,8,10):window(m)
    print("PASS")


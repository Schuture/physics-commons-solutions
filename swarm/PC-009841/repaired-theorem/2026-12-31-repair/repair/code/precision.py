"""Numerical check of the logarithmic-input comparison. No certification by samples."""
import mpmath as mp
import random
mp.mp.dps=90
rng=random.Random(71461542)
def uniform():
    return mp.mpf(2*rng.getrandbits(240)+1)/2**241
def cn(i,j):
    return mp.sqrt(-mp.log(uniform()))*mp.expjpi(2*uniform())
def fro(A):
    return mp.norm(A)
def dyadic(z,b):
    return (mp.nint(z.real*2**b)+mp.j*mp.nint(z.imag*2**b))/2**b

def test(m):
    nu=mp.sqrt(2)
    k=m//2
    tau=mp.mpf(2)**-15
    for b in range(1,100):
        d=mp.mpf(2)**(-b)
        v=mp.nint(nu/d)*d
        if v>2*d and m*d*d<=tau*tau*(v-d): break
    err=mp.sqrt(1-mp.cosh(mp.asinh(mp.sqrt(v))-mp.asinh(mp.sqrt(nu)))**(-k))
    sigma=tau/(64*(1+v)*(m+1))
    b_in=int(mp.ceil(mp.log(2*m/(sigma*tau),2)))
    U=mp.qr(mp.matrix(m,m).apply(lambda x:cn(0,0)))[0]
    Ud=U.apply(lambda z:dyadic(z,b_in))
    shift=fro(Ud-U)/sigma
    G=mp.matrix(m,m).apply(lambda x:cn(0,0))
    X=U+sigma*G
    B=120
    Xd=X.apply(lambda z:dyadic(z,B+48))
    vals,vecs=mp.eighe(X.H*X)
    V=X*vecs*mp.diag([1/mp.sqrt(t) for t in vals])*vecs.H
    S=mp.eye(m)
    D=mp.eye(m)-Xd.H*Xd
    p=mp.eye(m)
    for l in range(1,B+17):
        p=(p*D)*mp.mpf(2*l-1)/(2*l)
        S+=p
    diff=2**B*fro(Xd*S-V)
    A=U[:,:k]*U[:,:k].T
    C=V[:,:k]*V[:,:k].T
    circuit=mp.sqrt(1-(1+v)**(-k)/abs(mp.det(mp.eye(m)-(v/(1+v))*A.H*C)))
    bound=4*(1+v)*fro(V-U)
    assert err<tau and shift<tau and diff<mp.mpf(1)/8 and circuit<bound
    print(m,k,b,b_in,*[mp.nstr(t,9) for t in (err/tau,shift/tau,diff,circuit/bound)])
print('m k mean_bits circuit_bits mean_error/tau translated_shift/tau polar_error*2^120 circuit_error/bound')
for m in [4,8,12]: test(m)

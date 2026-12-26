"""Log convexity on the strip, paired columns and rectangle estimates."""
import numpy as np
from spin import T, bits, ground, marshall
from auxiliary import loc, P
from scipy.linalg import norm
from bethe import roots, pi

def columns(p,z):
    q=1-z.conjugate()
    M=np.eye(2).reshape(2,2,1,1)
    G=np.array([[1.]])
    for i in range(2*p):
        L=loc([z,q][i%2]).reshape(2,2,2,2).transpose(0,2,1,3)
        M=np.einsum('abij,bckl->acikjl',M,L).reshape(2,2,2**(i+1),2**(i+1))
        if i%2==0:
            G=np.kron(G,P@loc(z-q))
    V=M[0,0]+M[1,1]
    assert np.linalg.eigvalsh(G).min()>0
    err1=norm(G@V-V.conj().T@G)/norm(G@V)
    n=4
    U=T(n,z)
    x=np.trace(np.linalg.matrix_power(U@U.conj().T,p))
    y=np.trace(np.linalg.matrix_power(V,n))
    return err1,abs(x-y)/abs(x)

def tc(n,z):
    x=ground(n)[1]*marshall(n)
    return np.log(abs(x@T(n,z)@x))

def lc(n,z):
    u=roots(n,0)
    x=1-2*z
    Q=lambda x: np.prod(x-2j*u)
    if x==0 and n%4!=0:
        D=(2*n-np.sum(1/(1+u*u)))/pi
        return np.log(2*pi*D)+np.log1p(1/u[u>0]**2).sum()-n*np.log(2)
    return np.log(abs(((1-z)**n*Q(x-2)+z**n*Q(x+2))/Q(x)))

def physical(n):
    u=roots(n,0)
    return n/4-np.sum(2/(1+4*u*u))

def main():
    for z in [.25-.1j,.65+.27j,.04+.8j,.5,.5-.77j,.97+2j]:
        err1,err2=np.max([columns(p,z) for p in (1,2,3)],axis=0)
        vals=[tc(n,z) for n in (4,6,8)]
        assert np.max(abs(np.array(vals)-[lc(n,z) for n in (4,6,8)]))<1e-10
        convex=vals[0]-2*vals[1]+vals[2]
        print(f'u={str(z):16}  metric {err1:.3e}   trace {err2:.3e}   convexity slack {convex:.6e}')
        assert max(err1,err2)<1e-10 and convex>-1e-10
    print(' N     h(1/2)         edge derivative       quotient vs pi       sup error sin')
    for n in [4,6,12,24,48,80]:
        h=lambda z:n*(lc(n,z)-2*lc(3*n,z)+lc(5*n,z))
        d=-2*n*(physical(n)-2*physical(3*n)+physical(5*n))
        y=np.linspace(0,1,31)
        vals=np.array([h(t) for t in y])
        assert vals.min() > -1e-9
        print(f'{n:3d}   {h(.5):.9f}         {d:.9f}            {d/h(.5)-pi: .7f}        {max(abs(vals-h(.5)*np.sin(pi*y))):.6e}')
    print('Sine moments for nonnegative boundary data on a rectangle')
    y=np.linspace(0,1,2001)
    a=(1+np.cos(2*np.pi*y))*(y<.33)
    b=2*np.mean(a[None,:]*np.sin(pi*y[None,:]*np.arange(1,51)[:,None]),axis=1)
    m=np.arange(1,len(b)+1)
    assert np.all(abs(b)<=m*b[0]+1e-12)
    for H in [1,2,4]:
        c=b/(2*np.cosh(pi*m*H))
        center=np.sum(c*np.sin(pi*m/2))
        d=np.sum(c*pi*m)
        print(f'H={H} ratio err {abs(d/center-pi):.7g}, scaled {abs(d/center-pi)*np.exp(pi*H):.7f}')
        assert abs(d/center-pi)*np.exp(pi*H)<24
    print('PASS')

if __name__=='__main__': main()

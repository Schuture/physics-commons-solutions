"""Numerical checks of the two reshapes, strip bound and curvature inequality."""
from spin import *
from scipy.special import loggamma

def normal(z):
    def r(t):
        return loggamma(1+t/2)-loggamma(.5+t/2)
    return 2*np.exp(r(z)+r(1-z))

B = np.array([[-1.,0,0,0],[0,0,1.,0],[0,1.,0,0],[0,0,0,-1.]])

def diamond(a,b,z):
    w=(np.eye(4)+z*B)/normal(z)
    U=np.eye(2**(a+b))
    for j in range(b):
        # move the j-th incoming bit of B to the (j+1)-st site
        for k in range(a+j-1,j-1,-1):
            U=np.kron(np.eye(2**k),np.kron(w,np.eye(2**(a+b-k-2)))) @ U
    return U

def rotate(a,b,U):
    return U.reshape(2**b,2**a,2**a,2**b).transpose(1,3,2,0).reshape(U.shape)

def power(r,z):
    s,u=np.linalg.eigh(r)
    mask=s>1.e-13
    return (u[:,mask]*s[mask]**z) @ u[:,mask].conj().T

def strip(v,a,b,c,d,z):
    n=a+b+c+d
    rc=reduce(v,n,range(c))
    rd=reduce(v,n,range(n-d,n))
    ca=reduce(v,n,range(c+a))
    cb=reduce(v,n,range(c+b))
    x=(power(ca,z/2) @ v.reshape(2**(c+a),-1)).flatten()
    y=(power(cb,z.conjugate()/2) @ v.reshape(2**(c+b),-1)).flatten()
    mid=np.kron(power(rc,-z/2),np.kron(diamond(a,b,z),power(rd,-z/2)))
    return np.vdot(y,mid @ x)

if __name__=='__main__':
    print("diamond errors  unitary  rotated-unitary")
    for a,b in [(1,1),(1,2),(2,2),(2,3),(1,4),(4,2),(3,4)]:
        e,f=0.,0.
        for y in [0.,.8,-2.1,8.2]:
            u=diamond(a,b,1j*y)
            w=rotate(a,b,diamond(a,b,1+1j*y))
            e=max(e,opnorm(u @ u.conj().T-np.eye(len(u))))
            f=max(f,opnorm(w @ w.conj().T-np.eye(len(w))))
        print(a,b,'%.4g %.4g'%(e,f))
        assert max(e,f)<1e-11
    print("N   min curvature    4(e_inf-e_N)    scaled midpoint   derivative err    max strip sample")
    for n in range(4,17,2):
        E,v=ground(n)
        v=v*marshall(n)
        s=[ent(reduce(v,n,range(j))) for j in range(n//2+1)]
        s+=s[-2::-1]
        mincurv=min(2*s[j]-s[j-1]-s[j+1] for j in range(1,n))
        low=4*(.25-np.log(2)-E/n)
        mid=2*(s[n//2]-s[n//2-1])
        assert mincurv>low and mincurv>=mid-1.e-10
        err=mx=0.
        for a in range(1,n):
            for b in range(1,n-a+1):
                for c in range(n-a-b+1):
                    d=n-a-b-c
                    gap=s[c+a]+s[b+c]-s[c]-s[d]-a*b*low
                    assert gap>0
                    if n<=8 and (a,b) in [(1,1),(1,2),(2,2),(3,1),(2,3)]:
                        fun=lambda z:strip(v,a,b,c,d,z)
                        assert abs(fun(0.)-1)<1.e-11
                        h=2.e-6
                        err=max(err,abs((fun(h)-fun(-h))/(2*h)+gap/2))
                        for z in [.3,.7,1.,.9j,1.-1.5j,.2+.8j]:
                            mx=max(mx,abs(fun(z)))
        print(n,'%.10f %.10f %.10f'%(mincurv,low,3*n*n*mid/np.pi**2),
              ('%.3g %.10f'%(err,mx)) if n<=8 else '- -')
        assert err<1.e-7 and mx<1.+1.e-10
    print("PASS")


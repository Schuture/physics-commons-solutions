"""Fast approximate Newton solver by separating near and far indices.
Compile neighbor.cpp to neighbor.so next to ORBIT_KERNEL. The nonlinear
residual is still computed with the full Fourier interpolation.
"""
import sys
from fast_orbit import Orbit as Direct,ptr,ct,os,Path,np,grid,Spectrum,time,pi
dll=ct.CDLL(str(Path(os.environ['ORBIT_KERNEL']).resolve().with_name('neighbor.so')))
fac=dll.factors
fac.argtypes=[ct.c_int]*3+[ptr]*5
fac.restype=None
add=dll.localsum
add.argtypes=[ct.c_int]*4+[ptr]*4
add.restype=None
class Orbit(Direct):
    def __init__(self,s,coeffs=22,r=27):
        super().__init__(s,coeffs)
        self.r=r
        D=self.m[:,None]-self.m
        # Matrix to multiply row vectors on the right, so D[j,i]=m_i-m_j.
        self.J=np.ascontiguousarray(np.where(abs(D)>((r+.5)/s.n),1/(D+s.I),0.).T)
        assert np.all((self.J==0)==(np.abs(np.arange(s.n)[:,None]-np.arange(s.n))<=r))
        self.K=self.J**2
        self.h=(.5*self.g)**2
        self.cost=self.h@self.K
    def product(self,p,x,trans=0):
        b,n=p.shape
        u=.5*self.g*np.cos(p)
        v=self.m+u
        c=np.empty_like(v)
        z=np.empty_like(v)
        fac(b,n,self.r,self.m,self.h,v,c,z)
        # Log Taylor approximants through degree 2 for distant factors.
        U=u@self.J
        V=(u*u)@self.K
        z*=np.exp(-U-.5*V)
        c*=np.exp(U+.5*(V-self.cost)-u*(u@self.K))
        if trans:
            w=c*x
            out=-(w@self.J)-(u*w)@self.K
            add(b,n,self.r,1,self.m,v,w,out)
            return z*(w+out*u)
        w=z*x*u
        out=w@self.J-u*(w@self.K)
        add(b,n,self.r,0,self.m,v,w,out)
        return c*(out+z*x)

def test():
    rng=np.random.default_rng(49699)
    for n in [25,144,500,1056]:
        s=Spectrum(*grid(n,.815),24)
        o=Orbit(s,13)
        p=2*pi*rng.random((200,n))
        x=rng.normal(size=p.shape)
        errors=[]
        for trans in [0,1]:
            d=Direct.product(o,p,x,trans)
            z=o.product(p,x,trans)
            errors.append(np.linalg.norm(z-d)/np.linalg.norm(d))
        assert max(errors)<1.e-4
        alpha=o.abel(p)
        q,g,w=o.valgrad(alpha,tol=1.e-10)
        err=max(abs(w-p).flat)
        assert err<1.e-8
        times=[]
        for f in [Direct.product,Orbit.product]:
            t=time.perf_counter()
            for k in range(4):f(o,p,x)
            times.append((time.perf_counter()-t)/4)
        print('n',n,'relative errors',*errors,'inversion error',err,'times',*times,flush=True)
if __name__=='__main__': test()

"""Small Fourier-Galerkin checks for the low-frequency physical spectrum argument (7H).
The axial sequence is repeated with period L in these tests alone.
"""
from itertools import product
import numpy as np
from scipy.linalg import eigh,svdvals
from scipy.special import hyp0f1,gamma

def matrices(d):
    L=7.
    r=.085
    lam=5.
    rows=np.array([0,1,1,1,0,0,1])
    j=np.array(list(product(*(d-1)*[range(-1,2)],range(-3,4))))
    q=j*2*np.pi
    q[:,-1]/=L
    diff=q[:,None,:]-q[None,:,:]
    pref=(np.pi**(d/2)/gamma(d/2+1))*r**d/L
    ind=pref*hyp0f1(1+d/2,-.25*r*r*np.sum(diff**2,-1))
    ind=ind*sum(np.exp(1j*((i+.5)*diff[:,:,-1]+.5*b*diff[:,:,:-1].sum(-1)))
                for i,b in enumerate(rows))
    N=len(j)
    q[:,-1]+=.27
    n=np.zeros(d)
    n[0]=1.
    if d==3:n[:2]=[.8,.6]
    def curl(v):
        v=np.pad(v,((0,0),(0,3-d)))
        X=np.zeros((N,3,3),v.dtype)
        X[:,0,1]=-v[:,2];X[:,0,2]=v[:,1];X[:,1,2]=-v[:,0]
        return X-X.transpose(0,2,1)
    def build(s,mag):
        p=q+s*n
        H=np.diag((p*p).sum(-1))
        if not mag:return H,np.eye(N)+lam*ind
        c=curl(p)
        # magnetic 3-component augmented matrix. d=2 includes both polarisations.
        V=np.einsum('ila,ij,jlb->iajb',c,ind,c,optimize=True).reshape(3*N,3*N)
        return np.kron(H,np.eye(3))+(1/(1+lam)-1)*V,np.eye(3*N)
    return build

def test(d):
    build=matrices(d)
    for mag in (False,True):
        for s in (.001,.03,.23):
            A,W=build(s,mag)
            x,v=eigh(A,W)
            dA=(build(s+.0001,mag)[0]-build(s-.0001,mag)[0])/.0002
            alluv=v[:,x<.28]
            allz=np.linalg.eigvalsh(alluv.conj().T@dA@alluv)/(2*s)
            z=[]
            for y in x[x<.28]:
                v0=v[:,abs(x-y)<1.e-7*s**2]
                D=v0.conj().T@dA@v0
                z.append(np.linalg.eigvalsh(D)[0]/(2*s))
            z=np.array(z)
            eta=1.e-6
            v=.001*s
            T,_=build(s-1j*v,mag)
            M=T-(x[0]+1j*eta)*W
            small=svdvals(M)[-1]
            ratio=small/(eta+2*s*v)
            print('d, magnetic, s, radial derivative over 2s (broad then near each level), shifted bound ratio',d,mag,s,allz,z,ratio)
            assert np.min(z)>.8 and ratio>.79

def contour():
    # A polynomial weight removes endpoint logarithms.
    from scipy.integrate import quad
    a,b=.01,.45
    E=.031
    for eta in [1.e-2,1.e-4,1.e-6]:
        def f(z):
            return (z-a)*(b-z)/(z*z-E-1j*eta)
        z=.003
        g=quad(lambda t:f(t).imag,a,b,points=[np.sqrt(E)],epsabs=1.e-11)[0]
        h=quad(lambda t:f(t-1j*z).imag,a,b,epsabs=1.e-11)[0]+quad(
                lambda v:(f(b-1j*v)-f(a-1j*v)).real,0.,z)[0]
        print('weighted contour height, real and displaced integrals',eta,g,h)
        assert abs(g-h)<1.e-8 and g<1.
if __name__=='__main__':
    for d in [2,3]:test(d)
    contour()

# No dilution. Direct check of the mean Schur form and the axial variation
# on exact solenoidal modes of a truncated pencil.
def dense(d,lam):
    n=np.zeros(3);n[:2]=[1.,0.] if d==2 else [.6,.8]
    e=np.array([0.,0.,1.])
    m=np.cross(e,n)
    g=np.array(list(product(*(d-1)*[range(-1,2)],range(-2,3))))
    p=np.zeros((len(g),3))
    p[:,:d-1]=2*np.pi*g[:,:d-1]
    p[:,-1]=.17*g[:,-1]+.045
    mean=np.sum(np.abs(g[:,:-1]),axis=1)==0
    J=np.repeat(mean,3)
    # Alternating transverse high-fill cubes with a variable width.
    w=0.
    for l,(x,a) in enumerate([(0,.81),(.5,.57),(0,.97),(.5,.89)]):
        for_g=g[:,None]-g[None]
        h=for_g[:,:,:-1]
        dy=for_g[:,:,-1]
        w+=np.exp(2j*np.pi*(x*h.sum(axis=-1)+dy*(l+.5)/4))*(a*np.sinc(a*h)).prod(axis=-1)*np.sinc(dy/4)/4
    a=np.kron(-lam*w/(1+lam),np.eye(3))
    def curl(t):
        return 1j*np.einsum('ij,iab->iajb',np.eye(len(g)),
                   np.cross((t)[:,None,:],np.eye(3)[None,:,:]).transpose(0,2,1)).reshape(len(J),len(J))
    for s in [.0007,.013,.09]:
        q=p+s*n
        C=curl(q)
        H=np.diag(np.repeat((q*q).sum(-1),3))+C@a@C
        E,U=eigh(H)
        T=H[~J][:,~J]-E[0]*np.eye(sum(~J))
        D=(C@a)[~J][:,J]
        B=np.eye(sum(J))+a[J][:,J]-D.conj().T@np.linalg.solve(T,D)
        ev=np.linalg.eigvalsh(B)
        assert ev[0]>=min(1,1/(1+lam))-2.e-10
        k=np.where(np.linalg.norm(np.sum(U.T.reshape(len(J),-1,3)*q,axis=-1),axis=1)<1.e-8)[0][0]
        y=E[k]
        T=H[~J][:,~J]-y*np.eye(sum(~J))
        B=np.eye(sum(J))+a[J][:,J]-D.conj().T@np.linalg.solve(T,D)
        u=U[J,k]
        z=u.reshape(-1,3)
        un=z@n;uy=z@e;ua=z@m
        cu=C[J][:,J]@u
        dycu=(1j*np.cross(n,uy[:,None]*e)).ravel()
        dc=curl(n+np.zeros_like(p))
        deriv=2*s*np.eye(len(J))+np.diag(np.repeat(2*(p@n),3))+dc@a@C+C@a@dc
        value=(U[:,k].conj()@deriv@U[:,k]).real/(2*s)
        e1=abs(np.vdot(dycu,B@cu)-y/s*np.vdot(uy,uy))
        d2=s*np.vdot(un,un).real-np.linalg.norm(uy)*np.linalg.norm(p[mean,-1]*un)
        print('dense d, contrast, s, coercivity, sy identity err, integration bound excess, slope/2s',d,lam,s,ev[0],e1,d2,value)
        assert e1<2.e-9 and d2<1.e-10 and value>0
if __name__=='__main__':
    for d in [2,3]:
        for lam in [9.,-.85]:dense(d,lam)

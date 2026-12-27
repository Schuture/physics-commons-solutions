"""Oblique electric and scalar reflection kernels for height 1/3 and a 2-channel drift test."""
from oblique import *
from stack import base,build_row
from scipy.linalg import expm
def coeff(d,H,k,r,s,ell=1/3,l=1):
    ht=d-1;s=np.array(s);e=np.eye(ht)
    tau=np.sqrt(1.-s@s)
    z=np.linalg.norm(s)
    mid=s/z if z else e[0]
    if ht==1:O=mid[:,None]
    else:O=np.stack([mid,[-mid[1],mid[0]]],axis=1)
    A=np.eye(ht)/np.sqrt(tau)
    A[0,0]=np.sqrt(tau)
    G=odd_modes(d,H)
    Q=(G+k*s)@O
    alpha=np.sqrt(np.sum(Q*Q,axis=-1)-k*k)
    sym=k*k*e-Q[:,:,None]*Q[:,None,:]
    sym=A@sym@A
    sym[:,0,0]-=z*z/tau*np.sum(Q*Q,axis=-1)
    arg=(alpha-1j*k*tau)**2-np.sum(G*G,axis=1)
    F=volume(d,r)*hyp0f1(1+d/2,arg*r*r/4)
    w=abs(F)**2/(2*alpha)
    K=w*np.exp(-alpha*l*ell)
    gamma=np.einsum('i,ijk->jk',K,sym)
    first=np.linalg.norm(G,axis=1)<7
    check=np.einsum('i,ijk->jk',abs(F[first]/volume(d,r))**2,sym[first])
    return gamma,np.sum(K)/tau,check

def direct(d,H,k,r,s,ell=1/3,step=.005,ns=80):
    n=d-1
    def pair(lam):
        M,P=rows(d,H,k,r,lam,s,ns=ns,ell=ell)
        def t(j):
            A,B,C,D=star(M[0],M[j])
            return D[:n,:n]@np.linalg.inv(B[:n,:n])
        return t(0)-t(1)
    return (pair(step)+pair(-step))/(4j*step**2*k)
def gram(rng):
    # D(v) = .5 ||B||^2_F - ||B bar z||^2 + .5 |z* B bar z|^2
    # Check averaging over the common phase, including a generic skew part L.
    for pole in [False,True]:
        z=rng.normal(size=2)+1j*rng.normal(size=2)
        z/=np.linalg.norm(z)
        if pole:z=np.array([1.,0.],complex)
        v=np.array([-np.conj(z[1]),np.conj(z[0])])
        Q=np.column_stack([z,v])
        H=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
        H=(H-H.conj().T)/5
        B=Q@np.array([[.1+.7j,.8j],[.8j,0.]])@Q.T
        assert abs(v.conj()@B@v.conj())<1.e-12 and np.linalg.svd(B,compute_uv=False)[-1]>.3
        D=.5*np.linalg.norm(B)**2-np.linalg.norm(B@z.conj())**2+.5*abs(z.conj()@B@z.conj())**2
        r=abs(z[0])**2
        def test(k):
            X=expm(k*np.block([[H,B],[B.conj(),H.conj()]]))
            Y=[]
            for t in np.exp(1j*2*np.pi*np.arange(15)/15):
                f=z*t
                w=(X@np.r_[f,np.conj(f)])[:2]
                R=abs(w[0])**2/np.linalg.norm(w)**2
                Y.append([np.log(np.linalg.norm(w)),1-R if pole else (R-r)**2])
            return np.mean(Y,axis=0)
        h=.00012
        motion=(test(h)+test(-h))/(2*h*h)
        print('gap-zero vector, pole',pole,'D',D,'log stretch and test drift',motion)
        assert abs(motion[0]-.5*np.linalg.norm(B)**2)<1.e-6 and motion[1]>1.e-5
def tests():
    rng=np.random.default_rng(4629)
    for d,H in [(2,8),(3,2)]:
        h=d-1; r=.052
        for k,s in [(0.,np.zeros(h)),(.16,np.ones(h)/np.sqrt(h)*.56),
                    (1.28,np.array([3.,4.])[:h]/6.),(pi,np.array([.6,.41])[:h])]:
            g,f,M=coeff(d,H,k,r,s)
            print(f'd={d}, k={k:.4g}, s={s}, electric kernel',g.ravel(),'scalar scaled',f,'first axial sum eigenvalues',np.linalg.eigvalsh(M))
            assert np.max(np.linalg.eigvalsh(M))<-.5 and f>0.
            if k:
                d0=direct(d,H,k,r,s,ns=192 if d==2 else 64)
                err=np.linalg.norm(d0-g)/np.linalg.norm(g)
                print('   two-row coefficient',d0.real.ravel(),'relative error',err,'imaginary norm',np.linalg.norm(d0.imag))
                assert err<.002
        largest=0.
        for j in range(500):
            s=rng.normal(size=h);s*=rng.random()/np.linalg.norm(s)
            k=pi*rng.random()
            v=coeff(d,2,k,r,s)[2]
            largest=max(largest,1/abs(np.linalg.eigvalsh(v)[-1]))
            assert np.max(np.linalg.eigvalsh(v))<-.1
        print('maximum reciprocal minimum modulus on 500 samples',largest)
    gram(rng)
if __name__=='__main__':
    tests()
    print('uniform band tests passed')

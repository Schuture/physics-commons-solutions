"""Residual comparison between low and full matrices, and binary layer geometry."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm,eigh,eigvalsh,solve
rng=np.random.default_rng(665239)
def herm(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    a+=a.conj().T
    return a/norm(a,2)
def dist(a):
    return min(abs(eigvalsh(a)))
def ordinary():
    sig=0;low=0
    for r in [1,3,40,100]:
        for dt in [.0004,.003,.02,.15]:
            for j in range(24):
                g=np.r_[rng.uniform(-.4,.6,12),r*(1.+rng.random(17))*rng.choice([-1.,1.],17)]
                f=np.diag(g)-dt*herm(len(g))
                d=dist(f);c=dist(f[:12,:12])
                assert d<=c+dt**2/r+1.e-13
                if d+dt<r/2:
                    assert c<=2*d+2*dt**2/r+1.e-13
                    low=max(low,c/(2*d+2*dt**2/r))
                sig=max(sig,(d-c)*r/dt**2)
    print('ordinary outside cost %.5g projected ratio %.5g'%(sig,low))
def maxwell():
    # Magnetic / electric factorization, lifting, and uniform-in-energy comparison
    ratios=[0.]*6
    for n in [8,12]:
        l=n//2
        for d in [.01,.12,.5]:
            for j in range(32):
                p=np.r_[rng.uniform(.02,1.9,l),10+rng.uniform(1,3,n-l)]
                energy=rng.uniform(.8,1.3)
                A=np.eye(2*n)+d*(np.eye(2*n)+herm(2*n))/2
                pi=np.diag(np.r_[np.zeros(n),np.ones(n)])
                U=solve(np.eye(2*n)+pi@(A-np.eye(2*n)),np.eye(2*n))
                F=U[:,:n]
                M=(A@F)[:n]
                T=np.diag(p)-energy*M
                C=np.diag(np.r_[p,np.zeros(n)])
                B=C-energy*A
                assert norm(B@F-np.vstack([T,np.zeros_like(T)]))<1.e-12
                assert norm(M,2)<=1+d+1.e-12 and min(eigvalsh(M))>=1-1.e-12
                w,V=eigh(B);e=V[:,np.argmin(abs(w))];b=B@e
                a=norm(b)
                assert dist(T)>=a-1.e-12
                v=e[:n]
                assert norm(e-F@v)<=2*norm(b)/energy
                assert norm(T@v)<=4*norm(b)
                # correction of a high transverse tail
                low=dist(T[:l,:l])
                r=10
                assert dist(T)<=low+energy**2*norm(M,2)**2/r
                vl=v[:l]
                rhs=norm(T@v)+energy*norm(M,2)*norm(v[l:])
                assert norm(T[:l,:l]@vl)<=rhs+1.e-12
                assert norm(v[l:])<=(norm(T@v)+energy*norm(M,2))/r
                ratios=np.maximum(ratios,[a/dist(T),norm(e-F@v)*energy/(2*a),norm(T@v)/(4*a),
                    dist(T)/(low+energy**2*norm(M,2)**2/r),norm(T[:l,:l]@vl)/rhs,
                    r*norm(v[l:])/(norm(T@v)+energy*norm(M,2))])
    print('lift, correction, projection ratios',np.round(ratios,6))
def scales():
    for d in [.5,.1,.003,1.e-16]:
        Y=np.log(2/d)
        M=np.ceil(6.4e6/d**2*np.log(16/d))
        T=2.e13*M
        b=1.e5*np.sqrt(Y)
        J=np.ceil(b*T/np.pi)
        h=T/(1000*J)
        assert 1.e-8<h*np.sqrt(Y)<4.e-8
        assert .011/(M-1.5)>6.8e-10*d**2/Y
        assert (2+1/64)*d**2/(b**2-1)<2.1e-10*d**2/Y
        assert (1.e-10*d*d/Y)*(1+d)<.5*(.011/(M-1.5)-1.1e-10*d*d/Y)
        print('delta %.3g M %.5g dimensionless h %.6g margin %.6g'%(d,M,h*np.sqrt(Y),.011/(M-1.5)*Y/d**2))
    for a in [.03,.8,1.]:
        for d in [.5,1.e-5,1.e-20]:
            if d<a/100:
                x=6*d/(1-3*d)
                assert x<=7*d
                assert x*x*np.log(2/x)**2<=49*d*d*np.log(2/d)**2
    # Skew stack: two sides stay separated, slope decreases with the number of sheets.
    for width in [.01,.001,.0001]:
        E=np.array([[2.,.4,.7],[-.3,.7,1.],[.08,.2,1.]])
        rows=np.linalg.inv(E)
        normal=rows[0]/norm(rows[0])
        errs=[]
        for j in range(300):
            y=rng.random(2)
            G=np.array([.1*np.sin(2*np.pi*y[0]),.2*np.cos(2*np.pi*y[1])])*2*np.pi
            perturb=width/2*G@rows[1:]
            assert norm(perturb)<norm(rows[0])/2
            vals=rows[0]+perturb
            slope=norm(vals/np.dot(vals,normal)-normal)
            errs.append(slope)
        assert max(errs)<=width*4*norm(rows[1:])/norm(rows[0])
        print('skew width %.3g max slope %.5g'%(width,max(errs)))
if __name__=='__main__':
    ordinary();maxwell();scales();print('PASS')

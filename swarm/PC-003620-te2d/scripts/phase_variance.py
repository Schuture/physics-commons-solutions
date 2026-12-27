"""Finite sensitivity checks for concentration of matrix elements."""
import numpy as np
from itertools import product
from scipy.linalg import block_diag
from raw_flow import data
from math import sqrt,log
rng=np.random.default_rng(67400)
def n4(z,n):
    return np.linalg.norm(np.linalg.norm(z.reshape(-1,2*n),axis=0),ord=4)
def experiment(n,count):
    c=1e-6
    h,z,v,e,G,G0,U,a=data(n,c)
    b=2*n
    rows=[]
    centers=[(0,0)]
    rad=3
    for j in [1,2,6,8]:
        for i,l in [(1,2),(-2,1),(-2,-1),(-1,2)]:
            w=z[j]+z[(j+i+l)%b]-z[(j+i)%b]-z[(j+l)%b]
            if tuple(w) not in centers:centers.append(tuple(w))
            other=centers.index(tuple(w))
            j1=(j+n+i+l)%b
            q=G0[(j+i)%b,(j+l+n)%b]
            rows.append((j,other*b+j1,q,(j,(j+i)%b,(j+l)%b,j1)))
    offsets=c*(np.array(centers)@np.array([1,1j]))
    vel=(v[None,:]+h*h*(.13+offsets)[:,None]).ravel()
    d=(abs(vel)**2-1)/h**2
    W=(1+abs(d))**-.5
    R=np.diag(d)+block_diag(*([G]*len(centers)))
    F=W[:,None]*block_diag(*([U]*len(centers)))
    x=F[:,0]
    y=F[:,4]
    assert n4(x,n)<=b**(-.25)+1.e-13 and n4(y,n)<=b**(-.25)+1.e-13
    def build(p):
        eta=np.r_[p,p.conj()]
        A=R.copy()
        for j,k,q,(a,l,m,s) in rows:
            pair=q*eta[a].conj()*eta[l]*eta[m]*eta[s]
            pair*=np.real(vel[j]*vel[k].conjugate())/abs(vel[j]*vel[k])
            A[j,k]+=pair;A[k,j]+=pair.conjugate()
        A*=np.outer(W,W)
        return A
    vtx=np.arange(len(x))%n
    XX=[]; YY=[]
    phases=np.exp(2j*np.pi*rng.random(n))
    for t in range(count):
        if t:phases[t-1]*=np.exp(2j*np.pi*rng.random())
        A=build(phases)
        assert np.max(abs(A-A.conj().T))<1.e-11
        X=[x];Y=[y]
        for j in range(4):
            X.append(A@X[-1]); Y.append(A@Y[-1])
        XX.append(X);YY.append(Y)
    m=4
    val=0.; total=0.
    for i in range(count-1):
        A=build(phases)
        rr=phases.copy()
        rr[i]*=np.exp(2j*np.pi*rng.random())
        Ap=build(rr)
        keep=(abs((vtx-i+n//2)%n-n//2)<=2*rad)
        diff=A-Ap
        assert np.linalg.norm(diff[~keep])<1e-14
        assert np.linalg.norm(diff[:,~keep])<1e-14
        xx=[x]; yy=[y]
        for j in range(m):
            xx.append(A@xx[-1]);yy.append(Ap@yy[-1])
            assert n4(xx[-1],n)<=1.e4*n4(xx[-2],n)
        dl=y.conj()@xx[m]-yy[m].conj()@x
        rhs=sum(yy[j].conj()@diff@xx[m-1-j] for j in range(m))
        assert abs(rhs-dl)<1.e-11
        bd=sum(np.linalg.norm(yy[j][keep])*np.linalg.norm(xx[m-1-j][keep]) for j in range(m))
        assert abs(dl)<=bd*np.linalg.norm(diff,'fro')+1.e-12
        val+=abs(dl)**2
        total+=bd**2*np.linalg.norm(diff,'fro')**2
    for z0 in XX[0]+YY[1]:
        s=sum(np.linalg.norm(z0[abs((vtx-i+n//2)%n-n//2)<=2*rad])**4 for i in range(n))
        assert s<=4*(4*rad+1)**2*n4(z0,n)**4+1.e-10
    print('N',n,'degree',m,'sum squared differences',round(val,12),'local bound',round(total,9))
    if n==9:
        # Exhaustive variance inequality and its sensitivity bound for signs.
        signs=np.array(list(product([-1.,1.],repeat=n)))
        results=[]
        for ph in signs:
            A=build(ph); f=x
            for j in range(4): f=A@f
            results.append(y.conj()@f)
        results=np.array(results)
        var=np.mean(abs(results-np.mean(results))**2)
        flips=np.arange(len(results))
        bound=sum(np.mean(abs(results-results[flips^(1<<j)])**2) for j in range(n))/4
        assert var<=bound+1.e-12
        print('  full sign cube variance',round(var,12),'sum of conditional variances',round(bound,12))
    # Mixed duality of a partial permutation with normalized endpoints.
    for k in range(1,8):
        D=2**k
        a=rng.normal(size=(b,count))+1j*rng.normal(size=(b,count))
        perm=rng.permutation(b)
        p=rng.permutation(count)
        y0=a[perm,:][:,p].T.ravel()
        assert n4(y0,n)<=n4(a.T.ravel(),n)+1.e-12
    print('  support fourth moments, telescope and block isometries passed')
def bounds():
    for k in range(80,285,3):
        L=10.**k
        for U in [10.**80,L]:
            m=U/1.e4
            assert log(1.e8)+U/100<=U/80
            assert log(1.e8)+2*U/100<=U/40
            assert (2*m+1)*log(1.e20)+(m+1)*log(2)<.01*U
            assert 2*log(1.e11*(2*m+1))+2*.01*U+2*U/80<.05*U
            assert 2*.01*U+U/40+log(16)-L+.05*U<-.89*L
            assert 4*.01*U+U/40+log(1.e90)-L+.05*U<-.87*L
            assert log(1.e50)-.01*U<-1.e-36*U
            assert 20.e-40*U-log(1.e80)>1.e-41*U
            assert 1.e-4*L-log(1.e50)>1.e-36*U
    print('Power rates for the polynomial, mesh, probabilities and physical residual passed')
if __name__=='__main__':
    experiment(9,8)
    experiment(29,10)
    experiment(45,7)
    bounds()

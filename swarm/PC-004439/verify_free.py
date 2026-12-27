#!/usr/bin/env python3
"""Floating-point checks for the two free Majorana segments and their boundary estimates."""
from verify_hierarchy import np,pi,Id,X,Z,kick,tensor,configs,unitary,norm,eigen
from verify_curvature import average
from scipy.linalg import block_diag,schur
from scipy.integrate import quad
Y=np.array([[0,-1j],[1j,0]])
seed=443915
rng=np.random.default_rng(seed)
def rot(t):
    return np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
def layer(x,middle=False):
    if middle: return block_diag([1.],*[rot(2*t) for t in x],[1.])
    return block_diag(*[rot(2*t) for t in x])
def onsite(n,j,A):
    return tensor([A if k==j else Id for k in range(n)])
def xx(n,j,t):
    return np.cos(t)*np.eye(2**n)-1j*np.sin(t)*tensor([X if j<=k<=j+1 else Id for k in range(n)])
def dual(h,J,g):
    n=len(h)
    A=unitary(h,J,np.zeros(n))
    for j,t in enumerate(g):
        A=xx(n,j,t)@A
    return A
def free(th,g,orig):
    if orig:
        return unitary(np.zeros(len(th)+1),th,np.r_[0,g,0])
    else:
        return dual(th,np.zeros(len(g)),g)
def factorization(n,orig):
    a,b,c=(Z,-Y,X) if orig else (X,Y,Z)
    return np.stack([tensor([c if i<j else p if i==j else Id for i in range(n)])
                    for j in range(n) for p in (a,b)])
def mode(T,x):
    return np.tensordot(x,T,axes=1)

def jw_check():
    out=np.zeros(8)
    for orig in (False,True):
        for m in (2,3,4,5):
            n=m+int(orig)
            majoranas=factorization(n,orig)
            for rep in range(3):
                th=rng.uniform(pi/8,3*pi/8,m)
                g=rng.uniform(.008,.02,m-1)
                U=free(th,g,orig)
                K,D=layer(g,True),layer(th)
                M=K@D
                G=block_diag([1.],M,[1.]) if orig else M
                diff=U.conj().T@majoranas@U-np.tensordot(G,majoranas,axes=1)
                assert np.max(abs(diff))<1e-11
                out[0]=max(out[0],np.max(abs(diff)))
                b=majoranas[1:-1] if orig else majoranas
                # No real eigenvalues and non-degenerate two-planes.
                r,v=schur(M,output='real')
                assert min(abs(r[2*i,2*i+1]) for i in range(m))>.6
                ev=np.linalg.eigvals(M)
                assert min(abs(ev.imag))>.6
                labels=[-1j*b[2*i]@b[2*i+1] for i in range(m)]
                occ=np.stack([-1j*mode(b,v[:,2*i])@mode(b,v[:,2*i+1]) for i in range(m)])
                W=abs(v)**2
                W=W.reshape(m,2,m,2).sum((1,3))*.5
                coeff=np.array([[np.linalg.det(v[2*i:2*i+2,2*j:2*j+2]) for j in range(m)] for i in range(m)])
                assert np.all(abs(coeff)<=W+1e-12)
                assert max(abs(coeff).sum(0))<=1+1e-12 and max(abs(coeff).sum(1))<=1+1e-12
                product=np.eye(2**n)
                for i in range(m):
                    label=onsite(n,i,Z)@(onsite(n,i+1,Z) if orig else np.eye(2**n))
                    assert norm(label-labels[i])<1e-12
                    projected=average(U,label,0)
                    diagonal=mode(occ,coeff[i])
                    out[1]=max(out[1],norm(projected-diagonal,2))
                    assert norm(projected-diagonal,2)<1e-9
                    out[2]=max(out[2],norm(U@occ[i]-occ[i]@U,2))
                    y,Q=np.linalg.eigh(projected)
                    ii=np.argmax(abs(coeff[i]))
                    if abs(coeff[i,ii])>.5:
                        sign=(Q*np.sign(y))@Q.conj().T
                        out[3]=max(out[3],norm(sign-np.sign(coeff[i,ii])*occ[ii],2))
                    product=product@occ[i]
                    out[4]=max(out[4],abs(np.trace(product))/len(product))
                for k in [1,5,31]:
                    # Single inner-end commutator at distance m-1.
                    L=np.linalg.matrix_power(U,k)
                    P=np.linalg.matrix_power(M,k)
                    right=onsite(n,n-1,Y)
                    for a in [X,Y,Z]:
                        Q=L.conj().T@onsite(n,0,a)@L
                        num=norm(Q@right-right@Q,2)
                        out[5]=max(out[5],num/(8*norm(P[:2,-2:],2)+1e-11))
                    # Middle pair compared against its truncation in the interior.
                    if m>2:
                        i=m//2
                        p=P[2*i:2*i+2,:]
                        trunc=-1j*mode(b[2:-2],p[0,2:-2])@mode(b[2:-2],p[1,2:-2])
                        dist=norm(trunc-L.conj().T@labels[i]@L,2)
                        assert norm(trunc@right-right@trunc)<1e-10
                        err=norm(p[:,:2],2)+norm(p[:,-2:],2)
                        out[6]=max(out[6],dist/(2*err+1e-11))
                    if not orig:
                        prefix=[abs(np.linalg.det(U[:r0,:r0])) for r0 in range(1,len(U)+1)]
                        assert min(prefix)>0
                        # Strip off field phases and check block Schur formula.
                        KK=dual(np.zeros(m),np.zeros(m-1),g)
                        q=len(U)//2
                        a,b0,c,d=KK[:q,:q],KK[:q,q:],KK[q:,:q],KK[q:,q:]
                        out[7]=max(out[7],norm(d-c@np.linalg.solve(a,b0)-a/(np.cos(g[0])**2)))
    print("JW, mode projection, commutation, sign, product, edge and truncation ratios, Schur error")
    print(np.array2string(out,precision=5))
    assert max(out)<1.00001 and max(out[[0,1,2,3,4,7]])<1e-8

def green():
    checks=np.zeros(7)
    for m in (3,4,8,15):
        for rep in range(20):
            th=rng.uniform(pi/8,3*pi/8,m)
            g=rng.uniform(.03,.08,m-1)
            K,D=layer(g,True),layer(th)
            M=K@D
            z=np.exp(1j*rng.uniform(-pi,pi))*rng.uniform(.9,1)
            if abs(z.imag)<.25:
                # Gap to the bare spectrum and a norm-convergent geometric expansion
                assert np.min(abs(np.linalg.eigvals(D)-z))>.45
                assert norm(K-np.eye(2*m),2)<.2
            B=D-z*K.T
            R=np.linalg.inv(M-z*np.eye(2*m))
            checks[0]=max(checks[0],norm(R-np.linalg.inv(B)@K.T,2))
            for i in range(m-1):
                W=B[2*i:,2*i:]
                G=np.linalg.inv(W)
                G2=np.linalg.inv(W[2:,2:])
                S=W[:2,:2]-W[:2,2:]@G2@W[2:,:2]
                loss=rot(2*th[i])-S
                a,b=loss[0,0],loss[1,1]
                checks[1]=max(checks[1],abs(a-z*K[2*i,2*i]),abs(loss[0,1]),abs(loss[1,0]))
                checks[2]=max(checks[2],abs(np.linalg.det(S)-(1+a*b-(a+b)*np.cos(2*th[i]))))
                checks[3]=max(checks[3],norm(G[:2,:2]-np.linalg.inv(S)))
                checks[4]=max(checks[4],norm(G[:2,2:]+np.linalg.inv(S)@W[:2,2:]@G2))
                if abs(1-a*a)>.1:
                    aa,bb=abs(1+a*b),abs(a+b)
                    checks[5]=max(checks[5],.01*(1+abs(b))/max(aa,bb))
            # Discrete Fourier extraction from the resolvent, with exponentially small aliasing.
            if rep==0:
                N=11
                rho=1-1/(N+1)
                z0=rho*np.exp(2j*pi*np.arange(600)/600)
                f=np.linalg.inv(M[None,:,:]-z0[:,None,None]*np.eye(len(M)))
                c=np.fft.fft(f,axis=0)/len(f)
                for k in range(N):
                    out=c[k]/rho**k
                    target=np.linalg.matrix_power(M.T,k+1)
                    checks[6]=max(checks[6],norm(out-target,2))
                    assert norm(out[:2,-2:],2)<=4*np.mean(np.linalg.norm(f[:,:2,-2:],ord=2,axis=(1,2)))+1e-13
    print("inverse, self-energy, determinant, recursion errors, coefficient ratio, extraction error")
    print(np.array2string(checks,precision=5))
    assert max(checks)<1.0001 and max(checks[[0,1,2,3,4,6]])<1.e-8
    # Include real determinant roots, large self energies and non-real coefficients.
    vals=[]
    for a,b in [(1j,-1j),(.8j,1j),(-.5j,.9),(.7,-1.2),(.96j,1j*1e8),(.75j,1j),(.8j,.812j)]:
        c,d=1+a*b,a+b
        if d!=0:
            r=(c/d).real
            roots=[np.arccos(r)] if abs(r)<.707 else []
        else: roots=[]
        fun=lambda u:np.sqrt((1+abs(b))/abs(c-d*np.cos(u)))
        vals.append(quad(fun,pi/4,3*pi/4,points=roots,limit=100)[0]*2/pi)
    print("fractional angular integrals",np.array2string(np.array(vals),precision=5))
    assert max(vals)<100

if __name__=='__main__':
    print("seed",seed)
    jw_check()
    green()

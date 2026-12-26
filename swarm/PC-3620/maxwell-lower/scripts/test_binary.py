"""Small periodic corrector and transverse wave tests for BINARY.md.
Discrete Fourier collocation with an odd number of points and every
collocation mode retained. Convergence here is only for these matrices.
"""
from math import pi
import numpy as np
from scipy.linalg import eigvalsh, solve

def mesh(n):
    a=np.rint(np.fft.fftfreq(n)*n).astype(int)
    points=np.array(np.meshgrid(a,a,a,indexing="ij")).reshape(3,-1).T
    def mult(v):
        f=np.fft.fftn(v.reshape((n,)*3))/n**3
        assert max(abs(f.imag.ravel()))<1.e-13
        return f.real[tuple(np.moveaxis(points[:,None]-points[None,:],2,0))]
    return points,mult

def corrector(n):
    points,mult=mesh(n)
    count=n**3
    g=points[1:]/np.linalg.norm(points[1:],axis=1)[:,None]
    previous=None
    values=[]
    for r in range(-1,n//2+1):
        eps=1.+.5*(np.max(abs(points),axis=1)<=r)
        B=mult(eps)
        # Q is the vector of Fourier coefficients of e_j + grad phi_j.
        C=B[1:,1:]*(g@g.T)
        X=solve(C,-g*B[1:,0,None], assume_a="pos")
        Q=np.empty((count,3,3))
        Q[0]=np.eye(3)
        Q[1:]=g[:,:,None]*X[:,None,:]
        flux=(B@Q.reshape(count,-1)).reshape(count,3,3)
        err=np.max(abs(np.einsum("ia,iaj->ij",g,flux[1:])))
        A=flux[0]
        t=np.trace(A)/3
        assert err<1.e-12 and abs(A-t*np.eye(3)).max()<1.e-12
        physical=np.fft.ifftn(Q.reshape((n,n,n,3,3)),axes=(0,1,2)).reshape(Q.shape)*count
        assert np.max(abs(physical.imag))<1.e-12
        energy=(np.einsum("kij,kil,k->jl",physical.real,physical.real,eps)/count)
        assert np.max(abs(energy-A))<1.e-12
        assert 1-1.e-12<=t<=1.5+1.e-12
        assert 1/np.mean(1/eps)-1.e-12<=t<=eps.mean()+1.e-12
        assert np.max(np.linalg.norm(Q.reshape(count*3,3),axis=0))<=np.sqrt(1.5)+1.e-12
        if previous is not None:
            E0,U0=previous
            diff=np.linalg.norm((physical-U0).reshape(-1,3),axis=0)
            upper=np.linalg.norm(((eps-E0)[:,None,None]*U0).reshape(-1,3),axis=0)
            assert max(diff-upper)<1.e-10
        previous=eps,physical
        print("grid, side count, effective scalar, max flux divergence (unit directions)",
               n,2*r+1 if r>=0 else 0,t,err)
        if r==1:
            middle=(eps,t)
        values.append(t)
    assert min(np.diff(values))>0
    return points,mult,middle

def waves(n):
    points,mult,(eps,t)=corrector(n)
    k=np.array([.54,.28,-.35])
    target=k@k/t
    B=mult(1/eps)
    errors=[]
    for ell in (3,7,15,31,63):
        p=k+ell*points
        length=np.linalg.norm(p,axis=1)
        u=p/length[:,None]
        e=np.eye(3)[np.argmin(abs(u),axis=1)]
        v=np.cross(u,e)
        v=v/np.linalg.norm(v,axis=1)[:,None]
        w=np.cross(u,v)
        # The curl maps each transverse 2-plane to itself by a unitary
        # times |p|. Use the rotated bases v,w for the magnetic form.
        frames=(np.stack((v,w),axis=1)*length[:,None,None]).reshape(-1,3)
        H=np.repeat(np.repeat(B,2,axis=0),2,axis=1)*(frames@frames.T)
        low=eigvalsh(H,subset_by_index=(0,2))
        assert low[2]>1. and min(low[:2])>0
        errors.append(np.max(abs(low[:2]-target)))
        print("fast multiplier",ell,"two levels",low[:2],"target",target,"error",errors[-1])
    assert min(-np.diff(errors))>0 and errors[-1]<1.e-5
    assert errors[-1]<errors[0]/100

def marker():
    # A 4-period array sampled in a fine grid. All three first harmonics
    # vanish. Flipping one voxel makes them nonzero with the same modulus.
    for n in (12,20,28):
        z=np.indices((n,n,n))
        pattern=np.all(z%4<2,axis=0).astype(float)
        indices=np.eye(3,dtype=int)
        def first():
            return np.fft.fftn(pattern)[tuple(indices.T)]/n**3
        assert np.max(abs(first()))<1.e-12
        pattern[0,0,0]=0.
        assert max(abs(first()+n**(-3)))<1.e-12
        print("mesh, marker first harmonic sizes",n,abs(first()))
if __name__=="__main__":
    for n in (5,7):
        waves(n)
    marker()


def scalar_average():
    # Smooth target. On an NxN mesh each column block of N samples in a
    # coordinate is used for a binary slab in a much finer cell.
    from scipy.linalg import eigvalsh
    for d in [2,3]:
        u=np.arange(-1,2)
        p=np.stack(np.meshgrid(*([u]*d),indexing="ij"),axis=-1).reshape(-1,d)
        diag=np.diag(np.sum((p+np.linspace(.13,.31,d))**2,axis=1))
        diff=p[:,None,:]-p[None,:,:]
        # Density 1+(.25/d) sum of cosines, target compressed Fourier form.
        B=np.eye(len(p))+(.125/d)*(np.abs(diff).sum(axis=2)==1)
        vals=eigvalsh(diag,B)
        i=np.argmax(np.diff(vals[:10]))
        threshold=.5*(vals[i]+vals[i+1])
        errors=[]
        for n in [6,12,24]:
            x=(np.arange(n)+.5)*2*pi/n
            z=np.stack(np.meshgrid(*([x]*d),indexing="ij"),axis=-1)
            a=1.+(.25/d)*np.sum(np.cos(z),axis=-1)
            # In each part split the first coordinate into n pieces.
            # The other directions have the exact cell Fourier factor.
            h=np.rint((a-.5)*n).astype(int)
            binary=.5+(np.arange(n)<h[...,None])
            v=np.moveaxis(binary,-1,1).reshape((n*n,)+(n,)*(d-1))
            ft=np.fft.fftn(v)/v.size
            # fft evaluated at cell centers with piecewise-constant weights
            w=diff/np.array(v.shape)
            exact=ft[tuple(np.moveaxis(diff,2,0))]*np.prod(np.sinc(w)*np.exp(-1j*pi*w),axis=-1)
            assert np.max(abs(exact-exact.conj().T))<1.e-12
            values=eigvalsh(diag,exact)
            count=(values<threshold).sum()
            errors.append(np.max(abs(values[:10]-vals[:10])))
            print("scalar d, grid, selected count, ten-level error",d,n,count,errors[-1])
            if n==24: assert count==i+1
        assert errors[-1]<errors[0] and errors[-1]<.02

if __name__=="__main__":
    scalar_average()


"""Independent angular-momentum solver for the stack.

Lengths in units of the row period. Normal incidence only. The analytic
single-disk or single-sphere solution includes the material jump. Every
Cartesian field component outside the sphere is a scalar Helmholtz field.
Periodic images interact by its smooth periodic-minus-free Green function.
All truncations in this file are numerical.
"""
import itertools
import math
from functools import lru_cache
import numpy as np
from scipy.special import (exp1,erfc,erf,sph_harm_y,jv,jvp,hankel1,h1vp,
                           spherical_jn,spherical_yn)
from stack import volume,grid,shiftsign,windows,scaled_coefficient
pi=np.pi
@lru_cache(maxsize=8)
def rays(d,H):
    m=grid(d,H)
    n=len(m)
    return np.vstack((m[n//2],m[:n//2],m[n//2+1:]))

def ewald_regular(x,k,T=.07,cut=3):
    """Smooth G_periodic - G_free. At k=0 additive constants don't matter."""
    d=x.shape[-1]
    z=x[..., -1]
    r2=np.sum(x*x,axis=-1)
    root=math.sqrt(T)
    t=k*k*T
    scale=T/(4*pi*T)**(d/2)
    m=rays(d,cut)
    # Long time in reciprocal space, integrating each Gaussian analytically.
    # Reuse the axial differences on the quadrature rings.
    g2=np.sum(m*m,axis=1)
    u,ids=np.unique(z,return_inverse=True)
    ids=ids.reshape(z.shape)
    q=-1j*k
    if k:
        acc=(np.exp(-q*u)*erfc(q*root-u/(2*root))+
             np.exp(q*u)*erfc(q*root+u/(2*root)))/(4*q)
    else:
        acc=-.5*u*erf(u/(2*root))-root/np.sqrt(pi)*np.exp(-u*u/(4*T))
    ans=acc[ids].astype(complex)
    for b in sorted(set(g2)-{0}):
        q=math.sqrt(4*pi*pi*b-k*k)
        acc=(np.exp(-q*u)*erfc(q*root-u/(2*root))+
             np.exp(q*u)*erfc(q*root+u/(2*root)))/(4*q)
        ang=np.zeros_like(z)
        for mode in m[g2==b]:
            ang+=np.cos(2*pi*(x[...,:-1]@mode))
        ans+=acc[ids]*ang
    # Remove the isolated-source long time by a series in r^2,
    # with E_p(-k^2 T-i0)=integral_1^inf s^-p exp[(k^2 T+i0)s] ds continued.
    if d==2:
        c=exp1(complex(-t,-0.0)) if t else 0.
    else:
        a=-1j*k*root
        c=2*(np.exp(t)-a*np.sqrt(pi)*erfc(a))
    terms=[c]
    for j in range(1,21):
        c=(np.exp(t)+t*c)/(j-1+d/2)
        terms.append(c*(-1)**j/math.factorial(j))
    ans-=scale*np.polynomial.polynomial.polyval(r2/(4*T),terms)
    # Short time for the images except the origin.
    # Expand exp(k^2 s) only, using generalized exponential integrals.
    e=0
    for mode in m[1:]:
        u=(r2+np.dot(mode,mode)-2*(x[...,:-1]@mode))/(4*T)
        if u.min()>39:continue
        if d==3:
            a=np.sqrt(u)
            c=np.sqrt(pi)*erfc(a)/a
        else:
            c=exp1(u)
        arr=c.copy()
        if t:
            src=np.exp(-u);coef=1.
            for j in range(1,19):
                c=(src-u*c)/(1+j-d/2)
                coef*=t/j
                arr+=coef*c
        e=e+arr
    ans+=scale*e
    return ans

@lru_cache(maxsize=16)
def angular(d,degree,g):
    """Unit normals and weights, Y_lm, tangential gradient, l. Columns sorted by l."""
    if d==2:
        a=np.arange(2*g)*pi/g
        n=np.stack((np.cos(a),np.sin(a)),axis=1)
        w=np.full(2*g,pi/g)
        m=np.r_[0,np.ravel(np.stack((-np.arange(1,degree+1),
                                        np.arange(1,degree+1)),axis=1))]
        Y=np.exp(1j*a[:,None]*m[None,:])/np.sqrt(2*pi)
        D=1j*Y[...,None]*m[None,:,None]*np.stack((-n[:,1],n[:,0]),axis=1)[:,None,:]
        return n,w,Y,D,abs(m)
    z,w=np.polynomial.legendre.leggauss(g)
    phi=np.tile(np.arange(2*g)*pi/g,g)
    z=np.repeat(z,2*g)
    w=np.repeat(w*pi/g,2*g)
    s=np.sqrt(1.-z*z)
    cp,sp=np.cos(phi),np.sin(phi)
    n=np.stack((s*cp,s*sp,z),axis=-1)
    th=np.stack((z*cp,z*sp,-s),axis=-1)
    az=np.stack((-sp,cp,0.*sp),axis=-1)
    l,m=np.array([(l,a) for l in range(degree+1) for a in range(-l,l+1)]).T
    Y,v=sph_harm_y(l,m,np.arccos(z)[:,None],phi[:,None],diff_n=1)
    D=v[...,0,None]*th[:,None,:]+v[...,1,None]*az[:,None,:]/s[:,None,None]
    return n,w,Y,D,l

def logder(d,l,x):
    """x f'(x)/f(x) for regular and outgoing scalar spherical/cylindrical waves."""
    if d==2:
        return x*jvp(l,x)/jv(l,x),x*h1vp(l,x)/hankel1(l,x)
    a=spherical_jn(l,x)
    b=spherical_yn(l,x)
    da=x*spherical_jn(l,x,True)
    db=x*spherical_yn(l,x,True)
    return da/a,(da+1j*db)/(a+1j*b)

def surface(d,r,k,lam,L,g,pol='E'):
    """Return points, incident projections P, diagonal responses q, weighted
    monopole densities D. P: (multipole, point, component).
    D: (point, multipole, component). For k=0 use the static electric problem.
    """
    n,w,Y,U,ll=angular(d,L+1,g)
    vec=(pol=='E' and d==3) or not k
    eps=1.+lam
    first=1 if vec else 0
    sel=slice(first,np.searchsorted(ll,L+1))
    l=ll[sel]
    Y0=Y[:,sel]
    if not k:
        assert pol=='E'
        q=(l+d-2)*lam/(l+d-2+eps*l)
        f=Y0[:,:,None]*n[:,None,:]
        out=f-U[:,sel,:]/(l+d-2)[None,:,None]
        P=np.conj(f).transpose(1,0,2)*w[None,:,None]
        sigma=(out*(2*l+d)[None,:,None])*(r**(d-2)*w[:,None,None])
        return r*n,P,q,sigma
    a,b=logder(d,ll,k*r)
    c=logder(d,l,k*r*np.sqrt(eps))[0]
    if not vec:
        # In 2D E-in-plane use the axial magnetic field, with eps^-1 normal flux.
        if pol=='E':c=c/eps
        q=(a[sel]-c)/(c-b[sel])
        unit=Y0[...,None]
        test=unit
    else:
        # E-type response normalized by E_radial on boundary.
        f=Y0[:,:,None]*n[:,None,:]
        T=np.cross(n[:,None,:],U[:,sel,:])
        N=l*(l+1)
        R=f+U[:,sel,:]*((1.+b[sel])/N)[None,:,None]
        qe=(1.+a[sel]-(1.+c)/eps)/((1.+c)/eps-(1.+b[sel]))
        qm=(a[sel]-c)/(c-b[sel])
        q=np.r_[qe,qm]
        unit=np.concatenate((R,T),axis=1)
        test=np.concatenate((f,T/N[None,:,None]),axis=1)
    P=test.conj().transpose(1,0,2)*w[None,:,None]
    jump=(a-b)*r**(d-2)
    # Use a scalar single layer for *each* Cartesian component. Its boundary
    # value is exact through l=L+1, including the l±1 of electric multipoles.
    sigma=np.stack([Y@(jump[:,None]*(Y.conj().T@(w[:,None]*u)))
                    for u in unit.transpose(2,0,1)],axis=2)*w[:,None,None]
    return r*n,P,q,sigma

def couple(P,G,D):
    return sum(f@(G@b) for f,b in zip(P.transpose(2,0,1),D.transpose(2,0,1)))

def flux_matrices(x,k,H):
    d=x.shape[1]
    m=rays(d,H)
    G=2*pi*m
    alpha=np.sqrt((np.sum(G**2,axis=1)-k*k).astype(complex))
    alpha[0]=-1j*k
    shift=1.-2.*(np.sum(m,axis=1)%2)
    return G,alpha,shift

def axial(x,alpha,G,p):
    return np.exp(1j*x[:,:-1]@G.T-(.5+p*x[:,-1:])*alpha[None,:])

def row(d,r,k,lam,L,g,H,pol='E',T=.07):
    """Isolated periodic row. S maps incoming amplitudes on both faces
    into outgoing amplitudes there, including vacuum propagation.
    """
    x,P,q,D=surface(d,r,k,lam,L,g,pol)
    reg=ewald_regular(x[:,None,:]-x[None,:,:],k,T)
    K=couple(P,reg,D)
    G,a,shift=flux_matrices(x,k,H)
    b=P.shape[2]
    w=d-1 if b>1 else 1
    S=[]
    for u in (1,-1):
        f=axial(x,a,G,u)
        vals=[]
        for j in range(w):
            pulse=P[:,:,j]@f
            if b>1:
                pulse+=(P[:,:,-1]@f)*(1j*u*G[:,j]/a)[None,:]
            vals.append(pulse)
        S.append(np.hstack(vals))
    # Response including all other spheres in the row.
    sol=np.linalg.solve(np.eye(len(q))-q[:,None]*K,q[:,None]*np.hstack(S))
    out=[]
    for u in (-1,1):
        f=axial(x,a,-G,-u).T/(2*a[:,None])
        out.append(np.vstack([f@D[:,:,j] for j in range(w)]))
    scat=np.vstack(out)@sol
    vac=np.diag(np.tile(np.exp(-a),w))
    n=len(vac)
    s=(scat[:n,:n],scat[:n,n:]+vac,scat[n:,:n]+vac,scat[n:,n:])
    # Only channel 0 and one polarization are used, by reflection symmetry.
    tr=np.zeros((n*2,n*2),complex)
    if d==2 and pol=='E':
        tr[np.ix_([0,n],[0,n])]=np.array([[1.,-1.],[1j,1j]])
    else:
        tr[np.ix_([0,n],[0,n])]=np.array([[1.,1.],[1j,-1j]])
    return (s,shiftsign(s,np.tile(shift,w))),tr
def static_setup(d,r,lam,L,g,H,T=.07):
    x,P,q,D=surface(d,r,0.,lam,L,g)
    reg=ewald_regular(x[:,None,:]-x[None,:,:],0.,T)
    K=couple(P,reg,D)
    G,a,shift=flux_matrices(x,0.,H)
    G=G[1:];a=a[1:];shift=shift[1:]
    # Precompute interactions between two rows at axial distance j>0
    # and relative half-shift bit b. Only nonzero transverse modes radiate
    # in the static problem outside a given layer.
    @lru_cache(maxsize=256)
    def pair(j,b):
        if not j:
            return K
        u=1 if j>0 else -1
        f=axial(x,a,G,u)
        h=axial(x,a,-G,-u).T*((shift**b)*np.exp(-a*(abs(j)-1))/(2*a))[:,None]
        return sum((P[:,:,j0]@f)@(h@D[:,:,j0]) for j0 in range(d))
    c=np.sum(P[:,:,0],axis=1)
    fac=lam*volume(d,r)*d/((2*pi if d==2 else 4*pi)*(1.+lam))
    def evaluate(bits,periodic=False):
        n=len(bits)
        periods=range(-8//n-1,8//n+2) if periodic else [0]
        K0=np.block([[sum(pair(i-j+q0*n,(bits[i]+bits[j])%2) for q0 in periods)
                        for j in range(n)] for i in range(n)])
        vec=np.tile(c,n)
        inc=np.linalg.solve(np.eye(len(K0))-K0*np.tile(q,n)[None,:],vec)
        radial=(1.+q[None,:])*inc.reshape((n,-1))
        ans=fac*(radial@np.conj(c))
        assert max(abs(ans.imag))<1.e-9
        return ans.real
    return evaluate

def static_table(d,r,lam,L,g,H,R=2):
    """Vacuum tail tables and infinite periodic 00 vs 01 (truncated image sum)."""
    evaluate=static_setup(d,r,lam,L,g,H)
    aligned=evaluate((0,),True)[0]
    alt=evaluate((0,1),True)[0]
    a=np.empty(2**(2*R+1))
    for i,b in enumerate(itertools.product((0,1),repeat=2*R+1)):
        if b[R]==0:
            a[i]=a[-1-i]=evaluate(b)[R]
    return a,aligned,alt

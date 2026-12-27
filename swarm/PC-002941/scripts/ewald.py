"""Finite-volume on-shell quadratic source at k>0, small-ball limit.
Equations (41.5)-(41.7), law (1.2). See NUMERICS for conventions.
Scalar field plus transverse Maxwell. All data made by deterministic seeds.
No tunable cutoff of scattering paths after the second event is involved
in this coefficient. It is a weak-contrast coefficient, not the full field.
"""
from math import pi, factorial, comb
from pathlib import Path
from itertools import product
import numpy as np
import argparse,csv
from scipy.special import exp1,erfc
from scipy.fft import fftn,ifftn
from stealth import lattice

def entries(d):
    # scalar then independent entries of the d x (d-1) array
    return [None]+[(i,j) for j in range(d-1) for i in range(j,d)]

def close_heat(A,k,T):
    # At (2A,0,..,0) evaluate the heat kernel integral H_0,
    # and H_1 and H_2 with extra t^-l. Scaling by T in recursion.
    d=A.ndim
    x=A*A/T
    z=k*k*T
    s=.5*(d-2)
    g=exp1(x) if d==2 else np.sqrt(pi/x)*erfc(np.sqrt(x))
    w=np.exp(-x)
    H=[g]
    for j in (1,2):
        H.append(((s+j-1)*H[-1]+w)/x)
    vals=[]
    for j in range(3):
        a=H[j].copy()
        b=H[j].copy()
        for n in range(1,10):
            b=H[j-n] if n<=j else (x*b-w)/(s+j-n)
            a+=b*z**n/factorial(n)
        vals.append(a*T**(-s-j)/(4*pi)**(d/2))
    return vals

def gen_short(d,L,k,T,m,cut):
    # Taylor coefficients of H and H'' at n+s*e1, for n != 0.
    nodes,weights=np.polynomial.legendre.leggauss(80)
    t=(nodes+1.)*(T/2)
    W=weights*T/2*(4*pi*t)**(-d/2)*np.exp(k*k*t)
    b=int(np.ceil(np.sqrt(4*T*cut)))
    h=np.array([x for x in product(range(-b,b+1),repeat=d)
                if 0<sum(t*t for t in x)<=4*T*cut])
    a=np.exp(-np.sum(h*h,axis=1)[:,None]/(4*t))*W
    terms=[a]
    for j in range(m):
        y=h[:,0,None]*terms[j]
        if j:y+=terms[j-1]
        terms.append(-y/(2*t*(j+1)))
    F=np.asarray(terms)
    H=F.sum(axis=2)
    H1=(F/(2*t)).sum(axis=2)
    H2=(F/(4*t**2)).sum(axis=2)
    res=[H]
    for i,j in entries(d)[1:]:
        v=h[:,i]*h[:,j]*H2
        if j==0:
            v[1:]+=h[:,i]*H2[:-1]
            if i==0:
                v[1:]+=h[:,j]*H2[:-1]
                v[2:]+=H2[:-2]
        res.append((H if i==j else 0)+(v-(H1 if i==j else 0))/k**2)
    return h,np.array(res)*np.exp(-1j*k*h[:,-1])

def gen_long(d,L,k,T,m,cut):
    # For each reciprocal-lattice alias store Fourier multipliers. q is
    # relative to p=k e_d. Use |q|>=1 since all lower modes vanish.
    lo=np.pi*2*np.fft.fftfreq(L)
    axes=[lo.reshape((1,)*j+(L,)+(1,)*(d-1-j)) for j in range(d)]
    lim=np.sqrt(cut/T+k*k)
    b=int(np.floor(.5+(lim+k)/(2*pi)))
    for n in product(range(-b,b+1),repeat=d):
        amin=sum(max(0.,2*pi*abs(x)-pi-(k if i==d-1 else 0.))**2 for i,x in enumerate(n))
        if amin>lim**2: continue
        g=[q+2*pi*l for l,q in zip(n,axes)]
        h2=sum(x*x for x in g)
        g[-1]=g[-1]+k
        y=h2+2*k*(g[-1]-k)
        den=np.where((h2>=1.) & (y*T<=cut),y,np.inf)
        D=np.exp(-T*den)/den
        yield g,D

def coeffs(d,L,k,T,m,cut):
    # Kernels are indexed by tensor component and displacement order.
    # Assemble only one set of real and reciprocal kernels per component.
    shape=(L,)*d
    data=np.zeros((len(entries(d)),m+1)+shape,dtype=np.complex128)
    r,A=gen_short(d,L,k,T,m,cut)
    ix=tuple((r%L).T)
    for comp,B in enumerate(A):
        for l,v in enumerate(B):
            s=np.zeros(shape,dtype=np.complex128)
            np.add.at(s,ix,v)
            data[comp,l]=fftn(s)
    # Reciprocal terms grouped by x_1 alias before taking derivatives.
    prev=None
    def addg(q,O):
        scale=1.
        for l in range(m+1):
            data[:,l]+=scale*O
            scale=scale*(1j*q)/(l+1)
    O=np.zeros((len(entries(d)),)+shape)
    for g,H in gen_long(d,L,k,T,m,cut):
        if prev is not None and g[0].flat[0]!=prev.flat[0]:
            addg(prev,O)
            O.fill(0.)
        O[0]+=H
        for r,(i,j) in enumerate(entries(d)[1:],1):
            O[r]+=H*((i==j)-g[i]*g[j]/k**2)
        prev=g[0]
    addg(prev,O)
    return data

def modes(d,L):
    # Exact shell, omit the forward point. k=2pi*(L/16)/L.
    assert L%16==0
    n=L//16
    rad=np.array([v for v in product(range(-n,n+1),repeat=d) if sum(x*x for x in v)==n*n])
    rad=rad[rad[:,-1]!=n]
    dif=rad.copy()
    dif[:,-1]-=n
    return dif,rad/n

def diagonal(d,A,k,T):
    H0,H1,H2=close_heat(A,k,T)
    out=[H0]
    for i,j in entries(d)[1:]:
        if i==j: out.append(H0+((A*A*H2 if i==0 else 0.)-.5*H1)/k**2)
        else: out.append(0.)
    return out

def field(A,c,k,T,H):
    d=A.ndim
    m=H.shape[1]-1
    J=[fftn((c-A)**l+(c+A)**l) for l in range(m+1)]
    terms=diagonal(d,A,k,T)
    for comp,D in enumerate(H):
        a=b=0.
        for i in range(m,-1,-1):
            Y=sum(((-1)**l*comb(l+i,i))*D[l+i]*J[l] for l in range(m+1-i))
            v=ifftn(Y)
            a=a*(c-A)+v
            b=b*(c+A)+v
        yield a+terms[comp],b+terms[comp]

def scattering(A,c,k,T,H):
    d=A.ndim
    L=A.shape[0]
    dif,direction=modes(d,L)
    u=c-A
    v=c+A
    # Assemble testing vectors directly for non-forward shell directions.
    ax=np.indices(A.shape).reshape(d,-1)
    G=np.empty((2,len(dif),A.size),complex)
    for i,h in enumerate(dif):
        phase=np.exp(-2j*pi*((h@ax)%L)/L)/np.sqrt(A.size)
        G[0,i]=phase*np.exp((-2j*pi*h[0]/L)*u.ravel())
        G[1,i]=phase*np.exp((-2j*pi*h[0]/L)*v.ravel())
    gap=abs(G.sum(axis=(0,2))).max()
    amp=[]
    for a,b in field(A,c,k,T,H):
        amp.append(G[0]@a.ravel()+G[1]@b.ravel())
    return np.stack(amp),gap

def power(F,d,L):
    dif,r=modes(d,L)
    M=np.zeros((len(r),d,d),complex)
    for f,(i,j) in zip(F[1:],entries(d)[1:]):
        M[:,i,j]=M[:,j,i]=f
    M=M[:,:,:-1]
    V=M-r[:,:,None]*(r[:,None,:]@M)
    return np.c_[abs(F[0])**2,np.sum(abs(V)**2,axis=1)]

def dilute(A,c,k):
    # First term as a tends to zero, ordered close partners only.
    d=A.ndim
    r=2*A
    L=A.shape[0]
    S=2*pi if d==2 else 4*pi
    scalar=-np.log(r)/S if d==2 else 1/(r*S)
    G=1/(k*k*S*r**d)
    dif,vec=modes(d,L)
    iv=tuple((dif%L).T)
    def freq(x):return 2*fftn(x)[iv]/np.sqrt(A.size)
    amp=np.zeros((len(entries(d)),len(dif)),complex)
    amp[0]=freq(scalar)
    for n,(i,j) in enumerate(entries(d)[1:],1):
        if i==j:amp[n]=(d*(j==0)-1)*freq(G)
    return amp

def prediction(d,L,a,k):
    _,r=modes(d,L)
    t,w=np.polynomial.legendre.leggauss(96)
    S=2*pi if d==2 else 4*pi
    u=a*(t+3.)
    sc=-np.log(u)/S if d==2 else 1/(u*S)
    G=1/(k*k*S*u**d)
    def var(x):
        return 2*(w@((x-w@x/2)**2))
    return np.r_[var(sc),var(G)*(1-np.mean(r[:,:-1]**2,axis=0))*np.r_[d-1,np.ones(d-2)]**2]

def experiment(d,L,seed,H,T):
    a=.01/3**(d-1)
    k=pi/8
    A=np.random.default_rng(seed).uniform(a,2*a,(L,)*d)
    c=lattice(A,order=9)
    F,gap=scattering(A,c,k,T,H)
    far=dilute(A,c,k)
    pred=prediction(d,L,a,k)
    P=power(F,d,L).mean(0)
    P0=power(far,d,L).mean(0)
    diff=power(F-far,d,L).mean(0)
    return np.r_[seed,gap,P,P0,np.sqrt(diff/pred)],F

def run(d,L,seeds,folder):
    m=6
    T=.26
    cut=32
    k=pi/8
    a=.01/3**(d-1)
    print('d,L,points,forbidden on-shell directions,m,T,cut',d,L,2*L**d,len(modes(d,L)[0]),m,T,cut,flush=True)
    H=coeffs(d,L,k,T,m,cut)
    samples=[]
    base=29417000+L+d*1000
    name=f'ewald_{d}_{L}'
    labels=['scalar']+['E'+str(i+1) for i in range(d-1)]
    for j in range(seeds):
        row,F=experiment(d,L,base+j,H,T)
        if not j:F0=F
        samples.append(row)
        if (j+1)%4==0:print('done',j+1,flush=True)
    del H
    pred=prediction(d,L,a,k)
    print('small-separation prediction',pred)
    for s in range(2):
        z=np.array(samples)[:,2+d*s:2+d*(s+1)]
        print('full Ewald' if s==0 else 'close leading',z.mean(0))
        print('ratios and se',z.mean(0)/pred,z.std(0,ddof=1)/np.sqrt(seeds)/pred)
    print('max first-order shell residual',max(row[1] for row in samples))
    print('rms full amplitude discrepancy from close leading, normalized',np.sqrt(np.mean(np.array(samples)[:,-d:]**2,axis=0)))
    T1=.46
    H1=coeffs(d,L,k,T1,8,39)
    _,F1=experiment(d,L,base,H1,T1)
    r=power(F0-F1,d,L)
    print('Ewald refinement RMS change/predicted scale',np.sqrt(r.mean(0)/pred))
    assert np.max(np.sqrt(r.mean(0)/pred))<1.e-6
    with (folder/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['seed','gap']+[s+t for s in ['','pair_','err_'] for t in labels])
        for u in samples:w.writerow([int(u[0]),*u[1:]])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=Path('data'))
    parser.add_argument('--small',action='store_true')
    args=parser.parse_args()
    for d,L,n in ([(2,16,2),(3,16,2)] if args.small else [(2,160,32),(2,400,24),(3,48,24),(3,96,12)]):
        run(d,L,n,args.data)

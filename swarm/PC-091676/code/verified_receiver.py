"""Field-only proof for ordinary scattering on a linearly interpolated window.
No imports from the soliton experiment. For a single measurement input a .npz
with one complex128 trace q including both ends and a positive float64 dx.
For batch mode q has shape (arms, planes, samples) and spans two equal cells.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from flint import arb,acb,acb_poly,ctx
import argparse,json,time,math
from pathlib import Path
ctx.prec=448
ctx.threads=1
eps=arb('1e-72')
half=arb(1)/2
I=acb(0,1)
z0=acb_poly([])
z1=acb_poly([1])
m3=I*3/2
def check(v):
    if not v:raise ArithmeticError('proof bound failed')

def cm(v):
    a=acb(float(v.real),float(v.imag))
    check(a.is_finite() and a.is_exact())
    return a

def trim(M):
    # Round down the polynomial degree only. The entire discarded
    # polynomial matrix has operator norm <= eps on the closed unit disk.
    out=[]
    for p in M:
        v=p.coeffs()
        k=len(v)
        tot=arb(0)
        while k:
            tot+=abs(v[k-1])
            if not tot<eps/4:break
            k-=1
        out.append(p.truncate(k))
    return tuple(out)

def step(a,b,h,scale):
    # Normalized transfer with generator diag(0,2iz)+R, z=i+.75w.
    A=h*(arb(7)/2+abs(a))
    B=h*abs(b-a)
    a0,b0=float(A),float(B)
    g,r=min(((171+a0*r+b0*r*r/2)/math.log(r),r)
            for r in (8,12,16,24,32,48,80,128,192,256,384))
    d=math.ceil(g)
    check(d<=len(scale) and d>=1)
    check(2*(r*(A+B*r/2)).exp()/arb(r)**(d+1)<eps)
    Q=b-a;u=a.conjugate();v=Q.conjugate()
    def column(s,t):
        y,z=s,t
        r,l=z0,z0
        for j in range(d):
            w=scale[j]
            dy=(t*a+l*Q)*w
            dz=(t.left_shift(1)*m3-t*2-s*u-r*v)*w
            y,z=y+dy,z+dz
            r,l,s,t=s,t,dy,dz
        return y,z
    a0,a1=column(z1,z0)
    b0,b1=column(z0,z1)
    return trim((a0,b0,a1,b1))

def multiply(B,A):
    i,j,k,l=B
    a,b,c,d=A
    return trim((i*a+j*c,i*b+j*d,k*a+l*c,k*b+l*d))

def winding(p):
    for d in range(36):
        a=p.coeffs()
        val=[abs(x) for x in a]
        i=max(range(len(val)),key=lambda j:val[j].mid())
        if 2*val[i]>sum(val):return i,d
        f,g=acb_poly(a[::2]),acb_poly(a[1::2])
        p=f*f-(g*g).left_shift(1)
    raise ArithmeticError('inconclusive Graeffe')

def disk(a,err,j,r):
    p=a(acb_poly([arb(2*j)/3,4*r/3]))
    v=p.coeffs()
    k=len(v)-1
    check(k>=0)
    prod=p*acb_poly([t.conjugate() for t in v[::-1]])
    R=prod-acb_poly([err**2]).left_shift(k)
    check(R(1).real>0)
    h,b=winding(R)
    check(h==k)
    n,c=winding(p)
    return n,max(b,c)

def enclosure(v):
    a=int((v.lower()*10**10).floor().unique_fmpz())-1
    b=a+3
    check(v>arb(a)/10**10 and v<arb(b)/10**10)
    return [a,b]

def measure(q,dx):
    start=time.time()
    check(q.dtype==np.complex128 and q.ndim==1 and len(q)>1)
    v=list(map(cm,q))
    h=arb(float(dx))
    check(h>0 and h.is_exact() and h.is_finite())
    n=len(v)-1
    scale=[h/(j+1) for j in range(200)]
    def calc(a,b):
        if b-a==1:return step(v[a],v[b],h,scale)
        m=(a+b)//2
        return multiply(calc(m,b),calc(a,m))
    T=calc(0,n)
    # n spatial series approximations and 2*n-1 polynomial truncations.
    # Exact normalized transfers are contractive in the full probe disk.
    check(n*3*eps<half)
    err=6*n*eps
    r=arb(49)/200
    check(half+r<arb(3)/4)
    tests=[disk(T[0],err,j,r) for j in (-1,0,1)]
    count=[int(u) for u,d in tests]
    val=sum(abs(a)**2+abs(b)**2+(a*b.conjugate()).real for a,b in zip(v,v[1:]))/(3*n)
    result=dict(counts=count,intensity_in_1e10=enclosure(val),depth=max(d for j,d in tests),
                degree=len(T[0].coeffs())-1,steps=n)
    print('PASS',result,round(time.time()-start,2),'s',flush=True)
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('window',type=Path)
    ap.add_argument('--batch',action='store_true')
    ap.add_argument('--output',type=Path)
    ap.add_argument('--part',type=int)
    a=ap.parse_args()
    with np.load(a.window) as d:
        check(set(d.files)=={'q','dx'})
        q=d['q'];dx=d['dx']
        check(dx.shape==() and dx.dtype==np.float64)
    if a.batch:
        check(q.ndim==3 and q.shape[:2]==(2,2) and len(q[0,0])%2==1)
        m=q.shape[2]//2
        waves=[u[x:x+m+1] for u in q.reshape(4,-1) for x in [0,m]]
        if a.part is not None:waves=[waves[a.part]]
    else:waves=[q]
    out=[measure(row,dx) for row in waves]
    if a.output:
        check(a.output.resolve()!=a.window.resolve())
        with open(a.output,'w') as f:json.dump(out,f,indent=1)


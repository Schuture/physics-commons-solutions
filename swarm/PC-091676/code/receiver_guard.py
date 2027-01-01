"""A posteriori error budget for hard disk counts, from the trace alone."""
from verified_receiver import (acb,arb,acb_poly,I,z0,z1,eps,half,check,cm,trim,
                               step,multiply,winding,disk,ctx,np,json,Path,time,argparse)

def monomial(n,a=1):
    return acb_poly([a]).left_shift(n)

def square(p,k):
    v=p.coeffs()
    check(k+1>=len(v))
    return p*acb_poly([a.conjugate() for a in v[::-1]]).left_shift(k+1-len(v))

def budget(U,V,full,h,E,j,r):
    # |w| = 1 in the measurement disk
    z=acb_poly([arb(2*j)/3,4*r/3])
    t=2*h*r
    s=(t.sinh()*(-2*h).exp())/2
    W=acb_poly([-I*s,t.cosh()*(-2*h).exp(),I*s])
    # W/w is the secant bound on exp(-2*Im(lambda)*h)
    k=max(len(x.coeffs()) for row in U+V for x in row)-1
    e=monomial(k,11*E*E)
    def length(a):
        return (square(a[0](z),k)+square(a[1](z),k))*(arb(11)/10)+e
    n=len(U)
    H=z0; prefix=z0
    for i,(a,b) in enumerate(zip(U,V)):
        u,v=length(a).left_shift(i),length(b)
        H=(H+v*(prefix+u*half)).left_shift(1)
        prefix=W*prefix+u.left_shift(1)
    m=max(2*k+n,len(full.coeffs())-1)
    H=H.left_shift(m-(2*k+n))
    A=square(full(z),m)*(arb(9)/10)-monomial(m,9*E**2)
    B=H*(2*h**2)
    # Propose using samples at high precision. Only accept after a separate
    # strict positivity test on the entire circle.
    grid=[(I*arb.pi()*(arb(i)/128)).exp() for i in range(256)]
    pred=min(float((abs(A(t))/abs(B(t))).sqrt().mid()) for t in grid)
    g=max(0,min(18,int(np.ceil(-np.log2(max(pred*.92,1.e-12))))))
    for d in list(range(g,25))+[32,40,50]:
        v=A-B*(arb(2)**(-2*d))
        if not v(1).real>0:continue
        try:i,p=winding(v)
        except ArithmeticError:continue
        check(i==m)
        return [d,p]
    raise ArithmeticError('bound not established')

def prove(q,dx,m):
    start=time.time()
    check(q.dtype==np.complex128 and q.ndim==1 and len(q)>1)
    v=list(map(cm,q));h=arb(float(dx))
    check(h>0 and h.is_exact() and h.is_finite())
    n=len(v)-1
    check(m>=1 and n%m==0)
    scale=[h/(j+1) for j in range(200)]
    def calc(a,b):
        if b-a==1:return step(v[a],v[b],h,scale)
        p=(a+b)//2
        return multiply(calc(p,b),calc(a,p))
    blocks=[calc(a,a+m) for a in range(0,n,m)]
    print('blocks',len(blocks),time.time()-start,flush=True)
    # Propagate only the two columns in the boundary resolvent.
    U=[];V=[]
    a,b=z1,z0
    for i,j,k,l in blocks:
        U.append((a,b))
        a,b=trim((i*a+j*b,k*a+l*b))
    full=a
    a,b=z0,z1
    for i,j,k,l in blocks[::-1]:
        V.append((a,b))
        a,b=trim((l*a-j*b,i*b-k*a))
    V.reverse()
    # At most n spatial tails, n step trims and n further trims.
    check(n*3*eps<half)
    E=6*n*eps
    r=arb(49)/200
    check(half+r<arb(3)/4)
    print('prefixes',time.time()-start,flush=True)
    out=[]
    for j in (-1,0,1):
        c,d=disk(full,E,j,r)
        a,b=budget(U,V,full,h*m,E,j,r)
        rec=dict(j=j,count=c,guard_bits=a,depth=max(b,d))
        print('PASS',rec,round(time.time()-start,3),flush=True)
        out.append(rec)
    return dict(block_steps=m,steps=n,probes=out)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('window',type=Path)
    ap.add_argument('--block',type=int,default=24)
    ap.add_argument('--part',type=int,nargs='+',default=list(range(8)))
    ap.add_argument('--output',type=Path)
    a=ap.parse_args()
    with np.load(a.window) as d:
        check(set(d.files)=={'q','dx'})
        q=d['q'];dx=d['dx']
        check(dx.shape==() and dx.dtype==np.float64)
    check(q.ndim==3 and q.shape[:2]==(2,2) and len(q[0,0])%2==1)
    m=q.shape[2]//2
    waves=[u[x:x+m+1] for u in q.reshape(4,-1) for x in [0,m]]
    out=[prove(waves[k],dx,a.block) for k in a.part]
    if a.output:
        check(a.output.resolve()!=a.window.resolve())
        with open(a.output,'w') as f:json.dump(out,f,indent=1)


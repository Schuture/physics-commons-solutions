"""Analytic continuation of a finite command certificate through NLS.
First run drivecheck.py. The two inputs here are selected discrete data and
an energy surplus bound. Verify the ordinary hard counts by polynomial tests.
"""
from paircheck import ac, arb, acb, acb_poly, check, ctx, np, OUT, M, boundary, CENTERS
from pathlib import Path
import json, argparse, time
from math import prod

def count(p):
    # All winding proofs here are on the unit circle.
    for d in range(26):
        a=p.coeffs()
        v=[abs(x) for x in a]
        i=max(range(len(v)),key=lambda j:v[j].mid())
        if 2*v[i]>sum(v):return i,d
        f,g=acb_poly(a[::2]),acb_poly(a[1::2])
        p=f*f-(g*g).left_shift(1)
    raise ArithmeticError("failed Graeffe")

def square(p,m):
    v=p.coeffs()
    check(len(v)<=m+1)
    rev=acb_poly([a.conjugate() for a in v[::-1]]).left_shift(m+1-len(v))
    return p*rev
def norm(p):
    return sum(abs(a).upper() for a in p.coeffs()).upper()

def probe(A,B,L,poles,delta,c,r,combined_error=None):
    ctx.prec=3*len(poles)+384
    # Use a polynomial numerator for the whole normalized transfer
    # T = D_right diag(1, exp(2izL)) adj(D_left) / det(D_left).
    T=acb_poly([c,r])
    a,b,e,f=[p(T) for p in A]
    i,j,k,l=[p(T) for p in B]
    main=[i*f,-i*b,k*f,-k*b]
    small=[-j*e,j*a,-l*e,l*a]
    s=2*r*L
    v=[(acb(0,2)*L*c).exp()]
    while len(v)<4*float(s)+56:
        v.append(v[-1]*acb(0,s)/len(v))
    check(len(v)>s)
    tail=abs(v[-1])*s/len(v)/(1-s/(len(v)+1))
    exp=acb_poly(v)
    err=tail*sum(norm(p) for p in small)
    U=[u+exp*w for u,w in zip(main,small)]
    m=max(len(p.coeffs()) for p in U)-1
    d=(delta/(4*(c.imag-r))).sqrt()
    if combined_error is not None:d=combined_error
    check(0<d and d<1)
    eps=2*d/(1-d)
    if len(poles)>=64 or combined_error is not None:
        # Strip the two nonvanishing diagonal factors before comparison.
        t=d/(1-d)
        eps=t*(2+t**2).sqrt()
    H=[square(p,m) for p in U]
    R=H[0]-(sum(H,acb_poly([]))*(eps**2*11/10))
    R=R-acb_poly([11*(err*(1+eps))**2]).left_shift(m)
    check(R(1).real>0)
    h,u=count(R)
    check(h==m)
    g,v=count(U[0])
    b0=[abs(z-c) for z in poles]
    check(all(a<r or a>r for a in b0))
    result=g-sum(1 for a in b0 if a<r)
    check(result>=0)
    return result,max(u,v)

def beta_norm(mat,z):
    # Integral of |D21|^2 / pi along the real axis by upper-pole residues.
    p=mat[2]
    v=acb(0)
    for i,t in enumerate(z):
        a=prod(t-x.conjugate() for x in z)
        b=prod(t-x for j,x in enumerate(z) if i!=j)
        v+=p(t)/a * p(t.conjugate()).conjugate()/b
    w=acb(0,2)*v
    check(w.real.is_finite() and w.real.rad()<arb('1e-20') and w.imag.contains(0))
    return w.real.abs_upper()

def enclose(v):
    u=arb(10)**8
    a=int((v.lower()*u).floor().unique_fmpz())-1
    b=int((v.upper()*u).ceil().unique_fmpz())+1
    check(v>arb(a)/u and v<arb(b)/u)
    return [a,b]

def case(n,idx,radius,test):
    ctx.prec=3*n+384
    suffix=f'_i{idx}' if idx else ''
    L0=n/M
    L=arb(L0)
    r=arb(radius)/1000
    data=[];dif=[];prev=None
    for arm in ['A','B']:
        with np.load(OUT/f'drive_{n}_{arm}{suffix}.npz') as val:
            v=dict(val)
        with open(OUT/f'drive_witness_{n}_{arm}{suffix}.json') as f:
            cert=json.load(f)['proof']
        z,zet,y=v['z'],v['zet'],v['y']
        if prev is not None:check(np.array_equal(prev,z))
        prev=z
        check(n==len(z)==cert['n'] and cert['segments']==len(v['q'])-1)
        gap=arb(cert['error_times_length_millionths'][1])/1000000
        delta=gap/(arb(float(v['h']))*cert['segments'])
        check(0<gap and gap<arb(1)/4)
        nodes=list(map(ac,z))
        for j,t in enumerate([0.,L0/2]):
            p=[boundary(z,zet,y,t,x) for x in (-L0,0.,L0)]
            q=[beta_norm(a,nodes) for a,b in p]
            B=[2*(2*k*delta).sqrt() for k in q]
            # Excess on one half line in [-B,B+delta] by the column identity.
            err=[arb(-w).union(w+delta) for w in B]
            cells=[];ints=[]
            for c in range(2):
                u,a=p[c];w,b=p[c+1]
                hard=[]
                for center in CENTERS:
                    try:
                        hard.append(list(probe(u,w,L,nodes,delta,center,r)))
                    except Exception as exc:
                        if not test:raise
                        print(arm,j,c,center,repr(exc),flush=True)
                        hard.append([-1,-1])
                intensity=(b-a+err[c+1]-err[c])/L
                ints.append(intensity)
                cells.append(dict(counts=[k for k,d in hard],depth=[d for k,d in hard],
                    soliton=enclose((b-a)/L),actual=enclose(intensity)))
            dif.append(ints[0]-ints[1])
            data.append(dict(arm=arm,plane=j,cells=cells,boundary=[enclose(x) for x in q]))
            print(arm,j,'counts', [v['counts'] for v in cells], 'DI', enclose(dif[-1]),flush=True)
    C=[enclose(dif[j]-dif[j+2]) for j in range(2)]
    def tau(d):return d['cells'][0]['counts'][2]-d['cells'][1]['counts'][0]
    S=[tau(data[j])-tau(data[j+2]) for j in range(2)]
    print(n,idx,'C',C,'S numerator',S,time.strftime('%T'),flush=True)
    return dict(n=n,i=idx,L=L0,radius_per_1000=radius,C=C,S_numerator=S,records=data)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=32)
    ap.add_argument('--i',type=int,default=0)
    ap.add_argument('--radius',type=int,default=245)
    ap.add_argument('--test',action='store_true')
    ap.add_argument('--record',action='store_true')
    args=ap.parse_args()
    a=case(args.n,args.i,args.radius,args.test)
    if not args.test:
        file=OUT/f'drive_output_{args.n}_{args.i}.json'
        if args.record:
            with open(file,'w') as f: json.dump(a,f,indent=1)
        else:
            with open(file) as f:check(json.load(f)==a)
            print('PASS',file.name)


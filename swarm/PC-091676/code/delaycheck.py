"""Enclose finite real-axis counts for the edge stress examples. Certified mode
uses python-flint on exact dyadic input data. See delay.md for the inequalities.
"""
from paircheck import np,acb_poly,arb,acb,ctx,check,ac,OUT,boundary,pair,time,argparse,json

def reverse(p,n):
    return acb_poly([p[n-j] for j in range(n+1)])
def bern(p,n):
    # (1+w)^n p((w-1)/(w+1))
    y=acb_poly([-1,2])
    x=acb_poly([1,1])
    return reverse(reverse(p(y),n)(x),n)
def ratio(p,q,n,absolute=True):
    checks=[]
    for j in range(n+1):
        check(q[j].real>0)
        a=abs(p[j]) if absolute else p[j].real
        checks.append((a/q[j].real).upper())
    return max(checks)

def blocks(z,zet,y,L,n,hard):
    A=boundary(z,zet,y,0.,-L/2)
    B=boundary(z,zet,y,0.,L/2)
    print('matrices',n,time.strftime('%T'),flush=True)
    poles=list(map(ac,z))
    ell=arb(L)
    check(len(poles)==n==len(zet)==len(y) and ell>0 and n>0)
    check(all(p.imag>0 for p in poles) and all(abs(ac(v))>0 for v in zet))
    check(all(abs(p-v)>0 for j,p in enumerate(poles) for v in poles[:j]))
    if hard:
        h=pair(A,B,ell,poles)
        counts=h[2]
        print('hard',counts,'intensity',float(h[0]),flush=True)
    else:counts=[]
    def terms(M):
        a,b,c,d=M[0]
        return (d*a.derivative()-b*c.derivative())*(-1j),(d*b.derivative()-b*d.derivative())*(-1j)
    u1,u2=terms(A);v1,v2=terms(B)
    den=acb_poly.from_roots(poles+[v.conjugate() for v in poles])
    return [den,*[x.truncate(2*n-1) for x in (v1-u1,u2,v2)]],counts

def estimate(polys,n,ell,m=16,k=9):
    # s in [-1,1], first u=s, second u=1/s with Jacobian 1/s^2
    D=2*n
    factor=acb_poly([1,1])**k
    integral=arb(0);penalty=arb(0);gap=ell;err=arb(0)
    for chart in [0,1]:
        if chart:polys=[reverse(p,D if j==0 else D-2) for j,p in enumerate(polys)]
        for l in range(m):
            center=arb(2*l-m+1)/m;r=arb(1)/m
            shift=acb_poly([center,r])
            den,tr,left,right=[p(shift) for p in polys]
            # Taylor approximant for the (transformed) nonoscillating count.
            t=[]
            for j in range(k+1):
                c=(tr[j].real-sum(den[i].real*t[j-i] for i in range(1,j+1)))/den[0].real
                t.append(c.mid())
            pd=bern(den,D);pt=bern(tr,D)
            rest=pt*factor-pd*bern(acb_poly(t),k)
            error=ratio(rest,pd*factor,D+k)
            bound=ratio(pt,pd,D,False)
            off=ratio(bern(left,D),pd,D)+ratio(bern(right,D),pd,D)
            mult=(abs(center)+r)**2 if chart else arb(1)
            diff=ell-bound*mult
            check(diff>0)
            gap=min(gap,diff.lower())
            integral+=2*r*(sum(t[j]/(j+1) for j in range(0,k+1,2))+arb(0,error))
            err=max(err,error)
            penalty+=r*mult*off**2/diff
        print('chart',chart,'error',float(err),'gap',float(gap),'integral',float(integral.mid()),time.strftime('%T'),flush=True)
    integral/=2*arb.pi();penalty/=2*arb.pi()
    return integral,penalty,gap
def decimals(x,tol):
    lower=int((x*tol).lower().floor().unique_fmpz())
    upper=int((x*tol).upper().ceil().unique_fmpz())
    check(arb(lower)/tol<x and x<arb(upper)/tol)
    return [lower,upper]
def run(n,m=16,hard=True):
    ctx.prec=256
    with np.load(OUT/f'edge_instance_{n}.npz') as f:
        z,zet,y=f['poles'],f['zet'],f['positions']
        L=float(f['length']);idx=int(f['index'])
    p,h=blocks(z,zet,y,L,n,hard)
    I,B,g=estimate(p,n,arb(L),m)
    check(I.rad()<arb('0.0001') and B>0 and g>0)
    N=I.union(I-B)
    return dict(n=n,index=idx,subintervals=m,hard=h,gap_floor=int(g.floor().unique_fmpz()),
                denominator=100000,N0=decimals(I,100000),Nlocal=decimals(N,100000))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,nargs='+',default=[128,512])
    p.add_argument('--parts',type=int,default=16)
    p.add_argument('--create',action='store_true')
    p.add_argument('--no-hard',action='store_true')
    args=p.parse_args()
    for n in args.n:
        d=run(n,args.parts,not args.no_hard)
        print(d,flush=True)
        file=OUT/f'delay_proof_{n}.json'
        if args.create:
            check(not args.no_hard)
            with open(file,'w') as f:json.dump(d,f,indent=1)
        elif not args.no_hard and file.exists():
            with open(file) as f:check(d==json.load(f))
            print('PASS',n,flush=True)


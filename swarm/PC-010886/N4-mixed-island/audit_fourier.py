#!/usr/bin/env python3
"""High-order exact independent test of the radial moments.
Use nearest-level recursion in z, with a triangular Fourier substitution.
Compare the two orderings, reconstruct the states at fixed parameters and
test every used moment against the actual ball matrices of the checker.
"""
from math import comb
from functools import lru_cache
import argparse
from time import perf_counter
from flint import fmpq as Q, fmpq_mat as RM, arb_mat as Mat, ctx
from audit_blocks import z_series
from radial import require
from certify import Model
from basis import basis


@lru_cache(None)
def characters(j):
    return [(2*i-j,Q(comb(2*i,i)*comb(2*(j-i),j-i),4**j)) for i in range(j+1)]


def binom1(t,u,m):
    # (1+x)^t (1-x)^u.  Use the first-order differential equation
    # (1-x^2)F' = [t-u-(t+u)x]F.
    v=[Q(1)]
    for i in range(m):
        v.append(((t-u)*v[-1]+((i-1-t-u)*v[i-1] if i else 0))/(i+1))
    return v


def fourier(Delta,l,d,N,alt):
    """Throughout, the leading term at order zero is +P_l."""
    layers=z_series(Delta,l,d/2 if alt else -d/2,-d/2,N)
    m=N+l
    Z=RM(m+1,m+1)
    for n,row in enumerate(layers):
        for j,w in row.items():
            for k,c in characters(j):
                require((n+l-k)%2==0 and abs(k)<=n+l)
                a,b=(n+l+k)//2,(n+l-k)//2
                Z[a,b]+=w*(4**n)*c
    p=Q(0) if alt else d
    T=RM(m+1,m+1)
    for a in range(m+1):
        column=binom1(-Delta-2*a+l+p,-p,m-a)
        for i,v in enumerate(column,a):
            T[i,a]=v
    A=T*Z*T.transpose()
    out=[]
    for n in range(N+1):
        row=[A[i,n+l-i] for i in range(n+l+1)]
        require(row==row[::-1],'angular reflection',l,n)
        out.append(row)
    return out


def reconstruct(Delta,l,d,N):
    a=fourier(Delta,l,d,N,False)
    b=fourier(Delta,l,d,N,True)
    out=[]
    for n in range(N+1):
        target=a[n].copy()
        require(all(x==(-1)**n*y for x,y in zip(target,b[n])),'ordering sign',n)
        row={}
        for j in range(n+l,-1,-2):
            top=(n+l+j)//2
            v=target[top]/characters(j)[-1][1]
            if v:
                require(v>0 and j>=l-n,'reflected spin support',n,j,v)
                for k,c in characters(j):
                    target[(n+l+k)//2]-=v*c
                row[j]=v
        require(not any(target),'angular solve',n)
        out.append(row)
    require(out[0]=={l:Q(1)},'normalization')
    return out


def quadratic_sign(a,b):
    """Whether a + b sqrt(2) >= 0 exactly."""
    if a>=0:return b>=0 or a*a>=2*b*b
    return b>0 and 2*b*b>=a*a


def encloses(v,a,b):
    require(v.is_finite(),'finite')
    x,y=v.mid().fmpq(),v.rad().fmpq()
    return quadratic_sign(a-x+y,b) and quadratic_sign(x+y-a,-b)


def exact_moments(L,Delta,l,d,N):
    layers=reconstruct(Delta,l,d,N)
    Z=RM([[sum((w*(j*(j+1))**b for j,w in row.items()),Q(0))
           for b in range(L//2+1)] for row in layers])
    u,v=1,0
    m=[]
    for n in range(N+1):
        m.append((u,v))
        u,v=3*u-4*v,3*v-2*u
    out=[]
    for parity in range(2):
        val=[RM([[(Delta+n)**a*r[k]*(-1)**(parity*n) for n,r in enumerate(m)]
                  for a in range(L+1)])*Z for k in range(2)]
        out.append([(val[0][a,b],val[1][a,b]) for a,b in basis(L)])
    return out


def denominator(Delta,l,N):
    v=Q(1)
    for k in range(1,N+1):
        v*=Delta+l+k-1
        if k%2==0:v*=2 if Delta==Q(1,2) and k==2 else 2*Delta-3+k
        if k<=l and (Delta!=l+1 or k!=1):v*=Delta-l-2+k
    return v


def run_test(M,l,Delta,d,domain,small=False):
    K,L=M.K,M.L
    N=K-1 if not l else max(1,K-2-l)
    t=perf_counter()
    values=exact_moments(L,Delta,l,d,N)
    if small:
        from audit_blocks import evaluate_levels
        a=reconstruct(Delta,l,d,N)
        b=evaluate_levels(l,Delta,d,N)
        for n in range(N+1):
            require(a[n]=={j:w for j,w in b[n].items() if w},'states',l,n)
    den=denominator(Delta,l,N)
    require(den>0,'denominator')
    # SharedModel delays the shift to base 3 on the regular scalar
    # half-lines until after applying the linear functional.
    delayed=getattr(M,'scalar_shift',None) is not None
    if domain in ('sigma','odd'):
        (U,V),NN,z=M.sigma if domain=='sigma' else M.odd[l]
        require(NN==N)
        x=Delta-(Q(1,2) if domain=='sigma' or (delayed and not l) else l+1 if l else 3)
        # Scalar shortening at fixed d=1/2 uses the coefficient of x.
        F=Mat([[(int(i==1) if Delta==Q(1,2) else x**i)*d**(2*j)
                for i in range(z+1) for j in range(N+1)]])
        data=[F*U,F*V]
    else:
        require(d==0 and domain in ('epsilon','even'))
        U=M.epsilon if domain=='epsilon' else M.even[l]
        x=Delta-(Q(1,2) if domain=='epsilon' or (delayed and not l) else l+1 if l else 3)
        if l and x:den/=x
        data=[Mat([[x**i for i in range(U.nrows())]])*U]
    count=0
    for k,W in enumerate(data):
        require(W.nrows()==1 and W.ncols()==len(values[k]),'shape')
        for j,(a,b) in enumerate(values[k]):
            require(encloses(W[0,j],a*den,b*den),'wrong moment',L,l,Delta,d,k,j)
            count+=1
    print('PASS',domain,'ell',l,'Delta',Delta,'d',d,'N',N,'both orders',
           sum(range(l+1,l+N+2)),'Fourier coefficients',count,'moments',
           round((perf_counter()-t)*1000),'ms',flush=True)
    return count


def cases(l,short):
    if not l:
        tasks=[(Q(13,25),Q(9,10),'sigma'),(Q(7,5),Q(0),'epsilon'),
               (Q(3),Q(9,10),'odd'),(Q(10,3),Q(0),'even')]
        if short:tasks.append((Q(1,2),Q(1,2),'sigma'))
        return tasks
    tasks=[(Q(l+1)+Q(1,1000),Q(9,10),'odd')]
    if l%2==0:tasks.extend([(Q(l+1)+Q(5,3),Q(0),'even')])
    if l%2==0 and short:tasks.append((Q(l+1),Q(0),'even'))
    return tasks


def audit(L,K,spins=None,M=None,short=False):
    ctx.prec=160
    ctx.threads=1
    t=perf_counter()
    if spins is None:spins=[0,1,2,K//3,K-2]
    print('Coordinate substitution audit',L,K,spins,flush=True)
    if M is None:M=Model(L,K,spins)
    require((L,K)==(M.L,M.K))
    total=0
    for l in spins:
        for Delta,d,domain in cases(l,short):
            total+=run_test(M,l,Delta,d,domain,small=K<=24)
    print('FOURIER AUDIT PASSED',L,K,total,'moments',
          round((perf_counter()-t)*1000),'ms',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('L',nargs='?',type=int,default=7)
    ap.add_argument('K',nargs='?',type=int,default=14)
    ap.add_argument('--spins',type=int,nargs='+')
    ap.add_argument('--short',action='store_true',help='also test fixed-difference short limits')
    args=ap.parse_args()
    audit(args.L,args.K,args.spins,short=args.short)

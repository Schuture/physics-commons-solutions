"""Independent numerical audit of the tracked receiver (not used in proof).

Integrate the pilot POVM and the group output BEFORE differentiating.
The pilot times in this audit are the coincident limit of a sub-window of
arbitrarily close but distinct tags. Pilot outcomes are distinct independent
samples conditional on that phase. This makes a many-pilot check feasible
by evaluating a polynomial in their count. Group tags are unequal.
"""
import argparse
from functools import cache
from itertools import product
from math import comb,prod
from collections import defaultdict
from mpmath import mp
import sympy as sy
from check_optics import visibility,show

@cache
def multiset(m,q,p):
    """Rational construction from the moment-basis coefficients.
    Index all strings, including repeated-station strings.
    """
    u=[sy.Rational(i,m-1) for i in range(m)]
    V=sy.Matrix([[x**i for i in range(m)] for x in u])
    W=V.inv()
    w=W[p,:]
    if q==1:
        return {(i,):w[i] for i in range(m) if w[i]}
    b=(p+q-1)//q
    L=V[:,:b]*W[:b,:]
    H=sy.eye(m)-L
    # Evaluate the trilinear form on point indicators. For q=2 use
    # the two one-high terms only.
    triples={}
    for order in product(range(m),repeat=q):
        a,c=order[:2]
        val=0
        for h in range(m):
            piece=H[h,a]*L[h,c]-H[h,c]*L[h,a]
            if q==3:
                piece*=L[h,order[2]]-H[h,order[2]]
            val+=w[h]*piece
        if val:
            triples[order]=val
    return triples

def moments(m,n,dlt,deriv):
    # r,s are the occupation exponents of g and its conjugate. Index 0
    # contributes no pilot factor. One pilot raw (unit phase) Fourier moment
    # is zero except for frequency zero or a single directed edge.
    count=m-1
    scale=[m/visibility(dlt*i/count).real/n for i in range(1,m)]
    def raw(block):
        e=[block[k]-block[k+count] for k in range(count)]
        e.insert(0,-sum(e))
        norm=sum(abs(x) for x in e)
        if not norm:
            return mp.one,(mp.zero,)*len(deriv)
        if norm!=2:
            return mp.zero,()
        t=(e.index(1)-e.index(-1))*dlt/count
        return (visibility(t).real/m,
                tuple(visibility(t,l)/m for l in deriv))

    @cache
    def coefficients(powers):
        # Exponential partial Bell polynomials, via the block containing
        # the first active labelled factor. Row h multiplies falling(n,h).
        t=sum(powers)
        if t==0:
            return [[mp.one]+[mp.zero]*len(deriv)]
        first=next(i for i,x in enumerate(powers) if x)
        answer=[[mp.zero]*(1+len(deriv)) for _ in range(t+1)]
        for block in product(*(range(int(i==first),x+1) for i,x in enumerate(powers))):
            w,dw=raw(block)
            if w==0:
                continue
            mult=prod(comb(x-int(i==first),b-int(i==first))
                      for i,(x,b) in enumerate(zip(powers,block)))
            rest=tuple(x-b for x,b in zip(powers,block))
            W=mult*w
            dW=[mult*a for a in dw]
            for h,row in enumerate(coefficients(rest),1):
                answer[h][0]+=W*row[0]
                for l,D in enumerate(dW,1):
                    answer[h][l]+=D*row[0]+W*row[l]
        return answer

    @cache
    def moment(powers):
        factor=mp.fprod(scale[k%count]**b for k,b in enumerate(powers))
        result=[mp.zero]*(len(deriv)+1)
        for k,row in enumerate(coefficients(powers)):
            if k:
                factor*=n-k+1
            for i,c in enumerate(row):
                result[i]+=factor*c
        return tuple(result)
    return moment

def group(m,q,alpha,delta,target=None,full=True):
    if target is None:
        target=2*m-2
    assert 2<=target<=2*m-2
    k=target//2
    d=delta**2
    lam=d**(-k/alpha)
    H=lam**(-1/(1+alpha))
    v=H**alpha
    L=1/lam
    qnt=1/(4*v)
    # Avoid an off-by-one at an exactly integral pilot count.
    n=max(1,int(mp.nint(qnt) if abs(qnt-mp.nint(qnt))<mp.sqrt(mp.eps) else mp.floor(qnt)))
    # pilot cluster time 0, first tag at 5H/8. Same covariance factor
    # as applying the four dilations and compensating by independent noise.
    times=[mp.mpf(5)*H/8+t*L for t in [mp.zero,mp.mpf(1)/8,mp.mpf(7)/8][:q]]
    V=[[4**alpha*(x**alpha+y**alpha-abs(x-y)**alpha) for x in times] for y in times]
    columns=list(range(2,2*m-1)) if full else [target]
    use=sorted({r for j in columns for r in (j//2,(j+1)//2)})
    cs={p:{a:mp.mpf(x) for a,x in multiset(m,q,p).items()} for p in use}
    @cache
    def counts(a):
        return tuple(a.count(i) for i in range(1,m))

    @cache
    def inner(i,j):
        result=defaultdict(lambda:mp.zero)
        for a,x in cs[i].items():
            if a in cs[j]:
                result[counts(a)]+=x*cs[j][a]
        return {a:x for a,x in result.items() if x}

    @cache
    def field(b,a):
        # rho_{b,a}, with zero p-dependent prefactors for the pilot.
        def exponent(i,j):
            return ((b[i]==b[j])+(a[i]==a[j])-(b[i]==a[j])-(a[i]==b[j]))
        att=mp.exp(-mp.fsum(V[i][j]*exponent(i,j) for i,j in product(range(q),repeat=2))/2)
        args=[delta*(x-y)/(m-1) for x,y in zip(b,a)]
        coeff=[visibility(x).real for x in args]
        F=att*mp.fprod(coeff)/m**q
        return [F]+[F*mp.fsum(visibility(x,l)/r for x,r in zip(args,coeff)) for l in columns]

    @cache
    def bilinear(i,j):
        # The keys keep all powers of the pilot variables. This grouping
        # permits exact averaging over all possible pilot measurement results.
        result=defaultdict(lambda:[mp.zero]*(1+len(columns)))
        for a,x in cs[i].items():
            for b,y in cs[j].items():
                row=result[counts(a)+counts(b)]
                for l,w in enumerate(field(b,a)):
                    row[l]+=x*y*w
        return result

    grad=moments(m,n,delta,columns)
    second=moments(m,n,delta,())
    jac=mp.zeros(len(columns))
    relative=mp.zeros(len(columns))
    variance=[]
    for index,j in enumerate(columns):
        p=j//2
        terms=[(p,p,mp.one)] if j==2*p else [(p,p+1,mp.j),(p+1,p,-mp.j)]
        mean=mp.zero
        sec=mp.zero
        dr=[mp.zero]*len(columns)
        dp=[mp.zero]*len(columns)
        for a,b,f in terms:
            for powers,row in bilinear(a,b).items():
                base,*rates=grad(powers)
                mean+=f*base*row[0]
                for l,c in enumerate(rates):
                    dr[l]+=f*base*row[l+1]
                    dp[l]+=f*c*row[0]
            for x,y,g in terms:
                for powers,row in bilinear(a,y).items():
                    for shift,beta in inner(b,x).items():
                        idx=tuple(a0+b0 for a0,b0 in zip(powers,shift+shift))
                        sec+=f*g*row[0]*beta*second(idx)[0]
        assert abs(sec.imag)<mp.power(10,-mp.dps//2)
        var=sec.real-mean.real**2
        assert var>0
        variance.append(var)
        for l,Lcol in enumerate(columns):
            assert abs((dr[l]+dp[l]).imag)<mp.power(10,-mp.dps//2)
            jac[index,l]=(dr[l]+dp[l]).real/delta**Lcol
            relative[index,l]=dp[l].real/delta**Lcol
    t=columns.index(target)
    inv=jac**-1
    # Randomized row sampler, centering each row at its actual nominal mean.
    res=mp.fsum(len(columns)*inv[t,i]**2*x for i,x in enumerate(variance))
    err=mp.norm(inv*jac-mp.eye(len(columns)))
    assert err<mp.power(10,-mp.dps//3)
    show(m,q,alpha,delta,n,jac[t,t],relative[t,t],variance[t]/d**k,
         d**k/res,err)
    field.cache_clear()
    bilinear.cache_clear()
    inner.cache_clear()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--m',type=int,default=3)
    ap.add_argument('--q',type=int,default=2)
    ap.add_argument('--alpha',choices=['1','5/3'],default='5/3')
    ap.add_argument('--dps',type=int,default=100)
    ap.add_argument('--deltas',nargs='+',default=['0.01','1e-4','1e-6'])
    ap.add_argument('--target',type=int,default=None)
    ap.add_argument('--target-only',action='store_true')
    args=ap.parse_args()
    mp.dps=args.dps
    alpha=mp.one if args.alpha=='1' else mp.mpf(5)/3
    if args.target is not None:
        print('target',args.target)
    print('m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance '
          'scaled-information inverse-error',flush=True)
    for d in args.deltas:
        group(args.m,args.q,alpha,mp.mpf(d),target=args.target,full=not args.target_only)

if __name__=='__main__':
    main()

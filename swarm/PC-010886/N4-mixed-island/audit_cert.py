#!/usr/bin/env python3
"""Independent small tests of arithmetic, positivity, sign conventions and coverage.
None are needed to run verify.py.
"""
from itertools import product
from math import comb, factorial
import cmath
import verify as v
from flint import arb as A, arb_mat as Mat, fmpq as Q, ctx, fmpq_poly as P
from tiles import Box, sym, idx, affine, convert
from positive import split, halves, Positive, NotPositive, ok
from certify import Proof, Model, wedge
from radial import require
from basis import derivatives, radius
from audit_blocks import direct, evaluate_levels


def contains(x,q):
    return abs(x.mid().fmpq()-q)<=x.rad().fmpq()


def expect_rejection(fn,exc=ValueError):
    try:
        fn()
    except exc:
        return
    raise ValueError('accepted bad input')


def arithmetic():
    for mid,err in [(Q(2,3),Q(1,7)),(Q(-5,11),Q(3,2)),(Q(1,2**240),Q(1,3**40))]:
        a=A(mid,A(err))
        b=sym(a)
        require(b.rad().fmpq()>=abs(a.mid().fmpq())+a.rad().fmpq(),'sym')
    require(not ok([A(1,2)]) and not ok([A(2),A(2,4),A(2)]),'interval sign')
    s1,s2,e1,e2=Q(1,2),Q(14,25),Q(7,8),Q(3,2)
    total=0
    for t in [2,5,8]:
        B=Box(s1,s2,e1,e2,t)
        a=B.axes(11,'s')
        b=B.axes(11,'e')
        u=B.mixed(7,6)
        H,G=B.factored(7,6)
        F=Mat([[H[k,i] if j==l else A(0) for l in range(7) for i in range(t+1)]
               for j in range(7) for k in range(8)])*G
        c=B.mul(a.tolist()[8],b.tolist()[7])
        zz=B.exponent(4*radius(),1,-1)
        f=P([3,-2,0,4,1])**3
        den=B.den(f,'e')
        sub=B.substitute(u,'s')
        for X,Y in product([Q(-1),Q(-4,9),Q(1,3),Q(1)],repeat=2):
            s=B.sc+X*B.sw
            e=B.ec+Y*B.ew
            h=(e+s)/2
            q=(e-s)**2
            ev=Mat([[X**i*Y**j] for i,j in idx(t)])
            for mat,x in [(a,s),(b,e)]:
                for k,val in enumerate((mat*ev).entries()):
                    require(contains(val,x**k),'axis')
            vals=[q**j*h**i for j in range(7) for i in range(8)]
            for r,w,z in zip((u*ev).entries(),(F*ev).entries(),vals):
                require(contains(r,z) and contains(w,z),'mixed',X,Y,t,z)
                total+=1
            for poly,exact in [(den,f(e-Q(1,2))),(sub,P(vals)(s-Q(1,2))),(c,s**8*e**7)]:
                require(contains((Mat([poly])*ev)[0,0],exact),'substitution')
            exp_eval=(Mat([zz])*ev)[0,0]
            require(exp_eval.overlaps((4*radius())**A(s-e)),'exponential')
        # Test a homogeneous substitution against exact rationals.
        for n in (t,2*t+3):
            left,right=split(n)
            vec=[Q((-1)**j*(j+1)**2,j+3) for j in range(n+1)]
            pol=P(vec)
            for z in (Q(0),Q(2,5),Q(41,3)):
                for M,x,y in [(left,z/2,1+z/2),(right,Q(1,2)+z,Q(1,2))]:
                    out=(Mat([[z**i for i in range(n+1)]])*M*Mat([vec]).transpose())[0,0]
                    require(contains(out,y**n*pol(x/y)),'half-line')
                w=z/(1+z)
                def bern(w):
                    return Mat([[comb(n,i)*w**i*(1-w)**(n-i) for i in range(n+1)]])
                for H,q in zip(halves(n),(w/2,(1+w)/2)):
                    require(all(a.overlaps(b) for a,b in zip((bern(w)*H).entries(),bern(q).entries())),'Bernstein')
        for X,Y in [(Q(0),Q(0)),(Q(1,2),Q(-1,4)),(Q(-1),Q(1))]:
            vx,vy=(1+X)/2,(1+Y)/2
            def basis(v):
                return [comb(t,i)*v**i*(1-v)**(t-i) for i in range(t+1)]
            weights=Mat([[a*b] for a in basis(vx) for b in basis(vy)])
            for (i,j),z in zip(idx(t),(convert(t)*weights).entries()):
                require(contains(z,X**i*Y**j),'conversion')
    print('interval signs, substitutions, exponential, split, Bernstein and',total,'mixed entries under each of the two maps OK')


def signs():
    # |h|^2 <= 4xz is necessary. At the corners h=0 can disguise
    # a violation at the center. Likewise a negative interval of z
    # can hide strictly between positive endpoint coefficients.
    def ext(a,b=0,c=0):
        return [a,0,0,c,0,b]
    good=[Mat([ext(1)]),Mat([ext(Q(19,10),Q(-19,10))]),Mat([ext(1)])]
    bad=[good[0],Mat([ext(Q(21,10),Q(-21,10))]),good[2]]
    Positive(2).check(good,1)
    expect_rejection(lambda:Positive(2).check(bad,2),NotPositive)
    for a in (Q(1,3),Q(137,101),Q(12)):
        p=P([-a,1])**2
        for eps in (Q(1,100),Q(1,10**8)):
            Positive(2).check([Mat([ext(c) for c in (p+eps).coeffs()])],3)
            expect_rejection(lambda:Positive(2).check([Mat([ext(c) for c in (p-eps).coeffs()])],4),NotPositive)
    # Positive on endpoints of a wedge, negative between them.
    m=[Mat([[1]]),Mat([[-3]]),Mat([[1]])]
    p=wedge(m,(Q(1),Q(0),Q(0),Q(1)))
    require(p[0][0][0,0]>0 and p[1][0][0,0]>0 and p[2][0][0,0]<0,'wedge')
    print('determinant, wedge and polynomial interior negative controls rejected')


def coverage():
    def arc(a,b,c,d):
        return {'wedge':[a,b,c,d]}
    a=arc(0,-1,1,1)
    b=arc(1,2,0,1)
    c=arc(1,1,1,2)
    d=arc(1,1,-1,-2)
    require(v.covers_angle([a,b,c]) and v.covers_angle([c,d]),'projective seams')
    require(not v.covers_angle([a,b]) and v.covers_angle([a,b],(1,2)),'missing arc')
    require(not v.covers_angle([a,b],(1,2),inside=True) and v.covers_angle([c],(1,2),inside=True),'interior')
    tiles=v.readfiles(v.FILES)
    r=[row for _,row in tiles]
    v.frame_coverage(r,v.OUTER,v.INNER)
    expect_rejection(lambda:v.frame_coverage([row for name,row in tiles if not name.startswith('wide#')],v.OUTER,v.INNER))
    # A minuscule open geometric crack in an otherwise covered box.
    rows=[{'box':[0,71,0,120]},{'box':[71,91,0,41]},{'box':[71,91,42,120]}]
    expect_rejection(lambda:v.cover(rows,[0,91,0,120]))
    rows[1]['box'][-1]=42
    v.cover(rows,[0,91,0,120])
    print('coverage seams, missing layer, arc and one-unit hole controls OK')


def wick():
    # Wick contractions of :phi^n:/sqrt(n!) for n=1,2, starting
    # from point distances, without assuming any mixed prefactor.
    pairs=[(i,j) for i in range(4) for j in range(i+1,4)]
    def H(ms,z):
        rho=z/(1+cmath.sqrt(1-z))**2
        pts=(-rho,rho,1,-1)
        r=abs(rho)
        total=0.
        for ns in product(range(3),repeat=6):
            if any(sum(n for (a,b),n in zip(pairs,ns) if i in (a,b))!=m for i,m in enumerate(ms)):
                continue
            term=1.
            for (a,b),n in zip(pairs,ns):
                term/=abs(pts[a]-pts[b])**n*factorial(n)
            for m in ms:
                term*=factorial(m)**.5
            total+=term
        return total*(2*r)**(sum(ms[:2])/2)*2**(sum(ms[2:])/2)
    err=0.
    for z in [.25,.5,.31+.09j,.72-.28j,.55+.6j]:
        for fields,p in [((1,1,1,1),.5),((2,2,2,2),1.),((1,1,2,2),.75),((1,2,1,2),.75)]:
            i,j,k,l=fields
            a=abs(1-z)**(2*p)*H(fields,z)
            b=abs(z)**(2*p)*H((k,j,i,l),1-z)
            err=max(err,abs(1-a/b))
        rho=z/(1+cmath.sqrt(1-z))**2
        r=abs(rho)
        U=abs(1-rho)
        V=abs(1+rho)
        # H_1122 equals 1+8r(U^-2+V^-2), so a*b=4.
        err=max(err,abs(1-H((1,1,2,2),z)/(1+8*r*(U**(-2)+V**(-2)))))
        # The spin sign sends eta to -eta at each fixed radius.
        flip=-4*rho/(1-rho)**2
        err=max(err,abs(1-H((2,1,1,2),z)/H((1,2,1,2),flip)))
    require(err<5.e-14,'Wick crossing')
    print('free Wick mixed crossing and pair reversal max relative residual',err)


def direct_functional():
    """Compare a submitted functional against state-by-state direct evaluations."""
    L,K=11,23
    M=Model(L,K)
    tiles=v.readfiles(['edge','outer'])
    # edge includes the exceptional external point s=1/2, e=1.
    row=next(row for name,row in tiles if name=='outer#16')
    require(row['L']==L and row['K']==K,'unexpected test case')
    a=row['alpha']
    box=Box(*(Q(i,v.D) for i in row['box']),row['t'])
    proof=Proof(M,box,a)
    proof.check()
    expect_rejection(lambda: Proof(M,box,[-x for x in a]).check(),NotPositive)
    expect_rejection(lambda: Proof(M,box,[0 for x in a]).check(),NotPositive)
    print('valid tile accepted, sign-flipped and zero functionals rejected')
    X,Y=Q(2,7),Q(-3,8)
    s=box.sc+X*box.sw
    e=box.ec+Y*box.ew
    h=(s+e)/2
    d=e-s
    R=radius()
    point=Mat([[X**i*Y**j] for i,j in idx(box.t)])
    def val(rows,x=Q(0)):
        w=Mat([[x**i for i in range(rows.nrows())]])
        return (w*rows*point)[0,0]
    def state(E,j,odd):
        ans=[]
        fields=[h,h,h] if odd else [s,e,h,h]
        kk=[2,3,4] if odd else [0,1,2,4]
        cache={}
        for k,p in zip(kk,fields):
            if p not in cache:
                cache[p]=direct(L,E,j,p)
            f=cache[p][int(k!=4)]
            ans.append(sum(x*y for x,y in zip(a[k*M.n:(k+1)*M.n],f)))
        if odd:
            return [ans[0]+(-1)**j*ans[1]-ans[2]]
        return [ans[0],ans[2]+ans[3],ans[1]]
    def finite(Delta,ell,odd):
        N=K-1 if ell==0 else max(1,K-2-ell)
        coeff=evaluate_levels(ell,Delta,d if odd else Q(0),N)
        out=[A(0)]*(1 if odd else 3)
        for n,layer in enumerate(coeff):
            for j,b in layer.items():
                if b:
                    for k,z in enumerate(state(Delta+n,j,odd)):
                        out[k]+=R**n*b*z
        return out
    I=sum(state(Q(0),0,False))
    require(I>0 and val(proof.identity).overlaps(I),'identity')
    eps=finite(e,0,False)
    sig=finite(s,0,True)[0]
    eps[0]+=(4*R)**A(s-e)*sig
    den=M.den(s-Q(1,2))*M.den(e-Q(1,2))
    require(ok(eps),'light positivity')
    for actual,entry in zip(eps,proof.light()):
        require(val(entry).overlaps(actual*den),'light agreement')
    # Check the sign of the shift independently of which side
    # actually yields a bound for this small illustrative tile.
    for coordinate,sign,c in [(0,-1,Q(13,12)),(1,1,Q(3,2))]:
        shifted=Proof(M,box,a,ope=(coordinate,sign,c))
        shifted.identity=proof.identity
        expected=eps[:]
        expected[2*coordinate]+=I*(4*R)**A(-e)/c**2
        for actual,entry in zip(expected,shifted.light()):
            require(val(entry).overlaps(actual*den),'shift agreement')
        for v1,v2 in [(Q(19,20),Q(4,3)),(c,Q(0)),(Q(0),c)]:
            def quadratic(z):
                return (4*R)**A(e)*(v1**2*z[0]+v1*v2*z[1]+v2**2*z[2])
            require((I+quadratic(eps)).overlaps(I*(1-(v1,v2)[coordinate]**2/c**2)+quadratic(expected)),'OPE identity')
    print('direct identity, light matrix and both OPE shifts OK')
    for ell,Delta,odd in [(0,Q(16,5),False),(2,Q(3),False),(4,Q(19,3),False),
                          (0,Q(3),True),(1,Q(201,100),True),(2,Q(10,3),True)]:
        x=Delta-(ell+1 if ell else 3)
        N=K-1 if ell==0 else max(1,K-2-ell)
        # Evaluate the suggested denominator independently at Delta.
        def D(z):
            out=1
            for i in range(1,N+1):
                out*=z+ell+i-1
                if i%2==0:
                    out*=2*z-3+i
                if i<=ell and (odd or i>1):
                    out*=z-ell-2+i
            return out
        true=finite(Delta,ell,odd)
        require(ok(true),'direct positivity')
        rows=[proof.odd(M.odd[ell],ell)] if odd else proof.even(M.even[ell])
        require(len(rows)==len(true))
        for m,w in zip(rows,true):
            require(val(m,x).overlaps(D(Delta)*w),'finite',ell,Delta,odd)
    print('direct regular multiplets including stress and near-conserved odd vector OK')
    for E,j in [(Q(K),0),(Q(K),K-1),(Q(101,2),50),(Q(1000),251)]:
        require(ok(state(E,j,False)) and ok(state(E,j,True)),'tail sample')
    print('direct state tail samples OK')


def main():
    ctx.prec=180
    ctx.cap=20
    ctx.threads=1
    arithmetic()
    signs()
    coverage()
    wick()
    direct_functional()
    print('CERTIFICATE AUDIT PASSED')


if __name__=='__main__':
    main()

#!/usr/bin/env python3
"""Exact checks at both shortening loci and on the special edge tile."""
from flint import ctx,fmpq as Q,fmpq_poly as P,arb as A,arb_mat as Mat
from radial import levels,require
from basis import radius
from certify import Proof,Model,Box
from tiles import idx
from audit_blocks import direct,evaluate_levels
from positive import ok
import verify


def endpoint(ell,N):
    D=Q(1,2) if ell==0 else Q(ell+1)
    shift=2 if ell==0 else 1
    den,main=levels(ell,D,N)
    new=max(0,ell-1)
    base=Q(1,2) if new==0 else Q(new+1)
    d,col=levels(new,base,N-shift)
    z=D+shift-base
    require(den[0]==0 and den[1]>0 and d(z)>0)
    q=P([0,1])
    k=Q(4,3)*(q-Q(1,4))**2 if ell==0 else Q(2*ell,2*ell+1)*q
    count=0
    for n in range(N+1):
        compare={} if n<shift else col[n-shift]
        for j in set(main[n])|set(compare):
            value=P([x[0] for x in main[n].get(j,[])])/den[1]
            target=P([x(z) for x in compare.get(j,[])])/d(z)
            require(value==target*k,'null descendant',ell,N,n,j)
            count+=1
    print('residue at spin',ell,'level through',N,'polynomial identities',count,'OK')


def edge():
    ctx.prec=200
    ctx.cap=18
    D=verify.D
    row=next(r for _,r in verify.readfiles(['edge']) if r['box'][2]<D<r['box'][3])
    L=row['L']
    M=Model(L,row['K'])
    N=M.K-1
    box=Box(*[Q(x,D) for x in row['box']],row['t'])
    require(box.sc-box.sw==Q(1,2),'edge')
    proof=Proof(M,box,row['alpha'],factored=False)
    proof.check()
    res=proof.odd(M.residue(),0)
    light=proof.light()
    R=radius()
    for s,e in [(Q(1,2),Q(1)),(Q(2001,4000),Q(26,25)),
                (Q(1,2),Q(101,100))]:
        h=(s+e)/2
        d=e-s
        q=d*d
        X=(s-box.sc)/box.sw
        Y=(e-box.ec)/box.ew
        require(abs(X)<=1 and abs(Y)<=1,'test location')
        vec=Mat([[X**i*Y**j] for i,j in idx(box.t)])
        def val(m):return (m*vec)[0,0]
        def apply(k,E,j):
            para=[s,e,h,h,h][k]
            coeff=direct(L,E,j,para)[int(k!=4)]
            return sum(x*y for x,y in zip(row['alpha'][k*M.n:(k+1)*M.n],coeff))
        def odd(E,j):
            return apply(2,E,j)+(-1)**j*apply(3,E,j)-apply(4,E,j)
        def mulsum(delta,levels):
            return sum(R**n*b*odd(delta+n,j) for n,layer in enumerate(levels)
                       for j,b in layer.items() if b)
        residue=mulsum(Q(5,2),evaluate_levels(0,Q(5,2),d,N-2))*Q(4,3)*R**2*M.den[1]
        require(residue>0 and val(res).overlaps(residue),'pole quotient')
        if s>Q(1,2) or q==Q(1,4):
            eps=evaluate_levels(0,e,Q(0),N)
            U=[sum(R**n*b*apply(k,e+n,j) for n,layer in enumerate(eps) for j,b in layer.items() if b)
               for k in [0,2,4,1]]
            x=s-Q(1,2)
            den_e=M.den(e-Q(1,2))
            den_s=M.den.right_shift(1)(x)
            if x:
                W=mulsum(s,evaluate_levels(0,s,d,N))*den_s-residue*(q-Q(1,4))**2/x
            else:
                W=den_s*sum(R**n*odd(s+n,n) for n in range(N+1))
            y=[U[0]*den_s+(4*R)**A(s-e)*W,(U[1]+U[2])*den_s,U[3]*den_s]
            require(ok(y),'direct PSD')
            for entry,calc in zip(y,light):
                require(val(calc).overlaps(entry*den_e),'direct edge')
        print('edge test',s,e,'OK')


if __name__=='__main__':
    for ell,N in [(0,6),(1,7),(0,22),(1,21),(2,20),(5,18),(10,12),(19,7)]:endpoint(ell,N)
    edge()
    print('RESIDUE AUDIT PASSED')

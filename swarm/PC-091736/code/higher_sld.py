"""Additional normalized 120-state SLD tests, with all Legendre columns.
Arbitrary precision diagnostic of the fixed-tag contrast and gap bounds.
Only finite-precision regression. No numerical inference used as a proof.
"""
from mpmath import mp
from check_optics import state,show
import argparse

def check(m,alpha,delta,B,working):
    # r is the power of a typical exterior lag. First gap is one
    # third of the shorter of r^(1/alpha) and D_top^(1/alpha).
    mp.dps=working
    alpha=mp.mpf(5)/3 if alpha=='5/3' else mp.one
    r=delta**B
    d=delta**2
    labels=list(range(2,2*m-1))
    def cutoff(k):
        return d**k+d**((k+1)//2)*r+d*r**2
    L=r**(1/alpha)
    s=min(L,cutoff(m-1)**(1/alpha))/3
    times=[mp.zero]+[s+L*l for l in range(m-1)]
    orders,_,(rho,*raw)=state(delta,times,alpha,labels)
    bases=[(cutoff(j//2)+s**alpha)/delta**(2*j) for j in labels]
    # Real derivatives for odd j after removing i. Even and odd are
    # orthogonal, with skew and symmetric coordinate types respectively.
    E=[mat.apply(mp.im if j%2 else mp.re)*mp.sqrt(scale)
       for j,mat,scale in zip(labels,raw,bases)]
    rho=rho.apply(mp.re)
    lam,U=mp.eigsy(rho)
    assert min(lam)>0
    err=mp.norm((U*mp.diag(lam))*U.T-rho)
    assert err < min(lam)*mp.mpf('1e-18')
    N=len(orders)
    J=mp.zeros(len(E))
    for parity in [0,1]:
        idx=[i for i,j in enumerate(labels) if j%2==parity]
        mats={i:(U.T*E[i])*U for i in idx}
        for i in idx:
            Ls=mp.zeros(N)
            for l in range(N):
                for h in range(N):
                    Ls[l,h]=2*mats[i][l,h]/(lam[l]+lam[h])
            for j in idx:
                J[i,j]=mp.fdot(Ls,mats[j])
    assert mp.norm(J-J.T)<mp.mpf('1e-18')*mp.norm(J)
    Jinv=J**-1
    assert mp.norm(J*Jinv-mp.eye(len(labels)))<mp.mpf('1e-18')
    eff=[1/Jinv[i,i] for i in range(len(E))]
    assert all(0<x<=(1+mp.mpf("1e-18"))*J[i,i] for i,x in enumerate(eff))
    show(m,alpha,delta,B,min(lam),err/min(lam),eff)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--m',type=int,default=5)
    ap.add_argument('--alpha',nargs='+',default=['1','5/3'])
    ap.add_argument('--powers',nargs='+',type=int,default=[1,3,4,5,8])
    ap.add_argument('--deltas',nargs='+',default=['.02','1e-4','1e-6'])
    ap.add_argument('--dps',type=int,default=190)
    args=ap.parse_args()
    mp.dps=args.dps
    print('m alpha delta beta min-eigen residual/min-eigen scaled-efficient-j2-through-j(2m-2)',flush=True)
    for alpha in args.alpha:
        for beta in args.powers:
            for delta in args.deltas:
                check(args.m,alpha,mp.mpf(delta),beta,args.dps)


#!/usr/bin/env python3
"""Independent checks on selected archived minima using NumPy and SciPy.

This uses a KD-tree, a sparse pair incidence matrix and SuperLU, independently
of the production neighbor lists, differentiation code and Cholesky solver.
No Monte Carlo or C++ build is needed.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import argparse
from io import BytesIO
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy import sparse, linalg
from scipy.sparse.linalg import splu, eigsh
from build_tables import ROOT, snapshots

SEEDS = (11000,30000,51000,80000,81000,82000,26000,70003)


def radial(k, t):
    """Unshifted V, dV/dt, d²V/dt² in t = r/sigma (not r²/sigma²)."""
    if k == 0:
        return np.asarray([4*(t**-12 - t**-6),4*(-12*t**-13+6*t**-7),
                           4*(156*t**-14-42*t**-8)])
    return np.asarray([t**(-k), -k*t**(-k-1), k*(k+1)*t**(-k-2)])


def check(data, info, modes, gamma, harmonic):
    lines = BytesIO(data)
    N, n, rho, *_ = map(float, lines.readline().split())
    N, n = int(N), int(n)
    xyz = np.loadtxt(lines)
    assert len(xyz) == N == info.N
    R,s = xyz[:,:2],xyz[:,2]
    L = np.sqrt(N/rho)
    V = L*L
    def mic(x):
        return x - L*np.rint(x/L)
    i,j = cKDTree(R,boxsize=L).query_pairs(2.55, output_type="ndarray").T
    d = mic(R[i]-R[j])
    if n:
        sigma = (s[i]+s[j])*.5*(1-.2*np.abs(s[i]-s[j]))
        eps, rc = np.ones(len(i)), 1.25
    else:
        label = (s[i]+s[j]).astype(int)
        sigma = np.asarray([1.,.8,.88])[label]
        eps, rc = np.asarray([1.,1.5,.5])[label], 2.5
    length = np.linalg.norm(d,axis=1)
    active = length < sigma*rc
    # Obtain shift coefficients by a 3x3 linear system.
    C = np.array([[1,rc**2,rc**4],[0,2*rc,4*rc**3],[0,2,12*rc**2]])
    a,b,c = np.linalg.solve(C,-radial(n,rc))
    def calc(x):
        r = np.linalg.norm(x,axis=1)
        t = r/sigma
        v,vp,vpp = radial(n,t)
        ep=eps*(t<rc)
        return ep*(v+a+b*t**2+c*t**4), ep/sigma*(vp+2*b*t+4*c*t**3),ep/sigma**2*(vpp+2*b+12*c*t**2)
    U,du,d2 = calc(d)
    uv = d / length[:,None]
    m = len(i)
    idx = np.arange(m)
    D = sparse.coo_matrix((np.r_[np.ones(m),-np.ones(m)], (np.r_[idx,idx],np.r_[i,j])),
                          shape=(m,N)).tocsr()
    B = sparse.kron(D,sparse.eye(2),format="csr")
    def forces(x):
        return -np.asarray(D.T @ (x*(calc(x)[1]/np.linalg.norm(x,axis=1))[:,None])).ravel()
    F = forces(d)
    u = du/length
    block = u[:,None,None]*np.eye(2)+(d2-u)[:,None,None]*uv[:,:,None]*uv[:,None,:]
    W = sparse.bsr_matrix((block,np.arange(m),np.arange(m+1)),shape=(2*m,2*m))
    H = (B.T @ W @ B).tocsc()
    H.eliminate_zeros()
    lu = splu(H[:-2,:-2].tocsc())
    def solve(v):
        z = np.r_[lu.solve(v[:-2]),0.,0.].reshape(N,2)
        return (z-z.mean(axis=0)).ravel()
    x,y=d.T
    Uxy=np.column_stack((y,0*y)).ravel()
    Upu=np.column_stack((x,-y)).ravel()*.5
    Uvol=d.ravel()*.5
    E=np.column_stack((Uxy,Upu,Uvol))
    Xi = -B.T @ (W @ E)
    M=E.T @ (W @ E) - Xi.T @ np.column_stack([solve(z) for z in Xi.T])
    M[1,1]+=.25*(du @ length)
    M[2,2]-=.25*(du @ length)
    M[0,1]+=.5*(u @ (x*y))
    M/=V
    Gxy,Gpu,K = np.diag(M)
    elerr=max(abs(Gxy-info.G_xy),abs(Gpu-info.G_pure),abs(K-info.K),abs(M[0,1]-info.G_cross))
    # Finite differences on the same nearby periodic images.
    h=1.e-6
    z=np.random.default_rng(20261226).normal(size=2*N)
    dz=(B@z).reshape(-1,2)
    hz=(forces(d-h*dz)-forces(d+h*dz))/(2*h)
    herr=np.linalg.norm(H@z-hz)/np.linalg.norm(hz)
    def xi_error(v,basis):
        delta=basis.reshape(-1,2)
        fd=(forces(d+h*delta)-forces(d-h*delta))/(2*h)
        return np.linalg.norm(v-fd)/np.linalg.norm(v)
    xerr=max(xi_error(Xi[:,0],Uxy),xi_error(Xi[:,1],Upu))
    # Explicit real sine and cosine pair with amplitude sqrt(2/N).
    vec=np.asarray([(a,b) for a in range(5) for b in range(-4,5)
                    if (a>0 or b>0) and a*a+b*b<=16])*2*np.pi/L
    mag=np.linalg.norm(vec,axis=1)
    ell=vec/mag[:,None]
    T=np.column_stack((-ell[:,1],ell[:,0]))
    angle=vec @ R.T
    vp=np.sqrt((K+Gxy)/rho)
    vt=np.sqrt(Gxy/rho)
    terms=[]
    for X in Xi[:,:2].T:
        rate=0.
        for wave,speed in [(T,vt),(ell,vp)]:
            amp=(wave @ X.reshape(N,2).T)*np.sqrt(2/N)
            ss=(np.sum(amp*np.sin(angle),axis=1)**2+np.sum(amp*np.cos(angle),axis=1)**2)/2
            rate+=np.mean(ss/mag**2)/speed**4
        terms.append(rate/(4*rho*vt**2))
    perr=abs(np.mean(terms)/info.B3_pw_avg-1)
    # Compare to direct complex sparse solves (no frequency recurrence).
    gw = [.6,1.,1.4] if n==0 else [.3,.5,.9]
    gerr=[]
    for w in gw:
        t=gamma[np.isclose(gamma.omega,w)].iloc[0]
        Lz=H-(w+.04j)**2*sparse.eye(2*N,format="csc")
        Y=splu(Lz.tocsc()).solve(Xi[:,:2].astype(complex))
        val=w*rho/N*np.mean(np.diag(Xi[:,:2].T @ Y).imag/[Gxy,Gpu])
        gerr.append(abs(val/t.eta04-1))
    # Independent near-zero spectrum and shear projections.
    lam,Q=eigsh(H,k=26,sigma=-1e-5,which="LM",v0=z,tol=1e-12)
    order=lam.argsort()
    Q=Q[:,order];lam=lam[order]
    assert np.max(np.abs(lam[:2]))<1e-8 and lam[2]>0
    sub=harmonic.iloc[:24]
    werr=max(abs(np.sqrt(lam[2:])/sub.omega-1))
    proj=(Q[:,2:].T @ Xi[:,:2])**2
    source=sub[["gamma_xy","gamma_pu"]].to_numpy()**2
    projerr=np.linalg.norm(proj-source)/np.linalg.norm(source)
    # Reconstruct each retained PHM from its recorded cavity and iteration.
    P = (sparse.diags(uv[:,0]) @ B[::2,:] + sparse.diags(uv[:,1]) @ B[1::2,:])[active,:].tocsr()
    def bond_pr(squared):
        return squared.sum(axis=0)**2/(squared.shape[0]*(squared**2).sum(axis=0))
    harmonic_pr=bond_pr((P @ Q[:,2:])**2)
    phm_pr=[]
    mid=R[i]-.5*d
    omerr=prerr=gn=costerr=0.
    modes_z=[]
    for r in modes.itertuples():
        cy,cx=divmod(r.start,info.grid)
        ctr=L*(np.array([cx,cy])+.5)/info.grid
        inside=np.linalg.norm(mic(R-ctr),axis=1)<info.radius
        dist=np.linalg.norm(mic(mid-ctr),axis=1)
        first=dist[active & inside[i] & inside[j]].min()
        k=np.nonzero((dist[active]==first))[0][0]
        cut=np.repeat(inside,2)
        local=P[:,cut]
        chol=linalg.cho_factor(H[cut,:][:,cut].toarray(),lower=True)
        rhs=local.getrow(k).toarray().ravel()
        for _ in range(8):
            a0=linalg.cho_solve(chol,rhs)
            a0/=np.linalg.norm(a0)
            rhs=local.T @ ((local @ a0)**3)
        r0=np.zeros(2*N)
        r0[cut]=a0
        for _ in range(r.iter):
            r0=solve(P.T @ ((P @ r0)**3))
            r0/=np.linalg.norm(r0)
        modes_z.append(r0)
        bp=bond_pr((P @ r0)**2)
        assert abs(bp/r.e_bpr-1)<1e-5
        phm_pr.append(bp)
        st=H @ r0; val=st @ r0
        b4=sum((P @ r0)**4)
        resid=np.linalg.norm(st-(val/b4)*(P.T @ ((P @ r0)**3)))/np.linalg.norm(st)
        neff=1/np.sum(np.sum(r0.reshape(N,2)**2,axis=1)**2)
        omerr=max(omerr,abs(np.sqrt(val)-r.omega))
        costerr=max(costerr,abs(val**2/b4/r.cost-1))
        prerr=max(prerr,abs(neff/r.N_eff-1))
        gn=max(gn,resid)
    overlap=0.
    if modes_z:
        Z=np.asarray(modes_z)
        overlap=np.abs(Z @ Z.T - np.eye(len(Z))).max()
    result=dict(seed=info.seed,N=N,model=info.model,n_modes=len(modes_z),
                energy_err=abs(U.sum()/N-info.eIS),force_max=max(abs(F)),
                H_fd_rel=herr,Xi_fd_rel=xerr,elastic_abs=elerr,PW_rel=perr,
                Gamma_rel=max(gerr),harm_omega_rel=werr,harm_proj_rel=projerr,
                phm_omega_abs=omerr,phm_Neff_rel=prerr,phm_cost_rel=costerr,
                phm_res=gn,pair_overlap=overlap,harm_bond_median=np.median(harmonic_pr),
                phm_bond_median=np.median(phm_pr) if phm_pr else np.nan)
    print(result,flush=True)
    assert result["energy_err"]<1e-9 and result["force_max"]<2e-10
    assert max(herr,xerr)<1e-5 and elerr<1e-7 and perr<1e-7
    assert werr<1e-6 and projerr<1e-5 and max(gerr)<1.e-3
    assert max(omerr,prerr,costerr)<1e-4 and gn<=1.01e-5 and overlap<=.500001
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=ROOT/"data")
    parser.add_argument("--out",type=Path,default=ROOT/"tables"/"verification.tsv")
    args=parser.parse_args()
    def load(tag):
        return pd.read_csv(args.data/(tag+".tsv"),sep="\t",float_precision="round_trip")
    cfg=load("configs")
    frames=[load(k) for k in ("modes","gamma","harm")]
    records=[]
    for key,data in snapshots(args.data/"minima.txt.gz"):
        if key in SEEDS:
            r=cfg[cfg.seed==key].iloc[0]
            records.append(check(data,r,*[t[t.seed==key] for t in frames]))
    assert set(r["seed"] for r in records)==set(SEEDS)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(records).sort_values("seed").to_csv(args.out,sep="\t",index=False,float_format="%.10g",na_rep="NA")
    print("Independent numerical checks passed.")


if __name__=="__main__":
    main()

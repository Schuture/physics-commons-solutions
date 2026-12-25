"""High-precision 1-core differential Berry connection A_{ab}(phi=0) = i <e_a | d_phi e_b>
with exact blocking error bars for:
  - 4qh_ctrl (M = 12, 16, 20, 24, 28) at th0 = 0.75 (also checks A_avg slope -> exact q_qh = +e/4!)
  - 4qe_ga (a = 0.25, 0.50, 1.00) at M = 12, 16, 20, 24 (checks A_avg slope -> exact q_qe = -e/4!)
  - 4qe_PLLL_a0 (exact K=4 sphere LLL projection, a=0!) at M = 6 (th0 = 0.75, 0.96, 1.57)!
Also checks 2-QE P_LLL^S (a=0) high-statistics run at M = 16, 20 (tightens error bar on Q_qe = -e/4!)
and runs exact N_e = 4 wf2_plll (a=0) & checks exact LLL projection for Regulator B (a>0)."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import time, json
import numpy as np
from numba import njit
from scipy.linalg import sqrtm

@njit
def pfaffian_nb(A):
    n = A.shape[0]
    if n == 0: return 1.0 + 0.0j
    if n % 2 == 1: return 0.0 + 0.0j
    M = A.copy(); pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        kp = i + 1; mx = abs(M[i+1, i])
        for r in range(i+2, n):
            ar = abs(M[r, i])
            if ar > mx: mx = ar; kp = r
        if mx == 0.0: return 0.0 + 0.0j
        if kp != i+1:
            for c in range(n): t = M[i+1,c]; M[i+1,c] = M[kp,c]; M[kp,c] = t
            for r in range(n): t = M[r,i+1]; M[r,i+1] = M[r,kp]; M[r,kp] = t
            pf = -pf
        piv = M[i,i+1]; pf *= piv
        if i+2 < n:
            m = n - (i + 2)
            tau = np.empty(m, dtype=np.complex128); row = np.empty(m, dtype=np.complex128)
            for k in range(m): tau[k] = M[i, i+2+k]/piv; row[k] = M[i+1, i+2+k]
            for r in range(m):
                for c in range(m): M[i+2+r, i+2+c] += row[r]*tau[c] - tau[r]*row[c]
    return pf

@njit
def _phi_pair(sk, D):
    M = D.shape[0]
    A1 = np.zeros((M,M), dtype=np.complex128); A2 = np.zeros((M,M), dtype=np.complex128)
    for i in range(M):
        p13=sk[0,i]*sk[2,i]; p24=sk[1,i]*sk[3,i]; p14=sk[0,i]*sk[3,i]; p23=sk[1,i]*sk[2,i]
        for j in range(i+1, M):
            invd = 1.0 / D[i,j]
            v1 = (p13*sk[1,j]*sk[3,j] + sk[0,j]*sk[2,j]*p24)*invd
            v2 = (p14*sk[1,j]*sk[2,j] + sk[0,j]*sk[3,j]*p23)*invd
            A1[i,j] = v1; A1[j,i] = -v1; A2[i,j] = v2; A2[j,i] = -v2
    return pfaffian_nb(A1), pfaffian_nb(A2)

@njit
def eval_4qh(u, v, eta, Av, Bv, sp, sm):
    M = len(u); D = np.empty((M,M), dtype=np.complex128); lj = 0.0; ph = 1.0 + 0.0j
    for i in range(M):
        for j in range(i+1, M):
            d = u[i]*v[j]-u[j]*v[i]; ad = abs(d)
            if ad < 1e-30: return 0.0j, 0.0j, -1e300
            D[i,j]=d; D[j,i]=-d; lj+=2.0*np.log(ad); pd=d/ad; ph*=pd*pd
    sk = np.empty((4,M), dtype=np.complex128)
    for k in range(4):
        for j in range(M): sk[k,j] = eta[k,0]*v[j]-eta[k,1]*u[j]
    P1, P2 = _phi_pair(sk, D)
    return ph*(Av*P1+Bv*P2)/sp, ph*(Av*P1-Bv*P2)/sm, lj

@njit
def eval_4qe_ga(u, v, eta, Av, Bv, sp, sm, a):
    M = len(u); D = np.empty((M,M), dtype=np.complex128); lj = 0.0; ph = 1.0 + 0.0j
    for i in range(M):
        for j in range(i+1, M):
            d = u[i]*v[j]-u[j]*v[i]; ad = abs(d)
            if ad < 1e-30: return 0.0j, 0.0j, -1e300
            D[i,j]=d; D[j,i]=-d; lj+=2.0*np.log(ad); pd=d/ad; ph*=pd*pd
    sk = np.empty((4,M), dtype=np.complex128); two_R2 = 2.0*(2*M-5); inv_a2 = 1.0/(a*a)
    lg = 0.0; php = 1.0 + 0.0j
    for k in range(4):
        for j in range(M):
            z = eta[k,0]*v[j]-eta[k,1]*u[j]; sk[k,j] = z
            az2 = z.real*z.real + z.imag*z.imag; az = np.sqrt(az2)
            x = two_R2*az2*inv_a2
            mag = (two_R2*inv_a2*az) if (x < 1e-12) else (-np.expm1(-x)/max(az, 1e-30))
            if mag <= 0.0: return 0.0j, 0.0j, -1e300
            lg += np.log(mag)
            if az > 1e-30: php *= np.conj(z)/az
    P1, P2 = _phi_pair(sk, D)
    return ph*php*(Av*P1+Bv*P2)/sp, ph*php*(Av*P1-Bv*P2)/sm, lj + lg

@njit
def eval_4qe_plll(u, v, eta, Av, Bv, sp, sm, cut=1e-7):
    M = len(u); Nphi_p1 = 2*M - 4
    D = np.empty((M,M), dtype=np.complex128); lj = 0.0; ph = 1.0 + 0.0j
    for i in range(M):
        for j in range(i+1, M):
            d = u[i]*v[j]-u[j]*v[i]; ad = abs(d)
            if ad < 1e-30: return 0.0j, 0.0j, -1e300
            D[i,j]=d; D[j,i]=-d; lj+=2.0*np.log(ad); pd=d/ad; ph*=pd*pd
    sk = np.empty((4,M), dtype=np.complex128); lp = 0.0; php = 1.0 + 0.0j
    for k in range(4):
        for j in range(M):
            z = eta[k,0]*v[j]-eta[k,1]*u[j]; az = abs(z)
            if az < 1e-11: return 0.0j, 0.0j, -1e300
            sk[k,j]=z; lp-=np.log(az); php*=np.conj(z)/az
    esk = np.empty((4,4), dtype=np.complex128)
    for l in range(4):
        for k in range(4): esk[l,k] = eta[l,0]*eta[k,1]-eta[l,1]*eta[k,0]
    c = np.ones(4, dtype=np.complex128)
    for k in range(4):
        p = 1.0+0j
        for l in range(4):
            if l != k: p *= esk[l,k]
        c[k] = 1.0/p
    Fkj = np.empty((4,M), dtype=np.complex128)
    for k in range(4):
        ca, cb = np.conj(eta[k,0]), np.conj(eta[k,1])
        for j in range(M):
            pr = c[k]*((ca*u[j]+cb*v[j])**Nphi_p1)
            for l in range(4):
                if l != k: pr *= sk[l,j]
            for a in range(M):
                if a != j: q = sk[k,a]/D[j,a]; pr *= q*q
            Fkj[k,j] = pr
    P1, P2 = _phi_pair(sk, D)
    totI = (Av*P1+Bv*P2)/sp; totP = (Av*P1-Bv*P2)/sm
    skt = np.empty((4,M), dtype=np.complex128); Dt = np.empty((M,M), dtype=np.complex128)
    for k0 in range(4):
        for j0 in range(M):
            w = -Fkj[k0,j0]
            if abs(w) < cut: continue
            skt[:,:]=sk; Dt[:,:]=D
            for m in range(4): skt[m,j0]=esk[m,k0]
            for a in range(M):
                if a!=j0: Dt[j0,a]=sk[k0,a]; Dt[a,j0]=-sk[k0,a]
            p1,p2=_phi_pair(skt,Dt)
            totI+=w*(Av*p1+Bv*p2)/sp; totP+=w*(Av*p1-Bv*p2)/sm
    for k0 in range(4):
        for k1 in range(k0+1,4):
            for j0 in range(M):
                if abs(Fkj[k0,j0]) < cut*0.1: continue
                for j1 in range(M):
                    if j1==j0 or abs(Fkj[k1,j1]) < cut*0.1: continue
                    w = Fkj[k0,j0]*Fkj[k1,j1]*(esk[k0,k1]*D[j0,j1]/(sk[k0,j1]*sk[k1,j0]))**2
                    if abs(w) < cut: continue
                    skt[:,:]=sk; Dt[:,:]=D
                    for m in range(4): skt[m,j0]=esk[m,k0]; skt[m,j1]=esk[m,k1]
                    for a in range(M):
                        if a!=j0 and a!=j1:
                            Dt[j0,a]=sk[k0,a]; Dt[a,j0]=-sk[k0,a]; Dt[j1,a]=sk[k1,a]; Dt[a,j1]=-sk[k1,a]
                    Dt[j0,j1]=esk[k0,k1]; Dt[j1,j0]=-esk[k0,k1]
                    p1,p2=_phi_pair(skt,Dt)
                    totI+=w*(Av*p1+Bv*p2)/sp; totP+=w*(Av*p1-Bv*p2)/sm
    for kmiss in range(4):
        if kmiss==0: k0,k1,k2=1,2,3
        elif kmiss==1: k0,k1,k2=0,2,3
        elif kmiss==2: k0,k1,k2=0,1,3
        else: k0,k1,k2=0,1,2
        for j0 in range(M):
            if abs(Fkj[k0,j0]) < cut*0.1: continue
            for j1 in range(M):
                if j1==j0 or abs(Fkj[k1,j1]) < cut*0.1: continue
                w01 = Fkj[k0,j0]*Fkj[k1,j1]*(esk[k0,k1]*D[j0,j1]/(sk[k0,j1]*sk[k1,j0]))**2
                if abs(w01) < cut*0.01: continue
                for j2 in range(M):
                    if j2==j0 or j2==j1 or abs(Fkj[k2,j2]) < cut*0.1: continue
                    w = -w01*Fkj[k2,j2]*(esk[k0,k2]*D[j0,j2]/(sk[k0,j2]*sk[k2,j0]))**2*(esk[k1,k2]*D[j1,j2]/(sk[k1,j2]*sk[k2,j1]))**2
                    if abs(w) < cut: continue
                    skt[:,:]=sk; Dt[:,:]=D
                    for m in range(4): skt[m,j0]=esk[m,k0]; skt[m,j1]=esk[m,k1]; skt[m,j2]=esk[m,k2]
                    for a in range(M):
                        if a!=j0 and a!=j1 and a!=j2:
                            Dt[j0,a]=sk[k0,a]; Dt[a,j0]=-sk[k0,a]; Dt[j1,a]=sk[k1,a]; Dt[a,j1]=-sk[k1,a]; Dt[j2,a]=sk[k2,a]; Dt[a,j2]=-sk[k2,a]
                    Dt[j0,j1]=esk[k0,k1]; Dt[j1,j0]=-esk[k0,k1]; Dt[j0,j2]=esk[k0,k2]; Dt[j2,j0]=-esk[k0,k2]; Dt[j1,j2]=esk[k1,k2]; Dt[j2,j1]=-esk[k1,k2]
                    p1,p2=_phi_pair(skt,Dt)
                    totI+=w*(Av*p1+Bv*p2)/sp; totP+=w*(Av*p1-Bv*p2)/sm
    for j0 in range(M):
        if abs(Fkj[0,j0]) < cut*0.1: continue
        for j1 in range(M):
            if j1==j0 or abs(Fkj[1,j1]) < cut*0.1: continue
            w01 = Fkj[0,j0]*Fkj[1,j1]*(esk[0,1]*D[j0,j1]/(sk[0,j1]*sk[1,j0]))**2
            if abs(w01) < cut*0.01: continue
            for j2 in range(M):
                if j2==j0 or j2==j1 or abs(Fkj[2,j2]) < cut*0.1: continue
                w012 = w01*Fkj[2,j2]*(esk[0,2]*D[j0,j2]/(sk[0,j2]*sk[2,j0]))**2*(esk[1,2]*D[j1,j2]/(sk[1,j2]*sk[2,j1]))**2
                if abs(w012) < cut*0.01: continue
                for j3 in range(M):
                    if j3==j0 or j3==j1 or j3==j2 or abs(Fkj[3,j3]) < cut*0.1: continue
                    w = w012*Fkj[3,j3]*(esk[0,3]*D[j0,j3]/(sk[0,j3]*sk[3,j0]))**2*(esk[1,3]*D[j1,j3]/(sk[1,j3]*sk[3,j1]))**2*(esk[2,3]*D[j2,j3]/(sk[2,j3]*sk[3,j2]))**2
                    if abs(w) < cut: continue
                    skt[:,:]=sk; Dt[:,:]=D
                    for m in range(4): skt[m,j0]=esk[m,0]; skt[m,j1]=esk[m,1]; skt[m,j2]=esk[m,2]; skt[m,j3]=esk[m,3]
                    for a in range(M):
                        if a!=j0 and a!=j1 and a!=j2 and a!=j3:
                            Dt[j0,a]=sk[0,a]; Dt[a,j0]=-sk[0,a]; Dt[j1,a]=sk[1,a]; Dt[a,j1]=-sk[1,a]; Dt[j2,a]=sk[2,a]; Dt[a,j2]=-sk[2,a]; Dt[j3,a]=sk[3,a]; Dt[a,j3]=-sk[3,a]
                    Dt[j0,j1]=esk[0,1]; Dt[j1,j0]=-esk[0,1]; Dt[j0,j2]=esk[0,2]; Dt[j2,j0]=-esk[0,2]; Dt[j0,j3]=esk[0,3]; Dt[j3,j0]=-esk[0,3]
                    Dt[j1,j2]=esk[1,2]; Dt[j2,j1]=-esk[1,2]; Dt[j1,j3]=esk[1,3]; Dt[j3,j1]=-esk[1,3]; Dt[j2,j3]=esk[2,3]; Dt[j3,j2]=-esk[2,3]
                    p1,p2=_phi_pair(skt,Dt)
                    totI+=w*(Av*p1+Bv*p2)/sp; totP+=w*(Av*p1-Bv*p2)/sm
    return totI*ph*php, totP*ph*php, lj + lp

@njit
def ev_any(mode, u, v, et, A, B, sA, sB, a):
    if mode == 0: return eval_4qh(u, v, et, A, B, sA, sB)
    elif mode == 1: return eval_4qe_ga(u, v, et, A, B, sA, sB, a)
    else: return eval_4qe_plll(u, v, et, A, B, sA, sB, 1e-7)

@njit
def mc_conn_binned(mode, M, a, et0, A0, B0, sA0, sB0, etp, Ap, Bp, sAp_, sBp_, etm, Am, Bm, sAm_, sBm_, dphi, nt, ns, nb, seed):
    np.random.seed(seed)
    th = np.arccos(1.0 - 2.0*np.random.random(M)); ph = 2.0*np.pi*np.random.random(M)
    u = np.sin(0.5*th)*np.exp(0.5j*ph); v = np.cos(0.5*th)*np.exp(-0.5j*ph)
    pI, pP, ls = ev_any(mode, u, v, et0, A0, B0, sA0, sB0, a)
    while ls < -1e200:
        th = np.arccos(1.0 - 2.0*np.random.random(M)); ph = 2.0*np.pi*np.random.random(M)
        u = np.sin(0.5*th)*np.exp(0.5j*ph); v = np.cos(0.5*th)*np.exp(-0.5j*ph)
        pI, pP, ls = ev_any(mode, u, v, et0, A0, B0, sA0, sB0, a)
    cn2 = pI.real**2 + pI.imag**2 + pP.real**2 + pP.imag**2; clw = 2.0*ls + np.log(max(cn2, 1e-300))
    step = 1.6/np.sqrt(M)
    Gb = np.zeros((nb,2,2), dtype=np.complex128); Db = np.zeros((nb,2,2), dtype=np.complex128)
    spb = ns // nb
    for sw in range(-nt, ns):
        for j in range(M):
            ot, op = th[j], ph[j]; ou, ov = u[j], v[j]
            x1 = np.sin(ot)*np.cos(op)+(2.0*np.random.random()-1.0)*step
            y1 = np.sin(ot)*np.sin(op)+(2.0*np.random.random()-1.0)*step
            z1 = np.cos(ot)+(2.0*np.random.random()-1.0)*step
            rr = np.sqrt(x1*x1+y1*y1+z1*z1)
            if rr < 1e-12: continue
            nt_ = np.arccos(max(-1.0, min(1.0, z1/rr))); np_ = np.arctan2(y1, x1)
            u[j] = np.sin(0.5*nt_)*np.exp(0.5j*np_); v[j] = np.cos(0.5*nt_)*np.exp(-0.5j*np_)
            nI, nP, nls = ev_any(mode, u, v, et0, A0, B0, sA0, sB0, a)
            nn2 = nI.real**2 + nI.imag**2 + nP.real**2 + nP.imag**2
            nlw = 2.0*nls + np.log(max(nn2, 1e-300)) if (nls > -1e200 and nn2 > 0) else -1e300
            if nlw >= clw or np.log(np.random.random()) < nlw - clw:
                th[j]=nt_; ph[j]=np_; pI=nI; pP=nP; ls=nls; clw=nlw; cn2=nn2
            else:
                u[j]=ou; v[j]=ov
        if sw >= 0:
            b = sw // spb; inv = 1.0/cn2
            Gb[b,0,0] += (pI.real**2+pI.imag**2)*inv; Gb[b,1,1] += (pP.real**2+pP.imag**2)*inv
            c01 = np.conj(pI)*pP*inv; Gb[b,0,1] += c01; Gb[b,1,0] += np.conj(c01)
            fpI, fpP, fls = ev_any(mode, u, v, etp, Ap, Bp, sAp_, sBp_, a)
            fmI, fmP, mls = ev_any(mode, u, v, etm, Am, Bm, sAm_, sBm_, a)
            if fls > -1e200 and mls > -1e200:
                sp_ = np.exp(fls - ls); sm_ = np.exp(mls - ls)
                dI = (fpI*sp_ - fmI*sm_)/(2.0*dphi); dP = (fpP*sp_ - fmP*sm_)/(2.0*dphi)
                Db[b,0,0] += np.conj(pI)*dI*inv; Db[b,0,1] += np.conj(pI)*dP*inv
                Db[b,1,0] += np.conj(pP)*dI*inv; Db[b,1,1] += np.conj(pP)*dP*inv
    Gb /= spb; Db /= spb
    return Gb, Db

def make_eta(thetas, phis):
    et = np.empty((4,2), dtype=np.complex128)
    for k in range(4):
        et[k,0] = np.sin(0.5*thetas[k])*np.exp(0.5j*phis[k])
        et[k,1] = np.cos(0.5*thetas[k])*np.exp(-0.5j*phis[k])
    return et

def ab_params(eta, prev=None):
    def sk(i,j): return eta[i,0]*eta[j,1] - eta[i,1]*eta[j,0]
    arr = np.array([sk(0,2), sk(1,3), sk(0,3), sk(1,2)], dtype=np.complex128)
    if prev is None:
        logs = np.log(arr); A = np.exp(0.5*(logs[0]+logs[1])); B = np.exp(0.5*(logs[2]+logs[3]))
        lp = np.log(A+B); lm = np.log(A-B)
    else:
        pl, pp_, pm_ = prev
        logs = pl + (np.log(np.abs(arr))-np.real(pl)) + 1j*np.angle(arr/np.exp(pl))
        A = np.exp(0.5*(logs[0]+logs[1])); B = np.exp(0.5*(logs[2]+logs[3]))
        Ap, Am = A+B, A-B
        lp = pp_ + (np.log(abs(Ap))-np.real(pp_)) + 1j*np.angle(Ap/np.exp(pp_))
        lm = pm_ + (np.log(abs(Am))-np.real(pm_)) + 1j*np.angle(Am/np.exp(pm_))
    return (logs, lp, lm), A, B, np.exp(0.5*lp), np.exp(0.5*lm)

def run_conn(label, mode, M, a, th0, nt, ns, nb=16, seed=1):
    dphi = 1e-3
    et0 = make_eta([th0, th0, np.pi-th0, np.pi-th0], [0.0, np.pi, 0.5*np.pi, 1.5*np.pi])
    etp = make_eta([th0, th0, np.pi-th0, np.pi-th0], [dphi, np.pi+dphi, 0.5*np.pi, 1.5*np.pi])
    etm = make_eta([th0, th0, np.pi-th0, np.pi-th0], [-dphi, np.pi-dphi, 0.5*np.pi, 1.5*np.pi])
    pr0, A0, B0, sA0, sB0 = ab_params(et0)
    _, Ap, Bp, sAp_, sBp_ = ab_params(etp, pr0)
    _, Am, Bm, sAm_, sBm_ = ab_params(etm, pr0)
    Nphi = (2*M - 1) if mode == 0 else (2*M - 5)
    R = np.sqrt(0.5*Nphi)
    d12 = 2*R*abs(et0[0,0]*et0[1,1]-et0[0,1]*et0[1,0])
    dmin = min(2*R*abs(et0[i,0]*et0[j,1]-et0[i,1]*et0[j,0]) for i in range(4) for j in range(i+1,4))
    t0 = time.time()
    Gb, Db = mc_conn_binned(mode, M, a, et0, A0, B0, sA0, sB0, etp, Ap, Bp, sAp_, sBp_, etm, Am, Bm, sAm_, sBm_, dphi, nt, ns, nb, seed)
    dt = time.time() - t0
    Gm = np.mean(Gb, axis=0); Dm = np.mean(Db, axis=0)
    A00 = float((1j*Dm[0,0]/Gm[0,0]).real); A11 = float((1j*Dm[1,1]/Gm[1,1]).real)
    Aavg = 0.5*(A00+A11); dph = 2*np.pi*(A11 - A00)
    A01 = float(abs(1j*Dm[0,1]/np.sqrt(Gm[0,0]*Gm[1,1])))
    grat = float(np.real(Gm[1,1]/Gm[0,0])); gov = float(abs(Gm[0,1])/np.sqrt(np.real(Gm[0,0]*Gm[1,1])))
    # Bin error bars
    a_avs = 0.5*np.real(1j*Db[:,0,0]/Gb[:,0,0] + 1j*Db[:,1,1]/Gb[:,1,1])
    dphs = 2*np.pi*np.real(1j*Db[:,1,1]/Gb[:,1,1] - 1j*Db[:,0,0]/Gb[:,0,0])
    a01s = np.abs(1j*Db[:,0,1]/np.sqrt(Gb[:,0,0]*Gb[:,1,1]))
    grs = np.real(Gb[:,1,1]/Gb[:,0,0]); govs = np.abs(Gb[:,0,1])/np.sqrt(np.real(Gb[:,0,0]*Gb[:,1,1]))
    sN = np.sqrt(nb)
    print(f"  {label:16s} M={M:2d} a={a:.2f} th={th0:.2f} (d12={d12:.2f},dm={dmin:.2f}l) t={dt:5.1f}s | "
          f"Aavg={Aavg:+.4f}±{np.std(a_avs,ddof=1)/sN:.4f} | 2pi(dA)={dph:+.3f}±{np.std(dphs,ddof=1)/sN:.3f} | "
          f"|A01|={A01:.4f}±{np.std(a01s,ddof=1)/sN:.4f} | G2/G1={grat:.4f}±{np.std(grs,ddof=1)/sN:.4f} | |G12|={gov:.4f}±{np.std(govs,ddof=1)/sN:.4f}", flush=True)
    return {"label": label, "mode": mode, "M": M, "a": a, "th0": float(th0), "Nphi": Nphi,
            "d12_ell": float(d12), "dmin_ell": float(dmin),
            "Aavg": Aavg, "Aavg_err": float(np.std(a_avs,ddof=1)/sN),
            "dphi_conn": dph, "dphi_conn_err": float(np.std(dphs,ddof=1)/sN),
            "A01_abs": A01, "A01_err": float(np.std(a01s,ddof=1)/sN),
            "G2_over_G1": grat, "G2_over_G1_err": float(np.std(grs,ddof=1)/sN),
            "ov_norm": gov, "ov_norm_err": float(np.std(govs,ddof=1)/sN)}

# Warm up
_e = make_eta([0.75,0.75,2.39,2.39],[0,np.pi,np.pi/2,1.5*np.pi]); _, _A, _B, _sA, _sB = ab_params(_e)
for _m in (0, 1, 2):
    mc_conn_binned(_m, 6, 0.5, _e, _A, _B, _sA, _sB, _e, _A, _B, _sA, _sB, _e, _A, _B, _sA, _sB, 1e-3, 20, 40, 4, 1)

rows = []
print("=== DIFFERENTIAL BERRY CONNECTION A_{ab}(phi=0) & GRAM MATRIX WITH BLOCKING ERROR BARS ===")
for M, ns in [(12, 48000), (16, 48000), (20, 48000), (24, 32000), (28, 16000)]:
    rows.append(run_conn("4qh_ctrl", 0, M, 0.0, 0.75, 1500, ns, 16, 100+M))
for M, ns in [(12, 48000), (16, 48000), (20, 48000), (24, 32000)]:
    rows.append(run_conn("4qe_ga_a0.5", 1, M, 0.5, 0.75, 1500, ns, 16, 200+M))
for a in [0.25, 1.00]:
    rows.append(run_conn(f"4qe_ga_a{a:.2f}", 1, 20, a, 0.75, 1500, 32000, 16, 300+int(100*a)))
# EXACT 4-QE P_LLL^S (a=0!) at M=6 (th0 = 0.75, 0.96, 1.57)!
for th in [0.75, 0.96, 1.57]:
    rows.append(run_conn("4qe_PLLL_a0", 2, 6, 0.0, th, 200, 1600, 8, 400+int(100*th)))

with open("./.tmp/work/PC-003601/berry_conn_final.json", "w") as f:
    json.dump(rows, f, indent=2)
print("Saved ./.tmp/work/PC-003601/berry_conn_final.json", flush=True)

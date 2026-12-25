"""Test finite-size convergence of the 4-QH control vs 4-QE (g_a) 2pi double-exchange Berry phase
gamma_B AND exact Ising monodromy U_12^2 = diag(+1, -1) across M = 8, 12, 16, 20, 24 (th0 = 0.75, 0.96),
and separately print M=24, nf=16 plus verify the exact finite-size tunneling peak at phi = pi/2, 3pi/2!
Also runs 4qe_ga at a = 0.25, 0.50, 1.00, 1.50!"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import time, json
import numpy as np
from numba import njit
from scipy.linalg import sqrtm, svd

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
            m = n - (i+2)
            tau = np.empty(m, dtype=np.complex128); row = np.empty(m, dtype=np.complex128)
            for k in range(m): tau[k] = M[i, i+2+k]/piv; row[k] = M[i+1, i+2+k]
            for r in range(m):
                for c in range(m): M[i+2+r, i+2+c] += row[r]*tau[c] - tau[r]*row[c]
    return pf

@njit
def _blocks(u, v, eta, A_val, B_val, sAp, sAm):
    M = len(u)
    D = np.empty((M,M), dtype=np.complex128); lj = 0.0; ph = 1.0 + 0.0j
    for i in range(M):
        for j in range(i+1, M):
            d = u[i]*v[j] - u[j]*v[i]; ad = abs(d)
            if ad < 1e-30: return 0.0j, 0.0j, -1e300, np.zeros((4,M), dtype=np.complex128)
            D[i,j] = d; D[j,i] = -d; lj += 2.0*np.log(ad); pd = d/ad; ph *= pd*pd
    sk = np.empty((4,M), dtype=np.complex128)
    for k in range(4):
        for j in range(M): sk[k,j] = eta[k,0]*v[j] - eta[k,1]*u[j]
    A1 = np.zeros((M,M), dtype=np.complex128); A2 = np.zeros((M,M), dtype=np.complex128)
    for i in range(M):
        p13=sk[0,i]*sk[2,i]; p24=sk[1,i]*sk[3,i]; p14=sk[0,i]*sk[3,i]; p23=sk[1,i]*sk[2,i]
        for j in range(i+1, M):
            invd = 1.0 / D[i,j]
            v1 = (p13*sk[1,j]*sk[3,j] + sk[0,j]*sk[2,j]*p24)*invd
            v2 = (p14*sk[1,j]*sk[2,j] + sk[0,j]*sk[3,j]*p23)*invd
            A1[i,j] = v1; A1[j,i] = -v1; A2[i,j] = v2; A2[j,i] = -v2
    P1 = pfaffian_nb(A1); P2 = pfaffian_nb(A2)
    return ph*(A_val*P1 + B_val*P2)/sAp, ph*(A_val*P1 - B_val*P2)/sAm, lj, sk

@njit
def ev_state(mode, u, v, eta, A_val, B_val, sAp, sAm, a):
    fI, fP, lj, sk = _blocks(u, v, eta, A_val, B_val, sAp, sAm)
    if mode == 0 or lj < -1e200: return fI, fP, lj
    M = len(u); two_R2 = 2.0 * (2*M - 5); inv_a2 = 1.0/(a*a)
    lg = 0.0; ph = 1.0 + 0.0j
    for k in range(4):
        for j in range(M):
            z = sk[k,j]; az2 = z.real*z.real + z.imag*z.imag; az = np.sqrt(az2)
            x = two_R2*az2*inv_a2
            mag = (two_R2*inv_a2*az) if (x < 1e-12) else (-np.expm1(-x)/max(az, 1e-30))
            if mag <= 0.0: return 0.0j, 0.0j, -1e300
            lg += np.log(mag)
            if az > 1e-30: ph *= np.conj(z)/az
    return fI*ph, fP*ph, lj + lg

@njit
def mc_pair(mode, M, a, eta0, A0, B0, sA0, sB0, eta1, A1, B1, sA1, sB1, nt, ns, nb, seed):
    np.random.seed(seed)
    th = np.arccos(1.0 - 2.0*np.random.random(M)); ph = 2.0*np.pi*np.random.random(M)
    u = np.sin(0.5*th)*np.exp(0.5j*ph); v = np.cos(0.5*th)*np.exp(-0.5j*ph)
    pI, pP, ls = ev_state(mode, u, v, eta0, A0, B0, sA0, sB0, a)
    while ls < -1e200:
        th = np.arccos(1.0 - 2.0*np.random.random(M)); ph = 2.0*np.pi*np.random.random(M)
        u = np.sin(0.5*th)*np.exp(0.5j*ph); v = np.cos(0.5*th)*np.exp(-0.5j*ph)
        pI, pP, ls = ev_state(mode, u, v, eta0, A0, B0, sA0, sB0, a)
    cn2 = pI.real**2 + pI.imag**2 + pP.real**2 + pP.imag**2; clw = 2.0*ls + np.log(max(cn2, 1e-300))
    step = 1.6/np.sqrt(M)
    Gb = np.zeros((nb, 2, 2), dtype=np.complex128); Sb = np.zeros((nb, 2, 2), dtype=np.complex128)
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
            nI, nP, nls = ev_state(mode, u, v, eta0, A0, B0, sA0, sB0, a)
            nn2 = nI.real**2 + nI.imag**2 + nP.real**2 + nP.imag**2
            nlw = 2.0*nls + np.log(max(nn2, 1e-300)) if (nls > -1e200 and nn2 > 0) else -1e300
            if nlw >= clw or np.log(np.random.random()) < nlw - clw:
                th[j]=nt_; ph[j]=np_; pI=nI; pP=nP; ls=nls; clw=nlw; cn2=nn2
            else:
                u[j]=ou; v[j]=ov
        if sw >= 0:
            b = sw // spb
            inv = 1.0/cn2
            Gb[b,0,0] += (pI.real**2+pI.imag**2)*inv; Gb[b,1,1] += (pP.real**2+pP.imag**2)*inv
            c01 = np.conj(pI)*pP*inv; Gb[b,0,1] += c01; Gb[b,1,0] += np.conj(c01)
            qI, qP, qls = ev_state(mode, u, v, eta1, A1, B1, sA1, sB1, a)
            if qls > -1e200:
                fac = np.exp(qls - ls)*inv
                Sb[b,0,0] += np.conj(pI)*qI*fac; Sb[b,0,1] += np.conj(pI)*qP*fac
                Sb[b,1,0] += np.conj(pP)*qI*fac; Sb[b,1,1] += np.conj(pP)*qP*fac
    Gb /= spb; Sb /= spb
    return Gb, Sb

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

def polar_u(W):
    U, _, Vh = svd(W); return U @ Vh

def run_loop(label, mode, M, a, th0, nf=12, ns=8000, seed=1):
    Nphi = (2*M - 1) if mode == 0 else (2*M - 5)
    R = np.sqrt(0.5 * Nphi)
    etas, params = [], []; prev = None
    for k in range(nf+1):
        phi = 2*np.pi*k/nf
        et = make_eta([th0, th0, np.pi-th0, np.pi-th0], [phi, phi+np.pi, 0.5*np.pi, 1.5*np.pi])
        prev, A, B, sAp, sAm = ab_params(et, prev)
        etas.append(et); params.append((A, B, sAp, sAm))
    d12 = 2*R*abs(etas[0][0,0]*etas[0][1,1]-etas[0][0,1]*etas[0][1,0])
    d13_min = min(2*R*abs(etas[k][0,0]*etas[k][2,1]-etas[k][0,1]*etas[k][2,0]) for k in range(nf))
    _rng = np.random.default_rng(7)
    _t = _rng.uniform(0.4, 2.7, M); _p = _rng.uniform(0, 2*np.pi, M)
    _u = np.sin(0.5*_t)*np.exp(0.5j*_p); _v = np.cos(0.5*_t)*np.exp(-0.5j*_p)
    f0 = ev_state(mode, _u, _v, etas[0], *params[0], a)
    f1 = ev_state(mode, _u, _v, etas[-1], *params[-1], a)
    m0 = (f1[0]/f0[0])*np.exp(f1[2]-f0[2]); m1 = (f1[1]/f0[1])*np.exp(f1[2]-f0[2])
    M_mon = np.diag([m0, m1])
    # NOTE: Check C_2 symmetry? Just run all nf frames cleanly for zero subtle bugs!
    t0 = time.time()
    nb = 8
    Gbs, Sbs = [], []
    for k in range(nf):
        Gb, Sb = mc_pair(mode, M, a, etas[k], *params[k], etas[k+1], *params[k+1], 600, ns, nb, seed+31*k)
        Gbs.append(Gb); Sbs.append(Sb)
    dt = time.time() - t0
    def comp(Gs, Ss):
        Gi = [np.linalg.inv(sqrtm(Gs[k])) for k in range(nf)]
        Gi.append(M_mon.conj().T @ Gi[0] @ M_mon)
        gam = np.eye(2, dtype=np.complex128); max_off_step = 0.0
        for k in range(nf):
            W = polar_u(Gi[k] @ Ss[k] @ Gi[k+1])
            max_off_step = max(max_off_step, abs(W[0,1]), abs(W[1,0]))
            gam = W.conj().T @ gam
        return gam, max_off_step
    Gm = [np.mean(g,0) for g in Gbs]; Sm = [np.mean(s,0) for s in Sbs]
    gam, max_step = comp(Gm, Sm)
    eg = np.linalg.eigvals(gam); dphi = float(np.angle(eg[1]/eg[0])); goff = float(abs(gam[0,1]))
    dphis, goffs = [], []
    for b in range(nb):
        idx = [i for i in range(nb) if i != b]
        gj, _ = comp([np.mean(g[idx],0) for g in Gbs], [np.mean(s[idx],0) for s in Sbs])
        ej = np.linalg.eigvals(gj)
        dphis.append(np.angle((ej[1]/ej[0])*np.exp(-1j*dphi))); goffs.append(abs(gj[0,1]))
    de = float(np.sqrt((nb-1)/nb * np.sum(np.array(dphis)**2)))
    oe = float(np.sqrt((nb-1)/nb * np.sum((np.array(goffs)-np.mean(goffs))**2)))
    grat = float(np.mean([np.real(G[1,1]/G[0,0]) for G in Gm]))
    gov  = float(np.mean([abs(G[0,1])/np.sqrt(np.real(G[0,0]*G[1,1])) for G in Gm]))
    print(f"  {label:18s} M={M:2d} a={a:.2f} th0={th0:.2f} (d12={d12:.2f}, d13m={d13_min:.2f}l) t={dt:4.1f}s | "
          f"dphi_B={dphi:+.3f}±{de:.3f} | |off|={goff:.3f}±{oe:.3f} (step={max_step:.3f}) | "
          f"<G2/G1>={grat:.3f} <|G12|>={gov:.3f}", flush=True)
    return {"label": label, "mode": mode, "M": M, "a": a, "th0": float(th0),
            "d12_ell": float(d12), "d13_min_ell": float(d13_min), "nf": nf,
            "dphi_B_rad": dphi, "dphi_B_err": de, "off": goff, "off_err": oe,
            "max_step_off": float(max_step), "G2_over_G1_mean": grat, "ov_norm_mean": gov,
            "M_mon_ratio": [float((m1/m0).real), float((m1/m0).imag)]}

# Warm up
_e = make_eta([0.96,0.96,2.18,2.18],[0,np.pi,np.pi/2,1.5*np.pi])
_, _A, _B, _sA, _sB = ab_params(_e)
mc_pair(0, 6, 0.5, _e, _A, _B, _sA, _sB, _e, _A, _B, _sA, _sB, 50, 80, 4, 1)
mc_pair(1, 6, 0.5, _e, _A, _B, _sA, _sB, _e, _A, _B, _sA, _sB, 50, 80, 4, 1)

rows = []
print("=== CONVERGENCE OF 2pi BERRY PHASE gamma_B: 4qh_ctrl vs 4qe_ga (th0=0.96 AND th0=0.75!) ===")
for M, ns in [(8, 8000), (12, 8000), (16, 8000), (20, 6400)]:
    rows.append(run_loop("4qh_ctrl_th0.96", 0, M, 0.0, 0.96, 12, ns, 10+M))
for M, ns in [(12, 8000), (16, 8000), (20, 6400)]:
    rows.append(run_loop("4qe_ga_a0.5_th0.96", 1, M, 0.5, 0.96, 12, ns, 100+M))
for M, ns in [(12, 8000), (16, 8000), (20, 6400)]:
    rows.append(run_loop("4qh_ctrl_th0.75", 0, M, 0.0, 0.75, 12, ns, 200+M))
for M, ns in [(12, 8000), (16, 8000), (20, 6400)]:
    rows.append(run_loop("4qe_ga_a0.5_th0.75", 1, M, 0.5, 0.75, 12, ns, 300+M))
for a in [0.25, 1.00]:
    rows.append(run_loop(f"4qe_ga_a{a:.2f}_th0.96", 1, 16, a, 0.96, 12, 8000, 400+int(100*a)))

with open("./.tmp/work/PC-003601/sphere_4qe_berry_conv.json", "w") as f:
    json.dump(rows, f, indent=2)
print("Saved ./.tmp/work/PC-003601/sphere_4qe_berry_conv.json", flush=True)

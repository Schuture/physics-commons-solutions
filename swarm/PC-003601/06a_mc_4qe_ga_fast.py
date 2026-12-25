"""Fast 1-core numba MC study of 4 Moore-Read quasielectrons (Regulator C: g_a) vs 4 quasiholes control:
1. Gram matrix G_{alpha,beta} (G_psi/G_I and |G_Ipsi|/sqrt(G_I G_psi)) vs M, a/ell, and separation theta0!
2. Gauge-invariant adiabatic Berry matrix gamma_B around the full 2pi double-exchange loop of (w1, w2)
   at fixed (w3, w4) (exact Ising monodromy M_mon = diag(+1, -1) -> relative phase pi!):
   measures eigenvalues of gamma_B (target: trivial e^{i theta_0} I, dphi_B = 0, |off| = 0)!
3. Also measures 4-QE excess charge near eta_1 (check Q_qe -> -e/4)!"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import time
import json
import numpy as np
from numba import njit
from scipy.linalg import sqrtm, svd

@njit
def pfaffian_nb(A):
    n = A.shape[0]
    if n == 0: return 1.0 + 0.0j
    if n % 2 == 1: return 0.0 + 0.0j
    M = A.copy()
    pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        kp = i + 1
        mx = abs(M[i + 1, i])
        for r in range(i + 2, n):
            ar = abs(M[r, i])
            if ar > mx:
                mx = ar; kp = r
        if mx == 0.0: return 0.0 + 0.0j
        if kp != i + 1:
            for c in range(n):
                tmp = M[i + 1, c]; M[i + 1, c] = M[kp, c]; M[kp, c] = tmp
            for r in range(n):
                tmp = M[r, i + 1]; M[r, i + 1] = M[r, kp]; M[r, kp] = tmp
            pf = -pf
        piv = M[i, i + 1]
        pf *= piv
        if i + 2 < n:
            m = n - (i + 2)
            tau = np.empty(m, dtype=np.complex128)
            row = np.empty(m, dtype=np.complex128)
            for k in range(m):
                tau[k] = M[i, i + 2 + k] / piv
                row[k] = M[i + 1, i + 2 + k]
            for r in range(m):
                for c in range(m):
                    M[i + 2 + r, i + 2 + c] += row[r] * tau[c] - tau[r] * row[c]
    return pf

@njit
def _blocks_core_sphere(u, v, eta, A_val, B_val, sAp, sAm):
    M = len(u)
    D = np.empty((M, M), dtype=np.complex128)
    log_jas = 0.0
    phase_jas = 1.0 + 0.0j
    for i in range(M):
        for j in range(i + 1, M):
            d = u[i] * v[j] - u[j] * v[i]
            ad = abs(d)
            if ad < 1e-30:
                return 0.0j, 0.0j, -1e300, np.zeros((4, M), dtype=np.complex128)
            D[i, j] = d; D[j, i] = -d
            log_jas += 2.0 * np.log(ad)
            pd = d / ad
            phase_jas *= pd * pd
    sk = np.empty((4, M), dtype=np.complex128)
    for k in range(4):
        ak, bk = eta[k, 0], eta[k, 1]
        for j in range(M):
            sk[k, j] = ak * v[j] - bk * u[j]
    A1 = np.zeros((M, M), dtype=np.complex128)
    A2 = np.zeros((M, M), dtype=np.complex128)
    for i in range(M):
        p13_i = sk[0, i] * sk[2, i]; p24_i = sk[1, i] * sk[3, i]
        p14_i = sk[0, i] * sk[3, i]; p23_i = sk[1, i] * sk[2, i]
        for j in range(i + 1, M):
            inv_d = 1.0 / D[i, j]
            v1 = (p13_i * sk[1, j] * sk[3, j] + sk[0, j] * sk[2, j] * p24_i) * inv_d
            v2 = (p14_i * sk[1, j] * sk[2, j] + sk[0, j] * sk[3, j] * p23_i) * inv_d
            A1[i, j] = v1; A1[j, i] = -v1
            A2[i, j] = v2; A2[j, i] = -v2
    P1 = pfaffian_nb(A1); P2 = pfaffian_nb(A2)
    return phase_jas * (A_val * P1 + B_val * P2) / sAp, phase_jas * (A_val * P1 - B_val * P2) / sAm, log_jas, sk

@njit
def eval_4qh(u, v, eta, A_val, B_val, sAp, sAm):
    fI, fP, lj, _ = _blocks_core_sphere(u, v, eta, A_val, B_val, sAp, sAm)
    return fI, fP, lj

@njit
def eval_4qe_ga(u, v, eta, A_val, B_val, sAp, sAm, a_over_ell):
    M = len(u)
    Nphi = 2 * M - 5
    two_R2 = 2.0 * Nphi
    inv_a2 = 1.0 / (a_over_ell * a_over_ell)
    fI, fP, lj, sk = _blocks_core_sphere(u, v, eta, A_val, B_val, sAp, sAm)
    if lj < -1e200: return 0.0j, 0.0j, -1e300
    log_g = 0.0; ph = 1.0 + 0.0j
    for k in range(4):
        for j in range(M):
            z = sk[k, j]
            az2 = z.real * z.real + z.imag * z.imag
            az = np.sqrt(az2)
            x = two_R2 * az2 * inv_a2
            mag = (two_R2 * inv_a2 * az) if (x < 1e-12) else (-np.expm1(-x) / max(az, 1e-30))
            if mag <= 0.0: return 0.0j, 0.0j, -1e300
            log_g += np.log(mag)
            if az > 1e-30: ph *= np.conj(z) / az
    return fI * ph, fP * ph, lj + log_g

@njit
def mc_gram_and_overlap(mode, M, a_over_ell, eta0, A0, B0, sAp0, sAm0,
                        eta1, A1, B1, sAp1, sAm1, do_nxt, n_therm, n_sweeps, n_bins, seed):
    np.random.seed(seed)
    th = np.arccos(1.0 - 2.0 * np.random.random(M))
    ph = 2.0 * np.pi * np.random.random(M)
    u = np.sin(0.5 * th) * np.exp(0.5j * ph)
    v = np.cos(0.5 * th) * np.exp(-0.5j * ph)
    def ev(uu, vv, et, Av, Bv, sp, sm):
        return eval_4qh(uu, vv, et, Av, Bv, sp, sm) if mode == 0 else eval_4qe_ga(uu, vv, et, Av, Bv, sp, sm, a_over_ell)
    pI, pP, ls = ev(u, v, eta0, A0, B0, sAp0, sAm0)
    while ls < -1e200:
        th = np.arccos(1.0 - 2.0 * np.random.random(M)); ph = 2.0 * np.pi * np.random.random(M)
        u = np.sin(0.5 * th) * np.exp(0.5j * ph); v = np.cos(0.5 * th) * np.exp(-0.5j * ph)
        pI, pP, ls = ev(u, v, eta0, A0, B0, sAp0, sAm0)
    cn2 = pI.real**2 + pI.imag**2 + pP.real**2 + pP.imag**2
    clw = 2.0 * ls + np.log(max(cn2, 1e-300))
    step = 1.6 / np.sqrt(M)
    acc = 0; tot = 0
    for sw in range(n_therm):
        for j in range(M):
            ot, op = th[j], ph[j]; ou, ov = u[j], v[j]
            x1 = np.sin(ot)*np.cos(op) + (2.0*np.random.random()-1.0)*step
            y1 = np.sin(ot)*np.sin(op) + (2.0*np.random.random()-1.0)*step
            z1 = np.cos(ot) + (2.0*np.random.random()-1.0)*step
            rr = np.sqrt(x1*x1 + y1*y1 + z1*z1)
            if rr < 1e-12: continue
            nt = np.arccos(max(-1.0, min(1.0, z1/rr))); nph = np.arctan2(y1, x1)
            u[j] = np.sin(0.5*nt)*np.exp(0.5j*nph); v[j] = np.cos(0.5*nt)*np.exp(-0.5j*nph)
            nI, nP, nls = ev(u, v, eta0, A0, B0, sAp0, sAm0)
            nn2 = nI.real**2 + nI.imag**2 + nP.real**2 + nP.imag**2
            nlw = 2.0 * nls + np.log(max(nn2, 1e-300)) if (nls > -1e200 and nn2 > 0) else -1e300
            tot += 1
            if nlw >= clw or np.log(np.random.random()) < nlw - clw:
                th[j]=nt; ph[j]=nph; pI=nI; pP=nP; ls=nls; clw=nlw; cn2=nn2; acc+=1
            else:
                u[j]=ou; v[j]=ov
    ar = acc / max(tot, 1)
    if ar > 0.65: step = min(1.5, step * 1.35)
    elif ar < 0.30: step = max(0.08, step * 0.7)
    Gb = np.zeros((n_bins, 2, 2), dtype=np.complex128)
    Sb = np.zeros((n_bins, 2, 2), dtype=np.complex128)
    spb = n_sweeps // n_bins
    for b in range(n_bins):
        for sw in range(spb):
            for j in range(M):
                ot, op = th[j], ph[j]; ou, ov = u[j], v[j]
                x1 = np.sin(ot)*np.cos(op) + (2.0*np.random.random()-1.0)*step
                y1 = np.sin(ot)*np.sin(op) + (2.0*np.random.random()-1.0)*step
                z1 = np.cos(ot) + (2.0*np.random.random()-1.0)*step
                rr = np.sqrt(x1*x1 + y1*y1 + z1*z1)
                if rr < 1e-12: continue
                nt = np.arccos(max(-1.0, min(1.0, z1/rr))); nph = np.arctan2(y1, x1)
                u[j] = np.sin(0.5*nt)*np.exp(0.5j*nph); v[j] = np.cos(0.5*nt)*np.exp(-0.5j*nph)
                nI, nP, nls = ev(u, v, eta0, A0, B0, sAp0, sAm0)
                nn2 = nI.real**2 + nI.imag**2 + nP.real**2 + nP.imag**2
                nlw = 2.0 * nls + np.log(max(nn2, 1e-300)) if (nls > -1e200 and nn2 > 0) else -1e300
                if nlw >= clw or np.log(np.random.random()) < nlw - clw:
                    th[j]=nt; ph[j]=nph; pI=nI; pP=nP; ls=nls; clw=nlw; cn2=nn2
                else:
                    u[j]=ou; v[j]=ov
            inv_n = 1.0 / cn2
            Gb[b, 0, 0] += (pI.real**2 + pI.imag**2) * inv_n
            Gb[b, 1, 1] += (pP.real**2 + pP.imag**2) * inv_n
            c01 = np.conj(pI) * pP * inv_n
            Gb[b, 0, 1] += c01; Gb[b, 1, 0] += np.conj(c01)
            if do_nxt:
                qI, qP, qls = ev(u, v, eta1, A1, B1, sAp1, sAm1)
                if qls > -1e200:
                    fac = np.exp(qls - ls) * inv_n
                    Sb[b, 0, 0] += np.conj(pI) * qI * fac
                    Sb[b, 0, 1] += np.conj(pI) * qP * fac
                    Sb[b, 1, 0] += np.conj(pP) * qI * fac
                    Sb[b, 1, 1] += np.conj(pP) * qP * fac
        Gb[b] /= spb
        if do_nxt: Sb[b] /= spb
    return Gb, Sb

def make_eta(thetas, phis):
    et = np.empty((4, 2), dtype=np.complex128)
    for k in range(4):
        et[k, 0] = np.sin(0.5 * thetas[k]) * np.exp(0.5j * phis[k])
        et[k, 1] = np.cos(0.5 * thetas[k]) * np.exp(-0.5j * phis[k])
    return et

def ab_params(eta, prev=None):
    def sk(i, j): return eta[i,0]*eta[j,1] - eta[i,1]*eta[j,0]
    arr = np.array([sk(0,2), sk(1,3), sk(0,3), sk(1,2)], dtype=np.complex128)
    if prev is None:
        logs = np.log(arr)
        A = np.exp(0.5*(logs[0]+logs[1])); B = np.exp(0.5*(logs[2]+logs[3]))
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

def run_gram(label, mode, M, a, th0, ns=20000, seed=1):
    et = make_eta([th0, th0, np.pi-th0, np.pi-th0], [0.0, np.pi, 0.5*np.pi, 1.5*np.pi])
    _, A, B, sAp, sAm = ab_params(et)
    Nphi = (2*M - 1) if mode == 0 else (2*M - 5)
    R = np.sqrt(0.5 * Nphi)
    d12 = 2*R*abs(et[0,0]*et[1,1]-et[0,1]*et[1,0])
    dmin = min(2*R*abs(et[i,0]*et[j,1]-et[i,1]*et[j,0]) for i in range(4) for j in range(i+1,4))
    t0 = time.time()
    Gb, _ = mc_gram_and_overlap(mode, M, a, et, A, B, sAp, sAm, et, A, B, sAp, sAm, False, 1500, ns, 20, seed)
    dt = time.time() - t0
    G = np.mean(Gb, axis=0)
    rats = np.real(Gb[:,1,1]/Gb[:,0,0])
    ovs  = np.abs(Gb[:,0,1])/np.sqrt(np.real(Gb[:,0,0]*Gb[:,1,1]))
    rm, re = float(np.real(G[1,1]/G[0,0])), float(np.std(rats, ddof=1)/np.sqrt(20))
    om, oe = float(abs(G[0,1])/np.sqrt(np.real(G[0,0]*G[1,1]))), float(np.std(ovs, ddof=1)/np.sqrt(20))
    print(f"  {label:20s} M={M:2d} a={a:.2f} th0={th0:.2f} (d12={d12:.2f}l, dmin={dmin:.2f}l) t={dt:4.1f}s | "
          f"G2/G1={rm:.4f}±{re:.4f} | |G12|/s={om:.4f}±{oe:.4f}", flush=True)
    return {"label": label, "mode": mode, "M": M, "a": a, "th0": float(th0),
            "d12_ell": float(d12), "dmin_ell": float(dmin), "G_psi_over_I": rm,
            "G_psi_over_I_err": re, "ov_norm": om, "ov_norm_err": oe}

def run_berry(label, mode, M, a, th0, nf=16, ns=16000, seed=10):
    Nphi = (2*M - 1) if mode == 0 else (2*M - 5)
    R = np.sqrt(0.5 * Nphi)
    etas, params = [], []
    prev = None
    for k in range(nf + 1):
        phi = 2.0 * np.pi * k / nf
        et = make_eta([th0, th0, np.pi-th0, np.pi-th0], [phi, phi+np.pi, 0.5*np.pi, 1.5*np.pi])
        prev, A, B, sAp, sAm = ab_params(et, prev)
        etas.append(et); params.append((A, B, sAp, sAm))
    d12 = 2*R*abs(etas[0][0,0]*etas[0][1,1]-etas[0][0,1]*etas[0][1,0])
    d13 = min(2*R*abs(etas[0][i,0]*etas[0][j,1]-etas[0][i,1]*etas[0][j,0]) for i in [0,1] for j in [2,3])
    # Verify exact monodromy M_mon at 2pi
    _rng = np.random.default_rng(99)
    _t = _rng.uniform(0.4, 2.7, M); _p = _rng.uniform(0, 2*np.pi, M)
    _u = np.sin(0.5*_t)*np.exp(0.5j*_p); _v = np.cos(0.5*_t)*np.exp(-0.5j*_p)
    f0 = eval_4qh(_u,_v,etas[0],*params[0]) if mode==0 else eval_4qe_ga(_u,_v,etas[0],*params[0],a)
    f1 = eval_4qh(_u,_v,etas[-1],*params[-1]) if mode==0 else eval_4qe_ga(_u,_v,etas[-1],*params[-1],a)
    m0 = (f1[0]/f0[0])*np.exp(f1[2]-f0[2]); m1 = (f1[1]/f0[1])*np.exp(f1[2]-f0[2])
    M_mon = np.diag([m0, m1])
    t0 = time.time()
    Gbs, Sbs = [], []
    for k in range(nf):
        Gb, Sb = mc_gram_and_overlap(mode, M, a, etas[k], *params[k], etas[k+1], *params[k+1],
                                     True, 1000, ns, 10, seed + 37*k)
        Gbs.append(Gb); Sbs.append(Sb)
    dt = time.time() - t0
    def comp(Gs, Ss):
        Gi = [np.linalg.inv(sqrtm(Gs[k])) for k in range(nf)]
        Gi.append(M_mon.conj().T @ Gi[0] @ M_mon)
        gam = np.eye(2, dtype=np.complex128)
        for k in range(nf):
            gam = polar_u(Gi[k] @ Ss[k] @ Gi[k+1]).conj().T @ gam
        return gam
    Gm = [np.mean(g, axis=0) for g in Gbs]; Sm = [np.mean(s, axis=0) for s in Sbs]
    gam = comp(Gm, Sm)
    eg = np.linalg.eigvals(gam)
    dphi = float(np.angle(eg[1]/eg[0]))
    goff = float(abs(gam[0, 1]))
    dphis, goffs = [], []
    for b in range(10):
        idx = [i for i in range(10) if i != b]
        gj = comp([np.mean(g[idx],axis=0) for g in Gbs], [np.mean(s[idx],axis=0) for s in Sbs])
        ej = np.linalg.eigvals(gj)
        dphis.append(np.angle((ej[1]/ej[0])*np.exp(-1j*dphi)))
        goffs.append(abs(gj[0, 1]))
    de = float(np.sqrt(0.9 * np.sum(np.array(dphis)**2)))
    oe = float(np.sqrt(0.9 * np.sum((np.array(goffs)-np.mean(goffs))**2)))
    grat = float(np.mean([np.real(G[1,1]/G[0,0]) for G in Gm]))
    gov  = float(np.mean([abs(G[0,1])/np.sqrt(np.real(G[0,0]*G[1,1])) for G in Gm]))
    print(f"  {label:20s} M={M:2d} a={a:.2f} th0={th0:.2f} (d12={d12:.2f}l, d13={d13:.2f}l) t={dt:4.1f}s | "
          f"M=({m0.real:+.0f},{m1.real:+.0f}) | dphi_B={dphi:+.4f}±{de:.4f} rad | |off|={goff:.4f}±{oe:.4f} | "
          f"<G2/G1>={grat:.4f} <|G12|>={gov:.4f}", flush=True)
    return {"label": label, "mode": mode, "M": M, "a": a, "th0": float(th0),
            "d12_ell": float(d12), "d13_ell": float(d13), "nf": nf,
            "M_mon": [float(m0.real), float(m1.real)],
            "dphi_B_rad": dphi, "dphi_B_err": de, "off": goff, "off_err": oe,
            "G2_over_G1_mean": grat, "ov_norm_mean": gov}

# Warm up JIT
_e = make_eta([0.96,0.96,2.18,2.18],[0,np.pi,np.pi/2,1.5*np.pi])
_, _A, _B, _sA, _sB = ab_params(_e)
mc_gram_and_overlap(0, 6, 1.0, _e, _A, _B, _sA, _sB, _e, _A, _B, _sA, _sB, True, 50, 100, 5, 1)
mc_gram_and_overlap(1, 6, 1.0, _e, _A, _B, _sA, _sB, _e, _A, _B, _sA, _sB, True, 50, 100, 5, 1)

out = {"gram": [], "berry": []}
print("=== 1. GRAM MATRIX (4qh_ctrl vs 4qe_ga) ===")
for M in [8, 12, 16, 20]:
    out["gram"].append(run_gram("4qh_ctrl", 0, M, 0.0, 0.96, 20000, 10+M))
out["gram"].append(run_gram("4qh_ctrl_eq", 0, 20, 0.0, 1.57, 20000, 35))
for M in [8, 12, 16, 20, 24]:
    out["gram"].append(run_gram("4qe_ga_a0.50", 1, M, 0.50, 0.96, 20000 if M<=20 else 12000, 100+M))
for a in [0.10, 0.25, 0.50, 1.00, 1.50, 2.00]:
    out["gram"].append(run_gram(f"4qe_ga_a{a:.2f}", 1, 16, a, 0.96, 20000, 200+int(100*a)))
for th in [0.55, 0.75, 1.20, 1.57]:
    out["gram"].append(run_gram(f"4qe_ga_a0.5_th{th:.2f}", 1, 16, 0.50, th, 20000, 300+int(100*th)))

print("\n=== 2. BERRY PHASE WILSON LOOP gamma_B (2pi double-exchange of w1, w2!) ===")
for th in [0.55, 0.96]:
    out["berry"].append(run_berry("4qh_ctrl", 0, 16, 0.0, th, 12, 12000, 400+int(100*th)))
for M in [12, 16, 20]:
    out["berry"].append(run_berry("4qe_ga_a0.50", 1, M, 0.50, 0.96, 12, 12000 if M<=16 else 8000, 500+M))
for a in [0.25, 1.00, 1.50]:
    out["berry"].append(run_berry(f"4qe_ga_a{a:.2f}", 1, 16, a, 0.96, 12, 12000, 600+int(100*a)))
out["berry"].append(run_berry("4qe_ga_a0.5_close", 1, 16, 0.50, 0.55, 12, 12000, 700))

with open("./.tmp/work/PC-003601/sphere_4qe_ga_results.json", "w") as f:
    json.dump(out, f, indent=2)
print("Saved ./.tmp/work/PC-003601/sphere_4qe_ga_results.json", flush=True)

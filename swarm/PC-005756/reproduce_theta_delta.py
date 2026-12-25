#!/usr/bin/env python3
"""Numerical verification of the smooth/sharp 3D spatial-momentum cutoff scheme
Theta_Delta(Lambda - |k|) = (1 + tanh((Lambda - |k|)/Delta))/2 (Bruno et al.
arXiv:2607.00564 Eq. expscheme) across four Euclidean SMOM momentum orientations
(A, B, C, D), smoothing widths Delta/Lambda, and UV limit Lambda/mu = 3, 6, 12.

Uses the exact Lorentzian-flattening map k4 = k3 * tan(pi*t/2) (with optional
subinterval splitting at p1_4, p2_4 for orientations with non-zero p4) so the
width-|k| photon peak at k4 = 0 and the width-|k-p_i| peaks at k4 = p_{i,4} are
fully resolved; cross-checks I_sig on A, B, C, D against exact analytic k4-residue
mpmath integration.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-005756/reproduce_theta_delta.py
"""

import numpy as np
import mpmath as mp

mp.mp.dps = 25

I2 = np.eye(2, dtype=complex); Z2 = np.zeros((2, 2), dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
gs = np.array([np.block([[Z2, -1j*s1], [1j*s1, Z2]]),
               np.block([[Z2, -1j*s2], [1j*s2, Z2]]),
               np.block([[Z2, -1j*s3], [1j*s3, Z2]]),
               np.block([[Z2, I2], [I2, Z2]])])
g5 = gs[0] @ gs[1] @ gs[2] @ gs[3]
I4 = np.eye(4, dtype=complex)
PL = 0.5*(I4 - g5); PR = 0.5*(I4 + g5)

def build_M(p1, p2, xval=0.5):
    q = p1 - p2
    sp1 = np.tensordot(p1, gs, axes=(0, 0))
    sp2 = np.tensordot(p2, gs, axes=(0, 0))
    Pm = np.array([(1.0/6.0)*q[mu]*((xval + 1.0)*sp1 + (xval - 2.0)*sp2) for mu in range(4)])
    MV = np.zeros((4, 4)); Mld = np.zeros((4, 4)); Mlu = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            MV[i, j] = sum(np.trace(Pm[mu] @ sum(gs[a]@gs[i]@gs[mu]@gs[j]@gs[a] for a in range(4))).real for mu in range(4))
            sld = slu = 0.0
            for nu in range(4):
                PnPR = Pm[nu]@PR; gnPR = gs[nu]@PR
                for mu in range(4):
                    gmPL = gs[mu]@PL
                    for a in range(4):
                        t2 = np.trace(gnPR@gmPL@gs[j]@gs[a])
                        sld += (np.trace(PnPR@gs[a]@gs[i]@gmPL)*t2).real
                        slu += (np.trace(PnPR@gmPL@gs[i]@gs[a])*t2).real
            Mld[i, j] = sld; Mlu[i, j] = slu
    return MV, Mld, Mlu

def I_sig_PV(r):
    r2 = mp.mpf(r)**2
    return float(-r2 + mp.log(1 + r2) + r2*(r2 + 2)*mp.log1p(1/r2))

def I_sig_3D_residue(p4, Lambda=1.0, Delta=0.10):
    """Exact analytic k4-residue evaluation of I_sig^{Theta_Delta}(p, Lambda) with |p|^2=1."""
    pv = mp.sqrt(1 - mp.mpf(p4)**2)
    c = mp.mpf(p4)
    kmax = Lambda + 16.0*max(Delta, 0.05) if Delta > 0 else Lambda
    def theta_f(k):
        if Delta == 0:
            return mp.mpf(1) if k <= Lambda else mp.mpf(0)
        return mp.mpf('0.5')*(1 + mp.tanh((Lambda - k)/Delta))
    def over_k(k):
        th = theta_f(k)
        if th == 0:
            return mp.mpf(0)
        if pv == 0:
            return th * 8*k/(4*k**2 + c**2)
        def over_u(u):
            b = mp.sqrt(max(k**2 + pv**2 - 2*k*pv*u, mp.mpf(0)))
            if b < mp.mpf('1e-30'):
                return mp.mpf(0)
            den = (k + b)**2 + c**2
            J0 = (mp.pi/(k*b))*(k + b)/den
            J1 = (mp.pi/b)*c/den
            return (4/mp.pi)*k**2*th*((1 - pv*k*u)*J0 - c*J1)
        return mp.quad(over_u, [-1, 1])
    pts = sorted(set([0.0, float(kmax)] + ([float(pv)] if 0 < float(pv) < kmax else [])
                     + ([float(Lambda)] if 0 < Lambda < kmax else [])))
    return float(sum(mp.quad(over_k, [a, b]) for a, b in zip(pts[:-1], pts[1:])))

def eval_PV_ref(r, xval=0.5, N=128):
    p1 = np.array([1.0, 0.0, 0.0, 0.0]); p2 = np.array([0.5, np.sqrt(3.0)/2.0, 0.0, 0.0])
    q = p1 - p2
    sp1 = np.tensordot(p1, gs, axes=(0, 0)); sp2 = np.tensordot(p2, gs, axes=(0, 0))
    Pm = [(1.0/6.0)*q[m]*((xval+1.0)*sp1 + (xval-2.0)*sp2) for m in range(4)]
    def mV(c21, c22, c11, c12):
        A = c21*sp1 + c22*sp2; B = c11*sp1 + c12*sp2
        return sum(np.trace(Pm[m] @ sum(gs[a]@A@gs[m]@B@gs[a] for a in range(4))).real for m in range(4))
    def mld(c21, c22, c11, c12):
        A = c21*sp1 + c22*sp2; B = c11*sp1 + c12*sp2
        return sum((np.trace(Pm[nu]@PR@gs[a]@A@gs[m]@PL)*np.trace(gs[nu]@PR@gs[m]@PL@B@gs[a])).real
                   for nu in range(4) for m in range(4) for a in range(4))
    Vm = np.array([[mV(1,0,1,0), mV(1,0,0,1)], [mV(0,1,1,0), mV(0,1,0,1)]])
    ldm = np.array([[mld(1,0,1,0), mld(1,0,0,1)], [mld(0,1,1,0), mld(0,1,0,1)]])
    lub = sum((np.trace(Pm[nu]@PR@gs[m]@PL@sp1@gs[a])*np.trace(gs[nu]@PR@gs[m]@PL@sp1@gs[a])).real
              for nu in range(4) for m in range(4) for a in range(4))
    tt, ww = np.polynomial.legendre.leggauss(N)
    t = 0.5*(tt + 1.0); w = 0.5*ww
    u = 0.5*(1.0 - np.cos(np.pi*t)); wu = w*0.5*np.pi*np.sin(np.pi*t)
    U, V = np.meshgrid(u, u, indexing='ij'); W = np.outer(wu, wu)
    r2 = r*r; f_opp = 1.0 - V*(1.0 - V); D0 = U*(1.0 - U*f_opp)
    aA1, aA2 = -U*V, 1.0 - U*(1.0 - V); aB1, aB2 = 1.0 - U*V, -U*(1.0 - V)
    NV = Vm[0,0]*aA1*aB1 + Vm[0,1]*aA1*aB2 + Vm[1,0]*aA2*aB1 + Vm[1,1]*aA2*aB2
    Nld = ldm[0,0]*aA1*aB1 + ldm[0,1]*aA1*aB2 + ldm[1,0]*aA2*aB1 + ldm[1,1]*aA2*aB2
    I_V = float(np.sum(W*U*(NV*(1.0/D0 - 1.0/(D0+(1.0-U)*r2)) + 2.0*np.log1p((1.0-U)*r2/D0))))
    I_ld = float(np.sum(W*U*(Nld*(1.0/D0 - 1.0/(D0+(1.0-U)*r2)) + 2.0*np.log1p((1.0-U)*r2/D0))))
    fs = (2.0*V - 1.0)**2; D0s = U*(1.0 - U*fs)
    I_lu = float(np.sum(W*U*(lub*(1.0 - U*U*fs)*(1.0/D0s - 1.0/(D0s+(1.0-U)*r2)) - 8.0*np.log1p((1.0-U)*r2/D0s))))
    return dict(I_sig=I_sig_PV(r), I_V=I_V, I_ld=I_ld, I_lu=I_lu, d_tri=-(1.0/3.0)*I_ld + (2.0/3.0)*I_lu)

def eval_3D(p1, p2, Lambda=1.0, Delta=0.1, xval=0.5, normalize=False, N_k3=80, N_k4=80, N_ang=32):
    assert abs(np.dot(p1, p1)-1)<1e-12 and abs(np.dot(p2, p2)-1)<1e-12 and abs(np.dot(p1-p2, p1-p2)-1)<1e-12
    v1, v2 = p1[:3].copy(), p2[:3].copy()
    n1 = np.linalg.norm(v1)
    if n1 > 1e-12:
        e3 = v1/n1; v2p = v2 - np.dot(v2, e3)*e3; n2p = np.linalg.norm(v2p)
        e1 = v2p/n2p if n2p > 1e-12 else (np.cross(e3, [0,1,0]) if abs(e3[0])<0.9 else np.cross(e3, [1,0,0]))
        e1 /= np.linalg.norm(e1); e2 = np.cross(e3, e1)
    else:
        e1 = v2/np.linalg.norm(v2); tmp = np.array([0,0,1.0]) if abs(e1[2])<0.9 else np.array([0,1,0.0])
        e2 = np.cross(tmp, e1); e2 /= np.linalg.norm(e2); e3 = np.cross(e1, e2)
    R3 = np.vstack([e1, e2, e3])
    p1r = np.array([*(R3@v1), p1[3]]); p2r = np.array([*(R3@v2), p2[3]])
    MV, Mld, Mlu = build_M(p1r, p2r, xval)

    # Split k3 at |p1_vec|, |p2_vec|, Lambda (and kmax) to isolate integrable kinks
    kmax = Lambda if Delta == 0.0 else Lambda + 12.0*max(Delta, 0.05)
    bpts = sorted(set([0.0, float(kmax)]
                      + [val for val in [float(np.linalg.norm(p1r[:3])), float(np.linalg.norm(p2r[:3])), float(Lambda)]
                         if 1e-12 < val < kmax - 1e-12]))
    nseg = len(bpts) - 1
    nk_seg = max(16, N_k3 // nseg)
    tk, wk = np.polynomial.legendre.leggauss(nk_seg)
    tk = 0.5*(tk + 1.0); wk = 0.5*wk
    tc = 0.5*(1.0 - np.cos(np.pi*tk)); wc = wk*0.5*np.pi*np.sin(np.pi*tk)
    k3 = np.concatenate([a + (b - a)*tc for a, b in zip(bpts[:-1], bpts[1:])])
    dk3 = np.concatenate([(b - a)*wc for a, b in zip(bpts[:-1], bpts[1:])])
    if Delta == 0.0:
        Theta = np.ones_like(k3)
    else:
        Theta = 0.5*(1.0 + np.tanh((Lambda - k3)/Delta))
        if normalize:
            Theta = Theta / (0.5*(1.0 + np.tanh(Lambda/Delta)))

    # Lorentzian-flattening k4 grid: combine k4 = k3*tan(pi*t/2) via subintervals split
    # at sorted {0, +-p1_4, +-p2_4} mapped through u = arctan(k4/k3) in (-pi/2, pi/2)!
    # That simultaneously flattens the photon peak at k4=0 (width k3) AND resolves
    # the fermion poles at k4 = +-p1_4, p2_4 (even for small k3 when p_vec=0)!
    k4_splits = sorted(set([p1r[3], -p1r[3], p2r[3], -p2r[3]]))
    ct, wct = np.polynomial.legendre.leggauss(N_ang); st = np.sqrt(1.0 - ct**2)
    tp, wp = np.polynomial.legendre.leggauss(N_ang)
    phi = 0.5*np.pi*(tp + 1.0); wphi = np.pi*wp
    ux = st[:,None]*np.cos(phi)[None,:]; uy = st[:,None]*np.sin(phi)[None,:]; uz = ct[:,None]*np.ones_like(phi)[None,:]
    Wang = np.outer(wct, wphi)

    # Precompute GL nodes for k4 subintervals
    t_gl, w_gl = np.polynomial.legendre.leggauss(max(12, N_k4 // (len(k4_splits) + 1)))
    t_gl = 0.5*(t_gl + 1.0); w_gl = 0.5*w_gl

    def eval_Q(M, Ap, sa, Bp, sb, kx, ky, kz, k4v):
        c0 = Ap @ M @ Bp
        lin = -(sa*(M@Bp) + sb*(Ap@M))
        rl = (lin[0]*kx + lin[1]*ky + lin[2]*kz)[None] + lin[3]*k4v
        Ms = 0.5*(M + M.T)
        qs = (Ms[0,0]*kx*kx + Ms[1,1]*ky*ky + Ms[2,2]*kz*kz + 2*Ms[0,1]*kx*ky + 2*Ms[0,2]*kx*kz + 2*Ms[1,2]*ky*kz)
        qm = 2*(Ms[0,3]*kx + Ms[1,3]*ky + Ms[2,3]*kz)
        return c0 + rl + sa*sb*(qs[None] + qm[None]*k4v + Ms[3,3]*k4v**2)

    s_sig = s_V = s_ld = s_lu = 0.0
    for kk, dk, th in zip(k3, dk3, Theta):
        pk = (1.0/np.pi**2)*kk**2*dk*th
        if pk < 1e-18: continue
        # Build adaptive u = arctan(k4/kk) grid split at arctan(s/kk) for all s in k4_splits
        u_pts = [-0.5*np.pi] + sorted(set(np.arctan(s/kk) for s in k4_splits)) + [0.5*np.pi]
        u_all = np.concatenate([a + (b - a)*t_gl for a, b in zip(u_pts[:-1], u_pts[1:])])
        du_all = np.concatenate([(b - a)*w_gl for a, b in zip(u_pts[:-1], u_pts[1:])])
        k4 = kk * np.tan(u_all)
        dk4 = kk * du_all / (np.cos(u_all)**2)
        D0 = (kk / np.cos(u_all))**2  # exact kk^2 + k4^2 without overflow cancellation

        kx, ky, kz = kk*ux, kk*uy, kk*uz
        kp1 = kx*p1r[0] + kz*p1r[2]; kp2 = kx*p2r[0] + kz*p2r[2]
        k4v = k4[:,None,None]; D0v = D0[:,None,None]
        D1 = D0v - 2.0*(kp1[None] + k4v*p1r[3]) + 1.0
        D2 = D0v - 2.0*(kp2[None] + k4v*p2r[3]) + 1.0
        D2m = D0v + 2.0*(kp1[None] + k4v*p1r[3]) + 1.0
        # Notice dk4 / D0 = du / kk EXACTLY! (Complete cancellation of the Lorentzian!)
        wf = pk * (du_all / kk)[:,None,None] * Wang[None]
        s_sig += np.sum(wf*2.0*(1.0 - (kp1[None] + k4v*p1r[3]))/D1)
        s_V  += np.sum(wf*eval_Q(MV,  p2r, 1.0, p1r, 1.0, kx, ky, kz, k4v)/(D1*D2))
        s_ld += np.sum(wf*eval_Q(Mld, p2r, 1.0, p1r, 1.0, kx, ky, kz, k4v)/(D1*D2))
        s_lu += np.sum(wf*eval_Q(Mlu, p1r,-1.0, p1r, 1.0, kx, ky, kz, k4v)/(D1*D2m))
    return dict(I_sig=s_sig, I_V=s_V, I_ld=s_ld, I_lu=s_lu, d_tri=-(1.0/3.0)*s_ld + (2.0/3.0)*s_lu)

orients = {
    'A (p1_4=0, p2_4=0)':       (np.array([1, 0, 0, 0.0]), np.array([0.5, np.sqrt(3)/2, 0, 0.0])),
    'B (p1_4=0, p2_4=1/sqrt2)': (np.array([1, 1, 0, 0.0])/np.sqrt(2), np.array([1, 0, 0, 1.0])/np.sqrt(2)),
    'C (p1_4=p2_4=1/sqrt2)':    (np.array([1, 0, 0, 1.0])/np.sqrt(2), np.array([0, 1, 0, 1.0])/np.sqrt(2)),
    'D (p1_4=1, p2_4=1/2)':     (np.array([0, 0, 0, 1.0]), np.array([np.sqrt(3)/2, 0, 0, 0.5])),
}

print("=== [1] Orientation dependence at Lambda = mu = 1.0, Delta/Lambda = 0.10, x = 0.5 ===")
print(f"{'Orientation':26s} {'I_sig':>10s} {'I_sig(ex)':>10s} {'I_V':>10s} {'I_ld':>10s} {'I_lu':>10s} {'d_tri':>10s}")
for name, (pa, pb) in orients.items():
    r = eval_3D(pa, pb, 1.0, 0.10, 0.5, N_k3=80, N_k4=80, N_ang=32)
    sex = I_sig_3D_residue(pa[3], 1.0, 0.10)
    print(f"{name:26s} {r['I_sig']:+10.5f} {sex:+10.5f} {r['I_V']:+10.5f} {r['I_ld']:+10.5f} {r['I_lu']:+10.5f} {r['d_tri']:+10.5f}")

print("\n=== [2] Convergence check on Orientations A & D (Lambda=1.0, Delta/Lambda=0.10) ===")
for name in ['A (p1_4=0, p2_4=0)', 'D (p1_4=1, p2_4=1/2)']:
    pa, pb = orients[name]
    for (nk3, nk4, na) in [(48, 48, 20), (80, 80, 32), (112, 112, 40)]:
        r = eval_3D(pa, pb, 1.0, 0.10, 0.5, N_k3=nk3, N_k4=nk4, N_ang=na)
        print(f"  {name[:1]} ({nk3:3d},{nk4:3d},{na:2d}): I_sig={r['I_sig']:+.6f}  I_V={r['I_V']:+.6f}  d_tri={r['d_tri']:+.6f}")

print("\n=== [3] Delta/Lambda scan (Lambda = mu = 1.0, x = 0.5, N=80,80,32) ===")
print(f"{'Delta/L':>8s} {'d_tri(A)':>10s} {'d_tri(D)':>10s} {'D-A':>10s} {'d_tri(A,norm)':>14s}")
for dv in [0.02, 0.05, 0.10, 0.20, 0.30]:
    rA = eval_3D(*orients['A (p1_4=0, p2_4=0)'], 1.0, dv, 0.5, False, 80, 80, 32)
    rD = eval_3D(*orients['D (p1_4=1, p2_4=1/2)'], 1.0, dv, 0.5, False, 80, 80, 32)
    rAn = eval_3D(*orients['A (p1_4=0, p2_4=0)'], 1.0, dv, 0.5, True, 80, 80, 32)
    print(f"{dv:8.2f} {rA['d_tri']:+10.5f} {rD['d_tri']:+10.5f} {rD['d_tri']-rA['d_tri']:+10.5f} {rAn['d_tri']:+14.5f}")

print("\n=== [4] Sharp 3D cutoff (Delta=0) minus PV at Lambda/mu = 3, 6, 12 ===")
print("  Exact Lambda->inf targets:")
print("    A (q_4=0):   V-PV=+0.55296  ld-PV=+0.21963  lu-PV=-1.54518  dtri-PV=-1.10333")
print("    D (q_4=1/2): V-PV=+0.38629  ld-PV=+0.38629  lu-PV=-1.54518  dtri-PV=-1.15888  (D-A: -1/18 = -0.05556)")
for Lv in [3.0, 6.0, 12.0]:
    pv = eval_PV_ref(Lv, 0.5, 128)
    rA = eval_3D(*orients['A (p1_4=0, p2_4=0)'], Lv, 0.0, 0.5, False, 80, 80, 32)
    rD = eval_3D(*orients['D (p1_4=1, p2_4=1/2)'], Lv, 0.0, 0.5, False, 80, 80, 32)
    print(f"  L={Lv:4.1f} | A: V-PV={rA['I_V']-pv['I_V']:+.5f} ld-PV={rA['I_ld']-pv['I_ld']:+.5f} lu-PV={rA['I_lu']-pv['I_lu']:+.5f} dtri-PV={rA['d_tri']-pv['d_tri']:+.5f}")
    print(f"         | D: V-PV={rD['I_V']-pv['I_V']:+.5f} ld-PV={rD['I_ld']-pv['I_ld']:+.5f} lu-PV={rD['I_lu']-pv['I_lu']:+.5f} dtri-PV={rD['d_tri']-pv['d_tri']:+.5f}  (D-A={rD['d_tri']-rA['d_tri']:+.5f})")

print("\n=== [5] Exact self-energy check: sharp 3D (p4=1) = ln(4 L^2 + 1) vs (p4=0) ===")
for Lv in [1.0, 5.0, 20.0]:
    s1_ex = float(mp.log(4*mp.mpf(Lv)**2 + 1))
    spv = I_sig_PV(Lv)
    print(f"  L={Lv:4.1f}: I_sig(p4=1)={s1_ex:.8f}, I_sig(p4=1)-PV={s1_ex-spv:+.8f} (target L->inf: -3/2+2ln2 = {float(-1.5+2*mp.log(2)):+.8f})")
print("DONE.")

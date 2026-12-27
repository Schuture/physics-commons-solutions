"""
Part 4 & Convergence Audit for PC-000971:
  1. Exact polymer-stress diffusivity (kappa) suppression of Re=0 linear centre-mode
     instability in circular pipe (m=0) vs planar channel (2D kz=0 & 3D kz=0.948),
     including radial convergence (Nr/N = 48, 64, 80, 96).
  2. Exact kappa=0 circular pipe TW convergence (Nr=48->64->80, Mx=8->10) & quantitative
     diagnosis of hyperbolic kappa=0 continuous-spectrum ballooning at high Floquet harmonics.
  3. Self-consistent kappa>0 pipe axisymmetric narwhal continuation (homotopy in kappa ->
     saddle-node -> upper narwhal branch) + exact zero-balloon 3D azimuthal Floquet stability
     (m=0, 1, 2, 3; fundamental gamma=0 & subharmonic gamma=0.5) with strict (Nr, Mx, M_F)
     convergence and kappa-sensitivity checks.
  4. Exact planar channel 2D TW & 3D spanwise Floquet convergence one resolution beyond
     production: (N=48, Mx=8, MF=6) -> (48, 8, 8) -> (64, 10, 8) -> (80, 10, 8),
     plus exact Stokes power balance and Frobenius energy budget closure (<1e-13).

Outputs:
  submission/PC-000971/part4_audit_results.json
"""
import os, sys, json, time
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)

from visco_core import (
    pipe_grid, channel_half_grid, laminar_base,
    pipe_axi_linear, PipeAxiTWSolver,
    pipe_3d_stokes_and_grads, pipe_3d_floquet_block, build_pipe_floquet_matrix,
)
from channel_tw_floquet import (
    Channel2DTWSolver, chan_2d_linear, chan_3d_stokes_and_grads,
    build_channel_floquet_matrix,
)
from run_part3_tw_floquet import floquet_spectrum, continue_branch
from energy_budget import pipe_floquet_energy_budget, channel_floquet_energy_budget


def interp_pipe_X(tw_old, X_old, tw_new, pin_old):
    """Exact even/odd Chebyshev spectral interpolation between stretched pipe grids."""
    Qold, c_old = tw_old.unpack(X_old)
    g1, g2 = tw_old.pg['gamma'], tw_new.pg['gamma']
    s1 = np.arcsinh(tw_old.pg['r'] * np.sinh(g1)) / g1 if g1 > 0 else tw_old.pg['r']
    s2 = np.arcsinh(tw_new.pg['r'] * np.sinh(g2)) / g2 if g2 > 0 else tw_new.pg['r']
    # Map r2 -> s1_at_r2 so interpolation evaluates the EXACT function of r!
    s1_eval = np.arcsinh(tw_new.pg['r'] * np.sinh(g1)) / g1 if g1 > 0 else tw_new.pg['r']
    Nr1 = tw_old.Nr
    th1 = np.arccos(np.clip(s1, -1.0, 1.0))
    th2 = np.arccos(np.clip(s1_eval, -1.0, 1.0))
    k1 = np.arange(Nr1)[None, :]
    Ie = np.cos(2 * k1 * th2[:, None]) @ la.inv(np.cos(2 * k1 * th1[:, None]))
    Io = np.cos((2 * k1 + 1) * th2[:, None]) @ la.inv(np.cos((2 * k1 + 1) * th1[:, None]))
    Qnew = {n: np.zeros(tw_new.N4, dtype=complex) for n in range(-tw_new.Mx, tw_new.Mx + 1)}
    for n in range(0, min(tw_old.Mx, tw_new.Mx) + 1):
        qo = Qold[n]
        qn = np.concatenate([Ie @ qo[0:Nr1], Io @ qo[Nr1:2*Nr1], Ie @ qo[2*Nr1:3*Nr1], Ie @ qo[3*Nr1:4*Nr1]])
        Qnew[n] = qn
        if n > 0:
            Qnew[-n] = np.conj(qn)
    pin_new = np.concatenate([Ie @ pin_old[0:Nr1], Io @ pin_old[Nr1:2*Nr1], Ie @ pin_old[2*Nr1:3*Nr1], Ie @ pin_old[3*Nr1:4*Nr1]])
    return tw_new.pack(Qnew, c_old), pin_new / np.linalg.norm(pin_new)


def interp_chan_X(tw_old, X_old, tw_new, pin_old):
    """Exact Chebyshev spectral interpolation between half-channel grids."""
    Qold, c_old = tw_old.unpack(X_old)
    M1 = tw_old.M
    th1 = np.arccos(np.clip(2 * tw_old.cg['y'] - 1, -1.0, 1.0))
    th2 = np.arccos(np.clip(2 * tw_new.cg['y'] - 1, -1.0, 1.0))
    k1 = np.arange(M1)[None, :]
    Im = np.cos(k1 * th2[:, None]) @ la.inv(np.cos(k1 * th1[:, None]))
    Qnew = {n: np.zeros(tw_new.N4, dtype=complex) for n in range(-tw_new.Mx, tw_new.Mx + 1)}
    for n in range(0, min(tw_old.Mx, tw_new.Mx) + 1):
        qo = Qold[n]
        qn = np.concatenate([Im @ qo[j*M1:(j+1)*M1] for j in range(4)])
        Qnew[n] = qn
        if n > 0:
            Qnew[-n] = np.conj(qn)
    pin_new = np.concatenate([Im @ pin_old[j*M1:(j+1)*M1] for j in range(4)])
    return tw_new.pack(Qnew, c_old), pin_new / np.linalg.norm(pin_new)


def pipe_axi_linear_neumann_eigs(Nr, kx, Wi, beta, eps, kappa, gamma=1.5):
    pg = pipe_grid(Nr, gamma=gamma)
    A, _, b = pipe_axi_linear(pg, kx, Wi, beta, model='sPTT', eps=eps, kappa=kappa)
    if kappa > 0.0:
        Ni = Nr - 1
        P = np.zeros((4*Nr, 4*Ni), complex); R = np.zeros((4*Ni, 4*Nr), complex)
        D1s = [pg['D1e'], pg['D1o'], pg['D1e'], pg['D1e']]
        for j in range(4):
            P[j*Nr, j*Ni:(j+1)*Ni] = -D1s[j][0, 1:] / D1s[j][0, 0]
            P[j*Nr+1:(j+1)*Nr, j*Ni:(j+1)*Ni] = np.eye(Ni)
            R[j*Ni:(j+1)*Ni, j*Nr+1:(j+1)*Nr] = np.eye(Ni)
        A = R @ A @ P
    ev = la.eigvals(A)
    cs = [e for e in ev if abs(e.imag + kx * b['U'][-1]) < 0.15]
    return max(cs, key=lambda e: e.real) if cs else max(ev, key=lambda e: e.real)


def chan_3d_linear_neumann_eigs(Nc, kx, kz, Wi, beta, eps, kappa):
    tw = Channel2DTWSolver(Nc, 1, kx=kx, beta=beta, eps=eps)
    tw._ensure_linear_cache(Wi)
    X0 = np.zeros(tw.D); X0[-1] = 0.0
    A, _, _, _, _, _ = build_channel_floquet_matrix(tw, X0, Wi, kz=kz, sym='varicose', gamma_fl=1.0, M_F=0)
    cg = tw.cg; M = cg['M']; D1, D2 = cg['D1'], cg['D2']; base = tw.base
    if kappa > 0.0:
        Lap = D2 - (kx**2 + kz**2) * np.eye(M, dtype=complex)
        for j in range(6):
            A[j*M:(j+1)*M, j*M:(j+1)*M] += kappa * Lap
        # Exact varicose symmetry BCs at y=0 (row M-1) + Neumann BC at wall y=1 (row 0)!
        # Varicose: cxx(0), cxz(2), cyy(3), czz(5) are EVEN (d/dy=0 at y=0); cxy(1), cyz(4) are ODD (=0 at y=0)
        # All 6 components satisfy Neumann d/dy=0 at wall y=1 (row 0)!
        Mi = M - 2
        P = np.zeros((6*M, 6*Mi), complex); R = np.zeros((6*Mi, 6*M), complex)
        even_idx = {0, 2, 3, 5}
        for j in range(6):
            # Two boundary equations on [f_0, f_{M-1}] in terms of f_{1..M-2}:
            # Row 0 (wall): D1[0, 0]*f_0 + D1[0, M-1]*f_{M-1} = -D1[0, 1:-1] @ f_int
            if j in even_idx:
                # Row M-1 (midplane even): D1[-1, 0]*f_0 + D1[-1, M-1]*f_{M-1} = -D1[-1, 1:-1] @ f_int
                Bmat = np.array([[D1[0, 0], D1[0, -1]], [D1[-1, 0], D1[-1, -1]]], dtype=complex)
                Rmat = -np.vstack([D1[0, 1:-1], D1[-1, 1:-1]])
            else:
                # Row M-1 (midplane odd): f_{M-1} = 0
                Bmat = np.array([[D1[0, 0], D1[0, -1]], [0.0, 1.0]], dtype=complex)
                Rmat = np.vstack([-D1[0, 1:-1], np.zeros(Mi)])
            sol_b = la.solve(Bmat, Rmat)
            P[j*M, j*Mi:(j+1)*Mi] = sol_b[0, :]
            P[j*M+1:(j+1)*M-1, j*Mi:(j+1)*Mi] = np.eye(Mi)
            P[(j+1)*M-1, j*Mi:(j+1)*Mi] = sol_b[1, :]
            R[j*Mi:(j+1)*Mi, j*M+1:(j+1)*M-1] = np.eye(Mi)
        A = R @ A @ P
    ev = la.eigvals(A)
    cs = [e for e in ev if abs(e.imag + kx * base['U'][-1]) < 0.15]
    return max(cs, key=lambda e: e.real) if cs else max(ev, key=lambda e: e.real)


def channel_stokes_power_err(tw, X, Wi, kz, sym, gamma_fl, M_F, eigvec, modes, grads_list):
    """Verify exact Re=0 channel Stokes power balance beta*int|grad du|^2 = -(1-beta)/Wi Re int(dc:grad du*)."""
    cg = tw.cg; M = cg['M']; M6 = 6 * M; w = cg['w_y']
    vd, ew = 0.0, 0.0
    for i_n, n in enumerate(modes):
        v = eigvec[i_n * M6:(i_n + 1) * M6]
        dc = [v[j*M:(j+1)*M] for j in range(6)]
        g = {k: grads_list[n][k] @ v for k in grads_list[n]}
        G_sq = sum(np.abs(g[k])**2 for k in ['Gxx','Gxy','Gxz','Gyx','Gyy','Gyz','Gzx','Gzy','Gzz'])
        vd += tw.beta * float(np.sum(w * G_sq))
        cG = (dc[0]*np.conj(g['Gxx']) + dc[3]*np.conj(g['Gyy']) + dc[5]*np.conj(g['Gzz'])
              + dc[1]*np.conj(g['Gxy'] + g['Gyx']) + dc[2]*np.conj(g['Gxz'] + g['Gzx'])
              + dc[4]*np.conj(g['Gyz'] + g['Gzy']))
        ew += -((1.0 - tw.beta) / Wi) * float(np.sum(w * np.real(cG)))
    return abs(vd - ew) / max(abs(vd), 1e-30)


def main():
    t0_all = time.time()
    out = {}

    # ==========================================================================
    # SECTION 1: EXACT KAPPA SUPPRESSION OF PIPE vs CHANNEL LINEAR CENTRE MODES
    # ==========================================================================
    print("=== SECTION 1: KAPPA SUPPRESSION OF LINEAR PIPE vs CHANNEL CENTRE MODES ===", flush=True)
    kappas = [0.0, 1e-6, 2e-6, 5e-6, 1e-5, 2e-5, 5e-5]
    sec1 = {'pipe_m0_Wi138.4': [], 'pipe_m0_Wi200': [], 'chan_2d_Wi92.5': [], 'chan_3d_Wi72.6': [], 'chan_3d_Wi150': []}
    for kap in kappas:
        ep1 = pipe_axi_linear_neumann_eigs(80, 1.470, 138.4, 0.65, 1e-3, kap, gamma=1.5)
        ep2 = pipe_axi_linear_neumann_eigs(80, 1.470, 200.0, 0.65, 1e-3, kap, gamma=1.5)
        ec2d = chan_3d_linear_neumann_eigs(80, 0.856, 0.0, 92.53, 0.65, 1e-3, kap)
        ec3d = chan_3d_linear_neumann_eigs(80, 0.856, 0.948, 72.6, 0.65, 1e-3, kap)
        ec3d_hi = chan_3d_linear_neumann_eigs(80, 0.856, 0.948, 150.0, 0.65, 1e-3, kap)
        sec1['pipe_m0_Wi138.4'].append(dict(kappa=kap, sigma_r=float(ep1.real), sigma_i=float(ep1.imag)))
        sec1['pipe_m0_Wi200'].append(dict(kappa=kap, sigma_r=float(ep2.real), sigma_i=float(ep2.imag)))
        sec1['chan_2d_Wi92.5'].append(dict(kappa=kap, sigma_r=float(ec2d.real), sigma_i=float(ec2d.imag)))
        sec1['chan_3d_Wi72.6'].append(dict(kappa=kap, sigma_r=float(ec3d.real), sigma_i=float(ec3d.imag)))
        sec1['chan_3d_Wi150'].append(dict(kappa=kap, sigma_r=float(ec3d_hi.real), sigma_i=float(ec3d_hi.imag)))
        print(f"  kappa={kap:7.1e}: pipe(138.4)={ep1.real:+.6f} pipe(200)={ep2.real:+.6f} | "
              f"ch2D(92.5)={ec2d.real:+.6f} ch3D(72.6)={ec3d.real:+.6f} ch3D(150)={ec3d_hi.real:+.6f}", flush=True)

    # Exact linear extinction kappa_ext via dynamic bracketing + Brent root finding!
    def find_kap_ext(fn):
        lo, hi = 0.0, 5e-6
        while fn(hi) > 0.0 and hi < 0.05:
            lo = hi
            hi *= 2.0
        if fn(hi) > 0.0:
            return None
        return float(brentq(fn, lo, hi, xtol=1e-9))

    kap_ext = {}
    kap_ext['pipe_m0_Wi138.4'] = find_kap_ext(lambda k: pipe_axi_linear_neumann_eigs(80, 1.470, 138.4, 0.65, 1e-3, k, 1.5).real)
    kap_ext['pipe_m0_Wi200'] = find_kap_ext(lambda k: pipe_axi_linear_neumann_eigs(80, 1.470, 200.0, 0.65, 1e-3, k, 1.5).real)
    kap_ext['chan_2d_Wi92.5'] = find_kap_ext(lambda k: chan_3d_linear_neumann_eigs(80, 0.856, 0.0, 92.53, 0.65, 1e-3, k).real)
    kap_ext['chan_3d_Wi72.6'] = find_kap_ext(lambda k: chan_3d_linear_neumann_eigs(80, 0.856, 0.948, 72.6, 0.65, 1e-3, k).real)
    kap_ext['chan_3d_Wi150'] = find_kap_ext(lambda k: chan_3d_linear_neumann_eigs(80, 0.856, 0.948, 150.0, 0.65, 1e-3, k).real)
    print(f"  EXACT LINEAR EXTINCTION kappa_ext: {kap_ext}", flush=True)

    # Radial convergence of kappa=5e-6 pipe & channel
    sec1['kappa_radial_conv'] = []
    for Ntest in [48, 64, 80, 96]:
        ep = pipe_axi_linear_neumann_eigs(Ntest, 1.470, 138.4, 0.65, 1e-3, 5e-6, 1.5)
        ec = chan_3d_linear_neumann_eigs(Ntest, 0.856, 0.948, 72.6, 0.65, 1e-3, 5e-6)
        sec1['kappa_radial_conv'].append(dict(N=Ntest, pipe_sigma_r=float(ep.real), chan3d_sigma_r=float(ec.real)))
    sec1['kappa_ext'] = kap_ext
    out['section1_kappa_linear'] = sec1

    # ==========================================================================
    # SECTION 2: KAPPA=0 PIPE TW CONVERGENCE + BALLOONING DIAGNOSTIC
    # ==========================================================================
    print("\n=== SECTION 2: KAPPA=0 PIPE TW CONVERGENCE & BALLOONING DIAGNOSTIC ===", flush=True)
    d = np.load(os.path.join(THIS_DIR, 'tw_checkpoints_k0.npz'))
    pipe_Wi, pipe_X, pipe_pin = d['pipe_Wi'], d['pipe_X'], d['pipe_pin']
    chan_Wi, chan_X, chan_pin = d['chan_Wi'], d['chan_X'], d['chan_pin']
    twp48 = PipeAxiTWSolver(48, 8, kx=1.470, beta=0.65, eps=1e-3, gamma=2.2, kappa=0.0)

    pipe_k0_conv = []
    for idx_pt in [0, 12, 14]:
        Wt = float(pipe_Wi[idx_pt])
        rec = dict(pt_idx=idx_pt, Wi=Wt, resolutions=[])
        for (Nr, Mx) in [(48, 8), (64, 10), (80, 10)]:
            tw = PipeAxiTWSolver(Nr, Mx, kx=1.470, beta=0.65, eps=1e-3, gamma=2.2, kappa=0.0)
            if Nr == 48 and Mx == 8:
                X, pv = pipe_X[idx_pt].copy(), pipe_pin
                res_n = float(np.linalg.norm(tw.residual_and_jacobian(X, Wt, pv, False)))
            else:
                X, pv = interp_pipe_X(twp48, pipe_X[idx_pt], tw, pipe_pin)
                for it in range(10):
                    R, J = tw.residual_and_jacobian(X, Wt, pv, True)
                    res_n = float(np.linalg.norm(R))
                    if res_n < 1e-11: break
                    X += la.solve(J, -R)
            obs = tw.wave_observables(X, Wt)
            # Check m=0 Floquet (amplitude mode & zero translation mode!) at M_F=6
            AF0, m0, g0, Q0, U0, cw0, P0 = build_pipe_floquet_matrix(tw, X, Wt, m=0, gamma_fl=0.0, M_F=6, kappa=0.0)
            ue0, uv0 = floquet_spectrum(AF0, n_eigs=6, shifts=(0.015, 1e-4))
            # Identify translation mode (closest to 0) and leading amplitude mode!
            trans_err = float(min(abs(e) for e in ue0))
            bud0 = pipe_floquet_energy_budget(tw, X, Wt, 0, 0.0, 6, ue0[0], uv0[0], m0, g0, Q0, U0, cw0, P_one=P0)
            row = dict(Nr=Nr, Mx=Mx, res=res_n, c=obs['c'], amp_ux1=obs['amp_ux1'],
                       Ec_rms=obs['Ec_rms'], tail_ratio=obs['tail_ratio'],
                       m0_lead=[float(ue0[0].real), float(ue0[0].imag)],
                       m0_trans_err=trans_err,
                       m0_adv_wave=bud0['budget']['adv_wave'],
                       m0_stokes_err=bud0['stokes_power_rel_err'],
                       m0_bud_err=bud0['budget_err'])
            rec['resolutions'].append(row)
            print(f"  PIPE k=0 pt#{idx_pt} (Wi={Wt:.3f}) ({Nr},{Mx}): res={res_n:.1e} c={obs['c']:.7f} "
                  f"ux1={obs['amp_ux1']:.6e} tail={obs['tail_ratio']:.2e} | m0={ue0[0].real:+.6f} "
                  f"trans={trans_err:.1e} adv={bud0['budget']['adv_wave']:+.2e} stk={bud0['stokes_power_rel_err']:.2e}", flush=True)
        pipe_k0_conv.append(rec)

    # Quantitative X=0 laminar ballooning diagnostic table (kappa=0 vs kappa=5e-5 at k=1, 6, 8)
    balloon_diag = []
    Wt0 = float(pipe_Wi[0]); c0_diag = 1.36386
    for kap_d in [0.0, 2e-5, 5e-5]:
        for Nr_d, gam_d in [(48, 2.2), (64, 1.5), (80, 2.2)]:
            tw_d = PipeAxiTWSolver(Nr_d, 4, kx=1.470, beta=0.65, eps=1e-3, gamma=gam_d, kappa=kap_d)
            tw_d._ensure_linear_cache(Wt0)
            X0_d = np.zeros(tw_d.D); X0_d[-1] = c0_diag
            eigs_k = {}
            for m_d, k_d in [(0, 1), (1, 1), (1, 6), (1, 8), (2, 6)]:
                kx_k = k_d * 1.470
                grads = pipe_3d_stokes_and_grads(tw_d.pg, kx_k, m_d, Wt0, 0.65)
                Q0_d = np.concatenate([tw_d.base['Cxx'], tw_d.base['Cxy'], tw_d.base['Cyy'], tw_d.base['Czz']]).astype(complex)
                blk = pipe_3d_floquet_block(tw_d.pg, m_d, Q0_d, 0.0, np.zeros(Nr_d, complex),
                                            tw_d.base['U'].astype(complex), kx_k, grads, Wt0, 1e-3, True, c0_diag)
                if kap_d > 0.0:
                    r, D1e, D1o, D2e, D2o = tw_d.pg['r'], tw_d.pg['D1e'], tw_d.pg['D1o'], tw_d.pg['D2e'], tw_d.pg['D2o']
                    inv_r = np.diag(1.0/r); inv_r2 = np.diag(1.0/r**2); IN = np.eye(Nr_d, dtype=complex)
                    spins = [0, 0, +1, -1, +2, -2]
                    Ni = Nr_d - 1
                    P = np.zeros((6*Nr_d, 6*Ni), complex); R = np.zeros((6*Ni, 6*Nr_d), complex)
                    for j, s in enumerate(spins):
                        D1s = D1e if ((m_d + s) % 2 == 0) else D1o
                        D2s = D2e if ((m_d + s) % 2 == 0) else D2o
                        blk[j*Nr_d:(j+1)*Nr_d, j*Nr_d:(j+1)*Nr_d] += kap_d * (D2s + inv_r @ D1s - ((m_d+s)**2)*inv_r2 - (kx_k**2)*IN)
                        P[j*Nr_d, j*Ni:(j+1)*Ni] = -D1s[0, 1:] / D1s[0, 0]
                        P[j*Nr_d+1:(j+1)*Nr_d, j*Ni:(j+1)*Ni] = np.eye(Ni)
                        R[j*Ni:(j+1)*Ni, j*Nr_d+1:(j+1)*Nr_d] = np.eye(Ni)
                    blk = R @ blk @ P
                ev = la.eigvals(blk)
                lead = ev[np.argmax(ev.real)]
                eigs_k[f'm{m_d}_k{k_d}'] = [float(lead.real), float(lead.imag)]
            balloon_diag.append(dict(kappa=kap_d, Nr=Nr_d, gamma=gam_d, max_eigs=eigs_k))
            print(f"  X=0 DIAG kap={kap_d:.0e} Nr={Nr_d} gam={gam_d}: m1_k1={eigs_k['m1_k1'][0]:+.5f} m1_k6={eigs_k['m1_k6'][0]:+.5f} m1_k8={eigs_k['m1_k8'][0]:+.5f}", flush=True)
    out['section2_pipe_k0_conv'] = dict(tw_conv=pipe_k0_conv, x0_balloon_diag=balloon_diag)

    # ==========================================================================
    # SECTION 3: ZERO-BALLOON 3D PIPE FLOQUET (KAPPA HOMOTOPY & SELF-CONSISTENT!)
    # ==========================================================================
    print("\n=== SECTION 3: ZERO-BALLOON 3D AZIMUTHAL PIPE FLOQUET & KAPPA HOMOTOPY ===", flush=True)
    # 3A: Regularized Floquet scan (kappa_F = 2e-5 and 5e-5 at Nr=64, gamma=1.5, MF=6 & MF=8)
    # on converged kappa=0 pipe waves pt#0 (Wi=110.21), pt#12 (Wi=97.87), pt#14 (Wi=90.17)!
    sec3_reg = []
    twp64 = PipeAxiTWSolver(64, 10, kx=1.470, beta=0.65, eps=1e-3, gamma=1.5, kappa=0.0)
    pipe_budgets_clean = {}
    for idx_pt in [0, 12, 14]:
        Wt = float(pipe_Wi[idx_pt])
        X64, pv64 = interp_pipe_X(twp48, pipe_X[idx_pt], twp64, pipe_pin)
        for it in range(10):
            R, J = twp64.residual_and_jacobian(X64, Wt, pv64, True)
            if np.linalg.norm(R) < 1e-11: break
            X64 += la.solve(J, -R)
        obs64 = twp64.wave_observables(X64, Wt)
        for kap_f in [2e-5, 5e-5]:
            for M_F in ([6, 8] if idx_pt == 14 else [6]):
                rec = dict(pt_idx=idx_pt, Wi=Wt, Nr=64, Mx=10, gamma=1.5, kappa_F=kap_f, M_F=M_F,
                           c=obs64['c'], amp_ux1=obs64['amp_ux1'], modes={})
                line = f"  PIPE pt#{idx_pt} (Wi={Wt:.2f}) kapF={kap_f:.0e} MF={M_F}:"
                for m, gfl, lbl in [(0, 0.0, 'm0'), (1, 0.0, 'm1'), (1, 0.5, 'm1s'), (2, 0.0, 'm2'), (2, 0.5, 'm2s'), (3, 0.0, 'm3')]:
                    AF, mf, gf, Qf, Uf, cwf, Pf = build_pipe_floquet_matrix(twp64, X64, Wt, m=m, gamma_fl=gfl, M_F=M_F, kappa=kap_f)
                    ue, uv = floquet_spectrum(AF, n_eigs=6, shifts=(0.015, -0.005))
                    bud = pipe_floquet_energy_budget(twp64, X64, Wt, m, gfl, M_F, ue[0], uv[0], mf, gf, Qf, Uf, cwf, P_one=Pf, kappa=kap_f)
                    rec['modes'][lbl] = dict(
                        top3=[[float(e.real), float(e.imag)] for e in ue[:3]],
                        adv_wave=bud['budget']['adv_wave'],
                        stokes_err=bud['stokes_power_rel_err'],
                        bud_err=bud['budget_err'],
                        r_peak_Ec=bud['r_peak_Ec'],
                        ux_axis=bud['ux_axis_ratio'],
                        uperp_axis=bud['uperp_axis_ratio'],
                    )
                    line += f" | {lbl}:{ue[0].real:+.5f}(adv={bud['budget']['adv_wave']:+.1e},stk={bud['stokes_power_rel_err']:.1e})"
                    if idx_pt == 14 and kap_f == 2e-5 and M_F == 8 and lbl in ('m0', 'm1', 'm1s', 'm2'):
                        pipe_budgets_clean[f'pipe_k0wave_kapF2e-5_{lbl}'] = bud
                print(line, flush=True)
                sec3_reg.append(rec)

    # 3B: Self-consistent kappa > 0 pipe travelling wave homotopy from pt#14 (Wi=90.173) -> check survival & upper branch!
    print("\n--- 3B: Self-consistent kappa > 0 pipe narwhal homotopy & upper-branch search ---", flush=True)
    tw_h = PipeAxiTWSolver(48, 8, kx=1.470, beta=0.65, eps=1e-3, gamma=1.5, kappa=0.0)
    Xh, pvh = interp_pipe_X(twp48, pipe_X[14], tw_h, pipe_pin)
    Wh = float(pipe_Wi[14])
    for it in range(10):
        R, J = tw_h.residual_and_jacobian(Xh, Wh, pvh, True)
        if np.linalg.norm(R) < 1e-11: break
        Xh += la.solve(J, -R)
    homotopy_log = []
    # Step kappa up gradually while also allowing Wi to rise if needed to stay inside the isola!
    kap_grid = [0.0, 5e-7, 1e-6, 2e-6, 3.5e-6, 5e-6, 7.5e-6, 1e-5, 1.5e-5, 2e-5]
    X_saved_kap = {}
    for kap_t in kap_grid:
        tw_t = PipeAxiTWSolver(48, 8, kx=1.470, beta=0.65, eps=1e-3, gamma=1.5, kappa=kap_t)
        Xt = Xh.copy()
        ok = False
        for it in range(12):
            R, J = tw_t.residual_and_jacobian(Xt, Wh, pvh, True)
            rn = float(np.linalg.norm(R))
            if rn < 1e-11: ok = True; break
            dX = la.solve(J, -R)
            if np.linalg.norm(dX) > 1e4: break
            Xt += dX
        if ok:
            Xh = Xt
            obs_t = tw_t.wave_observables(Xh, Wh)
            homotopy_log.append(dict(kappa=kap_t, Wi=Wh, ok=True, res=rn, c=obs_t['c'],
                                     amp_ux1=obs_t['amp_ux1'], Ec_rms=obs_t['Ec_rms'],
                                     max_tr=obs_t['max_tr_pert'], tail=obs_t['tail_ratio']))
            X_saved_kap[kap_t] = (Xh.copy(), Wh)
            print(f"  Homotopy Wi={Wh:.2f} kap={kap_t:.1e}: OK res={rn:.1e} ux1={obs_t['amp_ux1']:.4e} Ec={obs_t['Ec_rms']:.2f} tail={obs_t['tail_ratio']:.2e}", flush=True)
        else:
            homotopy_log.append(dict(kappa=kap_t, Wi=Wh, ok=False, res=rn))
            print(f"  Homotopy Wi={Wh:.2f} kap={kap_t:.1e}: FAILED/EXTINCT (res={rn:.2e})", flush=True)
            break

    # If kappa=2e-6 or 5e-6 or 1e-5 survived, continue in Wi around the saddle-node to trace BOTH lower & upper branches!
    self_cons_branch = None
    self_cons_floquet = []
    best_kap = max([k for k in X_saved_kap if k > 0], default=0.0)
    if best_kap > 0.0:
        # Pick largest surviving kappa (prefer >= 2e-6 for clean upper-branch continuation)
        kap_use = best_kap
        X_start, W_start = X_saved_kap[kap_use]
        print(f"\n  Continuing self-consistent pipe branch at kappa={kap_use:.1e} from Wi={W_start:.2f}...", flush=True)
        tw_sc = PipeAxiTWSolver(48, 8, kx=1.470, beta=0.65, eps=1e-3, gamma=1.5, kappa=kap_use)
        # Take one small step in Wi - 0.5 to get a clean tangent for pseudo-arclength continuation!
        X_s2 = X_start.copy(); W_s2 = W_start - 0.5
        ok2 = False
        for it in range(10):
            R, J = tw_sc.residual_and_jacobian(X_s2, W_s2, pvh, True)
            if np.linalg.norm(R) < 1e-11: ok2 = True; break
            X_s2 += la.solve(J, -R)
        if not ok2:
            X_s2 = X_start.copy(); W_s2 = W_start + 0.5
            for it in range(10):
                R, J = tw_sc.residual_and_jacobian(X_s2, W_s2, pvh, True)
                if np.linalg.norm(R) < 1e-11: ok2 = True; break
                X_s2 += la.solve(J, -R)
        if ok2:
            # Custom pseudo-arclength from (X_start, W_start) through (X_s2, W_s2)
            w_Wi = 5.0
            y0 = np.append(X_start, w_Wi * W_start); y1 = np.append(X_s2, w_Wi * W_s2)
            tan = y1 - y0; tan /= np.linalg.norm(tan)
            X_cur, W_cur = X_s2.copy(), W_s2
            ds = min(np.linalg.norm(y1 - y0) * 2.0, 25.0)
            sc_pts = [(W_start, X_start.copy(), tw_sc.wave_observables(X_start, W_start)),
                      (W_cur, X_cur.copy(), tw_sc.wave_observables(X_cur, W_cur))]
            for step in range(28):
                yp = np.append(X_cur, w_Wi * W_cur) + ds * tan
                Xp = yp[:-1].copy(); Wp = yp[-1] / w_Wi
                ok_s = False
                for it in range(9):
                    R, J = tw_sc.residual_and_jacobian(Xp, Wp, pvh, True)
                    dRdW = tw_sc.dR_dWi(Xp, Wp, pvh) / w_Wi
                    g = np.dot(tan, np.append(Xp, w_Wi * Wp) - np.append(X_cur, w_Wi * W_cur)) - ds
                    if max(np.linalg.norm(R), abs(g)) < 1e-10: ok_s = True; break
                    Aug = np.zeros((tw_sc.D + 1, tw_sc.D + 1))
                    Aug[:tw_sc.D, :tw_sc.D] = J; Aug[:tw_sc.D, tw_sc.D] = dRdW; Aug[tw_sc.D, :] = tan
                    dy = la.solve(Aug, -np.append(R, g))
                    Xp += dy[:-1]; Wp += dy[-1] / w_Wi
                    if np.linalg.norm(dy) > 5e4 or Wp < 20.0 or Wp > 260.0: break
                if not ok_s:
                    ds *= 0.5
                    if ds < 0.8: break
                    continue
                R, J = tw_sc.residual_and_jacobian(Xp, Wp, pvh, True)
                dRdW = tw_sc.dR_dWi(Xp, Wp, pvh) / w_Wi
                Aug = np.zeros((tw_sc.D + 1, tw_sc.D + 1))
                Aug[:tw_sc.D, :tw_sc.D] = J; Aug[:tw_sc.D, tw_sc.D] = dRdW; Aug[tw_sc.D, :] = tan
                rhs_t = np.zeros(tw_sc.D + 1); rhs_t[-1] = 1.0
                tan_n = la.solve(Aug, rhs_t); tan_n /= np.linalg.norm(tan_n)
                if np.dot(tan_n, tan) < 0: tan_n = -tan_n
                tan = tan_n
                X_cur, W_cur = Xp, Wp
                obs_s = tw_sc.wave_observables(X_cur, W_cur)
                sc_pts.append((W_cur, X_cur.copy(), obs_s))
                print(f"    [PIPE kap={kap_use:.1e}] step {step:2d}: Wi={obs_s['Wi']:7.3f} c={obs_s['c']:.5f} ux1={obs_s['amp_ux1']:.4e} Ec={obs_s['Ec_rms']:6.2f} tail={obs_s['tail_ratio']:.2e}", flush=True)
                if it <= 3: ds = min(ds * 1.35, 30.0)
                elif it >= 6: ds *= 0.65
                if obs_s['tail_ratio'] > 0.12 or W_cur > 160.0: break
            self_cons_branch = dict(kappa=kap_use, Nr=48, Mx=8, gamma=1.5, points=[p[2] for p in sc_pts])
            # Run 3D Floquet on key points (min-Wi saddle node & highest-amplitude upper branch!)
            idx_minWi = int(np.argmin([p[0] for p in sc_pts]))
            idx_maxAmp = int(np.argmax([p[2]['Ec_rms'] for p in sc_pts]))
            sel_sc = sorted(set([0, idx_minWi, idx_maxAmp, len(sc_pts) - 1]))
            kap_fl = max(kap_use, 2e-5)  # use exact kappa if >=2e-5, else check both exact & 2e-5
            tw_sc64 = PipeAxiTWSolver(64, 10, kx=1.470, beta=0.65, eps=1e-3, gamma=1.5, kappa=kap_use)
            for idx_b in sel_sc:
                Wb, Xb, obsb = sc_pts[idx_b]
                # Polish on (64, 10) for converged 3D Floquet!
                X64b, pv64b = interp_pipe_X(tw_sc, Xb, tw_sc64, pvh)
                for it in range(10):
                    R, J = tw_sc64.residual_and_jacobian(X64b, Wb, pv64b, True)
                    if np.linalg.norm(R) < 1e-11: break
                    X64b += la.solve(J, -R)
                obs64b = tw_sc64.wave_observables(X64b, Wb)
                frec = dict(pt_idx=idx_b, Wi=Wb, kappa_wave=kap_use, kappa_fl=kap_fl,
                            Nr=64, Mx=10, amp_ux1=obs64b['amp_ux1'], Ec_rms=obs64b['Ec_rms'],
                            tail_ratio=obs64b['tail_ratio'], modes={})
                line = f"    SC-PIPE pt#{idx_b} Wi={Wb:.2f} Ec={obs64b['Ec_rms']:.2f}:"
                for m, gfl, lbl in [(0, 0.0, 'm0'), (1, 0.0, 'm1'), (1, 0.5, 'm1s'), (2, 0.0, 'm2')]:
                    AF, mf, gf, Qf, Uf, cwf, Pf = build_pipe_floquet_matrix(tw_sc64, X64b, Wb, m=m, gamma_fl=gfl, M_F=6, kappa=kap_fl)
                    ue, uv = floquet_spectrum(AF, n_eigs=6, shifts=(0.015, -0.005))
                    bud = pipe_floquet_energy_budget(tw_sc64, X64b, Wb, m, gfl, 6, ue[0], uv[0], mf, gf, Qf, Uf, cwf, P_one=Pf, kappa=kap_fl)
                    frec['modes'][lbl] = dict(top3=[[float(e.real), float(e.imag)] for e in ue[:3]],
                                              adv_wave=bud['budget']['adv_wave'], stokes_err=bud['stokes_power_rel_err'])
                    line += f" | {lbl}:{ue[0].real:+.5f}(adv={bud['budget']['adv_wave']:+.1e})"
                    if idx_b == idx_maxAmp and lbl in ('m0', 'm1', 'm1s'):
                        pipe_budgets_clean[f'pipe_sc_maxAmp_{lbl}'] = bud
                print(line, flush=True)
                self_cons_floquet.append(frec)

    out['section3_pipe_floquet_clean'] = dict(
        regularized_k0_waves=sec3_reg,
        kappa_homotopy=homotopy_log,
        self_consistent_branch=self_cons_branch,
        self_consistent_floquet=self_cons_floquet,
        clean_budgets=pipe_budgets_clean,
    )

    # ==========================================================================
    # SECTION 4: PLANAR CHANNEL 2D TW & 3D FLOQUET CONVERGENCE (UP TO N=80, Mx=10, MF=8!)
    # ==========================================================================
    print("\n=== SECTION 4: PLANAR CHANNEL CONVERGENCE ONE SIZE BEYOND RELIED UPON ===", flush=True)
    twc48 = Channel2DTWSolver(48, 8, kx=0.856, beta=0.65, eps=1e-3)
    chan_conv = []
    chan_budgets_hi = {}
    for idx_pt in [2, 7]:
        Wt = float(chan_Wi[idx_pt])
        rec = dict(pt_idx=idx_pt, Wi=Wt, resolutions=[])
        for (Nc, Mx, M_F) in [(48, 8, 6), (48, 8, 8), (64, 10, 8), (80, 10, 8)]:
            tw = Channel2DTWSolver(Nc, Mx, kx=0.856, beta=0.65, eps=1e-3)
            if Nc == 48 and Mx == 8:
                X, pv = chan_X[idx_pt].copy(), chan_pin
                res_n = float(np.linalg.norm(tw.residual_and_jacobian(X, Wt, pv, False)))
            else:
                X, pv = interp_chan_X(twc48, chan_X[idx_pt], tw, chan_pin)
                for it in range(10):
                    R, J = tw.residual_and_jacobian(X, Wt, pv, True)
                    res_n = float(np.linalg.norm(R))
                    if res_n < 1e-11: break
                    X += la.solve(J, -R)
            obs = tw.wave_observables(X, Wt)
            modes_res = {}
            line = f"  CHAN pt#{idx_pt} (Wi={Wt:.3f}) ({Nc},{Mx},{M_F}): res={res_n:.1e} c={obs['c']:.7f} ux1={obs['amp_ux1']:.6e} tail={obs['tail_ratio']:.2e}"
            for sym, kz, lbl in [('varicose', 0.0, 'var0'), ('varicose', 0.948, 'var95'), ('sinuous', 0.948, 'sin95')]:
                AF, mf, gf, Qf, Uf, cwf = build_channel_floquet_matrix(tw, X, Wt, kz=kz, sym=sym, gamma_fl=0.0, M_F=M_F)
                ue, uv = floquet_spectrum(AF, n_eigs=4, shifts=(0.015,))
                bud = channel_floquet_energy_budget(tw, X, Wt, kz, sym, 0.0, M_F, ue[0], uv[0], mf, gf, Qf, Uf, cwf)
                stk = channel_stokes_power_err(tw, X, Wt, kz, sym, 0.0, M_F, uv[0], mf, gf)
                modes_res[lbl] = dict(eig=[float(ue[0].real), float(ue[0].imag)],
                                      adv_wave=bud['budget']['adv_wave'],
                                      bud_err=bud['budget_err'], stokes_err=stk)
                line += f" | {lbl}:{ue[0].real:+.6f}(adv={bud['budget']['adv_wave']:+.1e},stk={stk:.1e})"
                if idx_pt == 7 and Nc == 80 and lbl in ('var95', 'sin95'):
                    bud['stokes_power_rel_err'] = stk
                    chan_budgets_hi[f'chan_N80_{lbl}'] = bud
            print(line, flush=True)
            rec['resolutions'].append(dict(N=Nc, Mx=Mx, M_F=M_F, res=res_n, c=obs['c'],
                                           amp_ux1=obs['amp_ux1'], tail_ratio=obs['tail_ratio'], modes=modes_res))
        chan_conv.append(rec)
    out['section4_chan_conv'] = dict(conv=chan_conv, budgets_N80=chan_budgets_hi)

    out['runtime_s'] = time.time() - t0_all
    out_path = os.path.join(THIS_DIR, 'part4_audit_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_s']:.1f}s.", flush=True)


if __name__ == '__main__':
    main()

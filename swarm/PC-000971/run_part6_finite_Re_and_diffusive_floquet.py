"""
Part 6 of PC-000971 (Extended Revision Analysis):
  1. Self-consistent diffusive (kappa = 3e-6) axisymmetric sPTT pipe travelling-wave branch
     at Burns et al.'s (arXiv:2612.05864) parameters (beta = 0.50, eps = 1e-3, kx = 1.0,
     Re = 0) from Wi_c = 164.93 down to Wi = 120.0 (amp_ux1 = 3.58e-3, matching the 3D-unstable
     channel wave amplitude), with radial convergence (Nr = 48 -> 64, Mx = 10) and exact
     matched-kappa (kappa_F = kappa = 3e-6) zero-balloon 3D azimuthal Floquet stability
     (m = 0, 1, 2, 3; gamma_fl = 0 and 0.5) plus Frobenius polymer-stretch energy budgets.
  2. Exact finite-Re axisymmetric pipe third-order Stuart-Landau bifurcation analysis
     along Skene et al.'s (arXiv:2611.14104, Fig. 5a) continuous (Wi, Re) neutral curve
     (Re in [0, 50]) for sPTT (eps = 1e-3, beta = 0.65 and beta = 0.50), exposing a finite-Re
     tricritical crossover from supercritical (Re >= 12-17) to subcritical (Re -> 0), plus a
     Giesekus mobility (alpha_G) sweep at Re = 0.

Outputs: part6_results.json (in the same directory as this script).
"""
import os, sys, json, time
import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)

from visco_core import pipe_grid, laminar_base, pipe_axi_linear, PipeAxiTWSolver, build_pipe_floquet_matrix
from run_part2_wnl import pipe_axi_quad_N_model
from run_part3_tw_floquet import floquet_spectrum
from run_part4_convergence_and_kappa import interp_pipe_X
from run_part5_burns_and_wnl_comparison import (
    diffusive_pipe_laminar_sPTT, stuart_landau_pipe_dense
)
from energy_budget import pipe_floquet_energy_budget


# ==============================================================================
# 1. SELF-CONSISTENT DIFFUSIVE PIPE TRAVELLING-WAVE SOLVER
# ==============================================================================
class SelfConsistentDiffusivePipeTWSolver(PipeAxiTWSolver):
    """Exact Re=0 sPTT axisymmetric pipe TW solver using the self-consistent diffusive base flow."""
    def _ensure_linear_cache(self, Wi):
        if self._cache_Wi is not None and abs(Wi - self._cache_Wi) < 1e-15:
            return
        self._cache_Wi = Wi
        self.L_ops = {}
        self.U_maps = {}
        base = diffusive_pipe_laminar_sPTT(self.pg, Wi, self.beta, self.eps, self.kappa, bc='neumann')
        self.base = base
        for n in range(0, self.Mx + 1):
            Ln, umap_n, _ = pipe_axi_linear(self.pg, n * self.kx, Wi, self.beta, model='sPTT',
                                            eps=self.eps, base=base, kappa=self.kappa)
            self.L_ops[n] = Ln
            self.U_maps[n] = umap_n
            if n > 0:
                self.U_maps[-n] = (np.conj(umap_n[0]), np.conj(umap_n[1]))


# ==============================================================================
# 2. EXACT FINITE-Re AXISYMMETRIC PIPE STUART-LANDAU SOLVER (sPTT)
# ==============================================================================
def pipe_axi_finite_Re_ops(pg, kx_n, Wi, beta, Re, eps=1e-3, base=None):
    """Full 7N generalized EVP matrices (L, M) for [ur, ux, p, cxx, cxr, crr, ctt] at finite Re."""
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    N = pg['Nr']
    inv_r = np.diag(1.0 / r); inv_r2 = np.diag(1.0 / r**2); I = np.eye(N, dtype=complex)
    ikx = 1j * kx_n * I
    if base is None:
        base = laminar_base(r, Wi, beta, 'sPTT', eps=eps)
    U, Up = base['U'], base['Up']
    Cxx, Cxr, Crr, Ctt, f0 = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz'], base['f0']
    dCxx, dCxr, dCrr, dCtt = D1e @ Cxx, D1o @ Cxr, D1e @ Crr, D1e @ Ctt
    Lap0 = D2e + inv_r @ D1e - (kx_n**2) * I
    Lap1 = D2o + inv_r @ D1o - inv_r2 - (kx_n**2) * I
    fac = (1.0 - beta) / Wi

    L = np.zeros((7 * N, 7 * N), dtype=complex)
    M = np.zeros((7 * N, 7 * N), dtype=complex)

    M[0:N, 0:N] = Re * I
    L[0:N, 0:N] = beta * Lap1 - np.diag(Re * 1j * kx_n * U)
    L[0:N, 2*N:3*N] = -D1e
    L[0:N, 4*N:5*N] = fac * ikx
    L[0:N, 5*N:6*N] = fac * (D1e + inv_r)
    L[0:N, 6*N:7*N] = -fac * inv_r

    M[N:2*N, N:2*N] = Re * I
    L[N:2*N, 0:N] = -np.diag(Re * Up)
    L[N:2*N, N:2*N] = beta * Lap0 - np.diag(Re * 1j * kx_n * U)
    L[N:2*N, 2*N:3*N] = -ikx
    L[N:2*N, 3*N:4*N] = fac * ikx
    L[N:2*N, 4*N:5*N] = fac * (D1o + inv_r)

    if abs(kx_n) < 1e-14:
        L[0:N, :] = 0.0; M[0:N, :] = 0.0; L[0:N, 0:N] = I
        L[2*N:3*N, :] = 0.0; M[2*N:3*N, :] = 0.0; L[2*N:3*N, 2*N:3*N] = I
    else:
        L[2*N:3*N, 0:N] = D1o + inv_r
        L[2*N:3*N, N:2*N] = ikx

    L[0, :] = 0.0; M[0, :] = 0.0; L[0, 0] = 1.0
    L[N, :] = 0.0; M[N, :] = 0.0; L[N, N] = 1.0

    for j in range(4):
        idx = (3 + j) * N
        M[idx:idx+N, idx:idx+N] = I
        L[idx:idx+N, idx:idx+N] = np.diag(-1j * kx_n * U - f0 / Wi)
    L[3*N:4*N, 4*N:5*N] += np.diag(2.0 * Up)
    L[4*N:5*N, 5*N:6*N] += np.diag(Up)
    CmI = [Cxx - 1.0, Cxr, Crr - 1.0, Ctt - 1.0]
    for j in range(4):
        for ti in (0, 2, 3):
            if np.any(CmI[j] != 0.0):
                L[(3+j)*N:(4+j)*N, (3+ti)*N:(4+ti)*N] -= np.diag((eps / Wi) * CmI[j])
    L[3*N:4*N, 0:N] += -np.diag(dCxx)
    L[3*N:4*N, N:2*N] += 2.0 * (np.diag(Cxx) @ ikx + np.diag(Cxr) @ D1e)
    L[4*N:5*N, 0:N] += -np.diag(dCxr) + np.diag(Cxx) @ ikx + np.diag(Cxr) @ D1o
    L[4*N:5*N, N:2*N] += np.diag(Cxr) @ ikx + np.diag(Crr) @ D1e
    L[5*N:6*N, 0:N] += -np.diag(dCrr) + 2.0 * (np.diag(Cxr) @ ikx + np.diag(Crr) @ D1o)
    L[6*N:7*N, 0:N] += -np.diag(dCtt) + 2.0 * (np.diag(Ctt) @ inv_r)
    return L, M, base


def pipe_axi_finite_Re_quad(qa, kxa, qb, kxb, pg, Wi, Re, eps=1e-3):
    N = pg['Nr']; D1e, D1o = pg['D1e'], pg['D1o']
    ura, uxa = qa[0:N], qa[N:2*N]
    urb, uxb = qb[0:N], qb[N:2*N]
    nr = -Re * (ura * (D1o @ urb) + 1j * kxb * uxa * urb)
    nx = -Re * (ura * (D1e @ uxb) + 1j * kxb * uxa * uxb)
    nr[0] = 0.0; nx[0] = 0.0
    if abs(kxa + kxb) < 1e-14:
        nr[:] = 0.0
    np_vec = np.zeros(N, dtype=complex)
    nc = pipe_axi_quad_N_model(qa[3*N:7*N], kxa, qb[3*N:7*N], kxb, ura, uxa, pg, Wi, 'sPTT', eps)
    return np.concatenate([nr, nx, np_vec, nc])


def stuart_landau_pipe_finite_Re(Nr, kx, beta, Re, eps=1e-3, Wi_br=(25.0, 125.0), gamma=2.2):
    pg = pipe_grid(Nr, gamma=gamma); N = Nr
    def lead(Wi):
        L, M, b = pipe_axi_finite_Re_ops(pg, kx, Wi, beta, Re, eps)
        ev = la.eigvals(L, M); ev = ev[np.isfinite(ev)]
        cm = [e for e in ev if abs(e.imag + kx * b['U'][-1]) < 0.25 and e.real < 0.5]
        return float(max(e.real for e in cm))
    Wi_c = float(brentq(lead, Wi_br[0], Wi_br[1], xtol=1e-7))
    L1, M1, b = pipe_axi_finite_Re_ops(pg, kx, Wi_c, beta, Re, eps)
    ev, vec = la.eig(L1, M1)
    cm_idx = [i for i, e in enumerate(ev) if np.isfinite(e) and abs(e.imag + kx * b['U'][-1]) < 0.25 and e.real < 0.5]
    idx = max(cm_idx, key=lambda i: ev[i].real)
    lam1 = ev[idx]; q1 = vec[:, idx]
    ux1 = q1[N:2*N]; q1 = q1 / ux1[np.argmax(np.abs(ux1))]

    ev_l, vec_l = la.eig(L1.conj().T, M1.conj().T)
    fin_l = [i for i, e in enumerate(ev_l) if np.isfinite(e)]
    il = min(fin_l, key=lambda i: abs(ev_l[i] - np.conj(lam1)))
    q1_dag = vec_l[:, il]
    q1_dag = q1_dag / np.conj(np.vdot(q1_dag, M1 @ q1))

    L0, M0, _ = pipe_axi_finite_Re_ops(pg, 0.0, Wi_c, beta, Re, eps, base=b)
    rhs20 = (pipe_axi_finite_Re_quad(q1, kx, np.conj(q1), -kx, pg, Wi_c, Re, eps)
             + pipe_axi_finite_Re_quad(np.conj(q1), -kx, q1, kx, pg, Wi_c, Re, eps))
    q20 = la.solve(-L0, rhs20).real.astype(complex)

    L2, M2, _ = pipe_axi_finite_Re_ops(pg, 2.0 * kx, Wi_c, beta, Re, eps, base=b)
    rhs22 = pipe_axi_finite_Re_quad(q1, kx, q1, kx, pg, Wi_c, Re, eps)
    q22 = la.solve(2.0 * lam1 * M2 - L2, rhs22)

    F20 = (pipe_axi_finite_Re_quad(q1, kx, q20, 0.0, pg, Wi_c, Re, eps)
           + pipe_axi_finite_Re_quad(q20, 0.0, q1, kx, pg, Wi_c, Re, eps))
    F22 = (pipe_axi_finite_Re_quad(np.conj(q1), -kx, q22, 2.0 * kx, pg, Wi_c, Re, eps)
           + pipe_axi_finite_Re_quad(q22, 2.0 * kx, np.conj(q1), -kx, pg, Wi_c, Re, eps))
    c3m = np.vdot(q1_dag, F20); c3h = np.vdot(q1_dag, F22); c3 = c3m + c3h
    return dict(Nr=Nr, Re=Re, beta=beta, kx=kx, eps=eps, Wi_c=Wi_c,
                c3=[float(c3.real), float(c3.imag)],
                c3_mean=[float(c3m.real), float(c3m.imag)],
                c3_harm=[float(c3h.real), float(c3h.imag)],
                bifurcation='SUBCRITICAL' if c3.real > 0 else 'SUPERCRITICAL')


def run_section1():
    print("=== SECTION 1: SELF-CONSISTENT DIFFUSIVE PIPE TW & 3D FLOQUET (beta=0.50, kap=3e-6) ===", flush=True)
    kx, beta, eps, kappa, gamma = 1.0, 0.50, 1e-3, 3e-6, 1.5
    tw48 = SelfConsistentDiffusivePipeTWSolver(48, 10, kx, beta, eps, gamma=gamma, kappa=kappa)
    tw64 = SelfConsistentDiffusivePipeTWSolver(64, 10, kx, beta, eps, gamma=gamma, kappa=kappa)

    # 1A: X=0 zero-balloon check at kappa=3e-6, Nr=48, gamma=1.5, Wi=140
    tw48._ensure_linear_cache(140.0)
    Xzero = np.zeros(tw48.D); Xzero[-1] = 1.69
    x0_check = {}
    for m_t in [0, 1, 2, 3]:
        AF, *_ = build_pipe_floquet_matrix(tw48, Xzero, 140.0, m=m_t, gamma_fl=0.0, M_F=6, kappa=kappa)
        ev, _ = floquet_spectrum(AF, n_eigs=4, shifts=(0.005,))
        x0_check[f'm{m_t}'] = [float(ev[0].real), float(ev[0].imag)]
        print(f"  X=0 balloon check (kap=3e-6, Nr=48, MF=6) m={m_t}: {ev[0].real:+.6f}{ev[0].imag:+.6f}i", flush=True)

    # 1B: Seed at Wi_c = 164.93073 with exact WNL seeds at Wi0=164.4 and Wi1=163.8, then step down to Wi=120.0
    Wi_c = 164.93073
    tw48._ensure_linear_cache(Wi_c)
    D1e, D1o = tw48.pg['D1e'], tw48.pg['D1o']
    Ni = 47
    P = np.zeros((4*48, 4*Ni), complex); R = np.zeros((4*Ni, 4*48), complex)
    for j, D1j in enumerate([D1e, D1o, D1e, D1e]):
        P[j*48, j*Ni:(j+1)*Ni] = -D1j[0, 1:] / D1j[0, 0]
        P[j*48+1:(j+1)*48, j*Ni:(j+1)*Ni] = np.eye(Ni)
        R[j*Ni:(j+1)*Ni, j*48+1:(j+1)*48] = np.eye(Ni)
    ev, vec = la.eig(R @ tw48.L_ops[1] @ P)
    cm = [i for i, e in enumerate(ev) if abs(e.imag + kx * tw48.base['U'][-1]) < 0.15]
    idx = max(cm, key=lambda i: ev[i].real)
    lam1 = ev[idx]; q1 = P @ vec[:, idx]
    ux1_raw = tw48.U_maps[1][1] @ q1; q1 = q1 / ux1_raw[np.argmax(np.abs(ux1_raw))]
    pin48 = q1 / np.linalg.norm(q1); c0 = float(-lam1.imag / kx)
    ur1, ux1 = tw48.U_maps[1][0] @ q1, tw48.U_maps[1][1] @ q1
    q20 = P @ la.solve(-(R @ tw48.L_ops[0] @ P), R @ (
        pipe_axi_quad_N_model(q1, kx, np.conj(q1), -kx, ur1, ux1, tw48.pg, Wi_c, 'sPTT', eps) +
        pipe_axi_quad_N_model(np.conj(q1), -kx, q1, kx, np.conj(ur1), np.conj(ux1), tw48.pg, Wi_c, 'sPTT', eps))).real.astype(complex)
    q22 = P @ la.solve(2*lam1*np.eye(4*Ni) - (R @ tw48.L_ops[2] @ P), R @ pipe_axi_quad_N_model(q1, kx, q1, kx, ur1, ux1, tw48.pg, Wi_c, 'sPTT', eps))

    def wnl_seed(Wi_target):
        A_est = np.sqrt(-5.2084e-6 * (Wi_target - Wi_c) / 91.5)
        Q0 = {n: np.zeros(tw48.N4, complex) for n in range(-10, 11)}
        Q0[0] = (A_est**2) * q20; Q0[1] = A_est * q1; Q0[-1] = np.conj(Q0[1])
        Q0[2] = (A_est**2) * q22; Q0[-2] = np.conj(Q0[2])
        return tw48.pack(Q0, c0 - 237.3 * (A_est**2) / kx)

    def polish_fixed_Wi(solver, X_init, Wi_t, pin):
        X = X_init.copy()
        rn = 1.0
        for _ in range(12):
            Res, Jac = solver.residual_and_jacobian(X, Wi_t, pin, True)
            rn = float(np.linalg.norm(Res))
            if rn < 1e-11:
                break
            X += la.solve(Jac, -Res)
        return X, rn

    Wi_seq = [164.4, 163.8, 162.5, 160.0, 156.0, 150.0, 140.0, 130.0, 120.0]
    branch_pts = []
    saved = {}
    X_prev, W_prev = None, None
    X_curr, W_curr = None, None
    for idx_w, Wi_t in enumerate(Wi_seq):
        if idx_w <= 1:
            X_init = wnl_seed(Wi_t)
        else:
            X_init = X_curr + (Wi_t - W_curr) / (W_curr - W_prev) * (X_curr - X_prev)
        X, rn = polish_fixed_Wi(tw48, X_init, Wi_t, pin48)
        obs = tw48.wave_observables(X, Wi_t)
        assert obs['amp_ux1'] > 2e-4 and rn < 1e-9, f"Failed nontrivial solve at Wi={Wi_t}: ux1={obs['amp_ux1']}, rn={rn}"
        branch_pts.append(dict(Nr=48, Mx=10, Wi=Wi_t, res=rn, c=obs['c'], amp_ux1=obs['amp_ux1'],
                               Ec_rms=obs['Ec_rms'], tail_ratio=obs['tail_ratio']))
        print(f"  Branch Nr=48 Wi={Wi_t:5.1f}: ||R||={rn:.1e} c={obs['c']:.6f} ux1={obs['amp_ux1']:.4e} Ec={obs['Ec_rms']:.2f} tail={obs['tail_ratio']:.2e}", flush=True)
        if Wi_t in (140.0, 120.0):
            saved[Wi_t] = (X.copy(), obs)
        X_prev, W_prev = X_curr, W_curr
        X_curr, W_curr = X.copy(), Wi_t

    # 1C: Polish Wi=140 and Wi=120 at Nr=64, Mx=10 (radial conv check) and run matched-kappa 3D Floquet at Nr=48 (M_F=6)
    floquet_res = {}
    for Wi_t in [140.0, 120.0]:
        X48, obs48 = saved[Wi_t]
        X64, pin64 = interp_pipe_X(tw48, X48, tw64, pin48)
        X64, rn64 = polish_fixed_Wi(tw64, X64, Wi_t, pin64)
        obs64 = tw64.wave_observables(X64, Wi_t)
        assert obs64['amp_ux1'] > 1e-3 and rn64 < 1e-10
        print(f"\n  Polished Nr=64 Wi={Wi_t:.1f}: ||R||={rn64:.1e} c={obs64['c']:.7f} (Nr=48: {obs48['c']:.7f}) "
              f"ux1={obs64['amp_ux1']:.5e} (Nr=48: {obs48['amp_ux1']:.5e}) tail={obs64['tail_ratio']:.2e}", flush=True)
        modes_out = []
        for m_t, gfl in [(0, 0.0), (1, 0.0), (1, 0.5), (2, 0.0), (3, 0.0)]:
            AF, modes, grads, Q_eff, Uhat, cw, P1 = build_pipe_floquet_matrix(tw48, X48, Wi_t, m=m_t, gamma_fl=gfl, M_F=6, kappa=kappa)
            ue, uv = floquet_spectrum(AF, n_eigs=4, shifts=(0.005,))
            bud = pipe_floquet_energy_budget(tw48, X48, Wi_t, m_t, gfl, 6, ue[0], uv[0], modes, grads, Q_eff, Uhat, cw, P_one=P1)
            rec = dict(Nr_fl=48, m=m_t, gamma_fl=gfl, M_F=6, mu=[float(ue[0].real), float(ue[0].imag)],
                       adv_wave=bud['budget']['adv_wave'], budget_err=bud['budget_err'],
                       stretch_wave_mean=bud['budget']['stretch_wave_mean'],
                       relax_linear=bud['budget']['relax_linear'],
                       relax_trace_fb=bud['budget']['relax_trace_fb'],
                       ux_axis_ratio=bud['ux_axis_ratio'])
            modes_out.append(rec)
            print(f"    Nr=48 m={m_t} g={gfl:.1f}: mu={ue[0].real:+.6f}{ue[0].imag:+.5f}i | adv={rec['adv_wave']:+.2e} "
                  f"bud_err={rec['budget_err']:.2e} str_mean={rec['stretch_wave_mean']:+.4f} ux_ax={rec['ux_axis_ratio']:.2e}", flush=True)

        floquet_res[f'Wi{int(Wi_t)}'] = dict(
            Wi=Wi_t, obs_Nr48=dict(c=obs48['c'], amp_ux1=obs48['amp_ux1'], Ec_rms=obs48['Ec_rms'], tail_ratio=obs48['tail_ratio']),
            obs_Nr64=dict(res=rn64, c=obs64['c'], amp_ux1=obs64['amp_ux1'], Ec_rms=obs64['Ec_rms'], tail_ratio=obs64['tail_ratio']),
            floquet_modes=modes_out
        )
    return dict(x0_balloon_check=x0_check, branch_Nr48=branch_pts, floquet_res=floquet_res)


def run_section2():
    print("\n=== SECTION 2: FINITE-Re sPTT PIPE WNL TRICRITICAL CROSSOVER ===", flush=True)
    fin_re = {'beta065': [], 'beta050': [], 'Re20_conv': [], 'giesekus_alphaG': [], 'giesekus_aG3e4_conv': []}

    for Re_v, br in [(0.0, (95, 125)), (0.01, (95, 125)), (0.1, (95, 125)), (1.0, (90, 120)),
                     (5.0, (80, 110)), (10.0, (65, 95)), (15.0, (55, 85)), (20.0, (48, 75)), (50.0, (30, 60))]:
        r = stuart_landau_pipe_finite_Re(64, 1.47, 0.65, Re_v, eps=1e-3, Wi_br=br)
        fin_re['beta065'].append(r)
        print(f"  sPTT b=0.65 Re={Re_v:5.2f}: Wi_c={r['Wi_c']:7.3f} c3={r['c3'][0]:+9.3f} (m={r['c3_mean'][0]:+8.3f}, h={r['c3_harm'][0]:+8.3f}) {r['bifurcation']}", flush=True)

    for Nr_c in [48, 64, 80]:
        r = stuart_landau_pipe_finite_Re(Nr_c, 1.47, 0.65, 20.0, eps=1e-3, Wi_br=(50, 72))
        fin_re['Re20_conv'].append(r)
        print(f"  CONV Re=20 b=0.65 Nr={Nr_c}: Wi_c={r['Wi_c']:.6f} c3={r['c3'][0]:+.5f} {r['bifurcation']}", flush=True)

    for Re_v, br in [(0.0, (85, 115)), (0.01, (85, 115)), (1.0, (80, 110)), (10.0, (60, 90)),
                     (15.0, (52, 82)), (20.0, (45, 75)), (50.0, (30, 60))]:
        r = stuart_landau_pipe_finite_Re(64, 1.00, 0.50, Re_v, eps=1e-3, Wi_br=br)
        fin_re['beta050'].append(r)
        print(f"  sPTT b=0.50 Re={Re_v:5.2f}: Wi_c={r['Wi_c']:7.3f} c3={r['c3'][0]:+9.3f} (m={r['c3_mean'][0]:+8.3f}, h={r['c3_harm'][0]:+8.3f}) {r['bifurcation']}", flush=True)

    for beta_v, aG, kx_v, br in [
        (0.50, 3e-4, 0.60, (55, 95)), (0.50, 1e-3, 1.0484, (35, 70)), (0.50, 3e-3, 1.70, (30, 65)),
        (0.65, 3e-4, 0.80, (55, 95)), (0.65, 1e-3, 1.40, (45, 80)),
    ]:
        r = stuart_landau_pipe_dense(80, kx_v, beta_v, 'Giesekus', alpha_G=aG, Wi_bracket=br)
        fin_re['giesekus_alphaG'].append(r)
        print(f"  Gies b={beta_v:.2f} aG={aG:.0e} kx={kx_v:.4f}: Wi_c={r['Wi_c']:7.3f} c3={r['c3'][0]:+9.3f} (m={r['c3_mean'][0]:+8.3f}, h={r['c3_harm'][0]:+8.3f}) {r['bifurcation']}", flush=True)

    for Nr_c in [48, 64, 80, 96]:
        r = stuart_landau_pipe_dense(Nr_c, 0.80, 0.65, 'Giesekus', alpha_G=3e-4, Wi_bracket=(55, 95))
        fin_re['giesekus_aG3e4_conv'].append(r)
        print(f"  CONV Gies b=0.65 aG=3e-4 Nr={Nr_c}: Wi_c={r['Wi_c']:.7f} c3={r['c3'][0]:+.5f} {r['bifurcation']}", flush=True)
    return fin_re


def main():
    t0 = time.time()
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if mode == '--sec1':
        sec1 = run_section1()
        with open(os.path.join(THIS_DIR, '.part6_sec1.json'), 'w') as f:
            json.dump(sec1, f, indent=2)
        return
    if mode == '--sec2':
        sec2 = run_section2()
        with open(os.path.join(THIS_DIR, '.part6_sec2.json'), 'w') as f:
            json.dump(sec2, f, indent=2)
        return
    if mode == '--merge':
        s1 = json.load(open(os.path.join(THIS_DIR, '.part6_sec1.json')))
        s2 = json.load(open(os.path.join(THIS_DIR, '.part6_sec2.json')))
        out = dict(section1_selfconsistent_diffusive_pipe=s1, section2_finite_Re_and_alphaG=s2)
        out_path = os.path.join(THIS_DIR, 'part6_results.json')
        with open(out_path, 'w') as f:
            json.dump(out, f, indent=2)
        os.remove(os.path.join(THIS_DIR, '.part6_sec1.json'))
        os.remove(os.path.join(THIS_DIR, '.part6_sec2.json'))
        print(f"Merged into {out_path}.", flush=True)
        return
    out = dict(
        section1_selfconsistent_diffusive_pipe=run_section1(),
        section2_finite_Re_and_alphaG=run_section2(),
        runtime_s=time.time() - t0
    )
    out_path = os.path.join(THIS_DIR, 'part6_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_s']:.1f}s.", flush=True)


if __name__ == '__main__':
    main()

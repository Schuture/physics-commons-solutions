"""
Part 2 of PC-000971: Exact 3rd-order Weakly Nonlinear Stuart-Landau Bifurcation Analysis
at Re=0 for:
  - Circular pipe (axisymmetric m=0) sPTT & Giesekus centre modes
  - Planar channel (2D kz=0 varicose) sPTT & Giesekus centre modes

Determines rigorously whether the primary purely elastic bifurcation is SUBCRITICAL (Re(c3) > 0)
or SUPERCRITICAL (Re(c3) < 0), decomposes c3 = c3_mean + c3_harm, maps sub/supercriticality
across beta and kx, and provides radial resolution convergence tables (Nr = 48, 64, 80, 96, 120).

Outputs: submission/PC-000971/part2_wnl_results.json
"""
import os, sys, json, time
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from visco_core import (
    pipe_grid, channel_half_grid, laminar_base,
    pipe_axi_linear, pipe_axi_quad_N
)


def pipe_axi_quad_N_model(qa, kxa, qb, kxb, ur_a, ux_a, pg, Wi, model='sPTT', eps=1e-3, alpha_G=0.0):
    if model == 'sPTT':
        return pipe_axi_quad_N(qa, kxa, qb, kxb, ur_a, ux_a, pg, Wi, eps)
    r, D1e, D1o = pg['r'], pg['D1e'], pg['D1o']
    N = pg['Nr']
    qxx_a, qxr_a, qrr_a, qtt_a = qa[0:N], qa[N:2*N], qa[2*N:3*N], qa[3*N:4*N]
    qxx_b, qxr_b, qrr_b, qtt_b = qb[0:N], qb[N:2*N], qb[2*N:3*N], qb[3*N:4*N]
    Grr = D1o @ ur_a; Grx = D1e @ ux_a; Gtt = ur_a / r
    Gxr = 1j * kxa * ur_a; Gxx = 1j * kxa * ux_a
    cg = -alpha_G / Wi
    out_xx = -(ur_a * (D1e @ qxx_b) + 1j * kxb * ux_a * qxx_b) + 2.0 * (qxx_b * Gxx + qxr_b * Grx) + cg * (qxx_a * qxx_b + qxr_a * qxr_b)
    out_xr = -(ur_a * (D1o @ qxr_b) + 1j * kxb * ux_a * qxr_b) + qxx_b * Gxr + qxr_b * (Gxx + Grr) + qrr_b * Grx + cg * (qxx_a * qxr_b + qxr_a * qrr_b)
    out_rr = -(ur_a * (D1e @ qrr_b) + 1j * kxb * ux_a * qrr_b) + 2.0 * (qxr_b * Gxr + qrr_b * Grr) + cg * (qxr_a * qxr_b + qrr_a * qrr_b)
    out_tt = -(ur_a * (D1e @ qtt_b) + 1j * kxb * ux_a * qtt_b) + 2.0 * (qtt_b * Gtt) + cg * (qtt_a * qtt_b)
    return np.concatenate([out_xx, out_xr, out_rr, out_tt])


def stuart_landau_pipe(Nr, kx, beta, model='sPTT', eps=1e-3, alpha_G=0.0, Wi_bracket=(40.0, 220.0), gamma=2.2):
    pg = pipe_grid(Nr, gamma=gamma)
    def growth(Wi):
        A, _, b = pipe_axi_linear(pg, kx, Wi, beta, model=model, eps=eps, alpha_G=alpha_G)
        ev, _ = spla.eigs(A, k=4, sigma=0.005 - kx * b['U'][-1] * 1j)
        return float(np.max(ev.real))

    Wi_c = brentq(growth, Wi_bracket[0], Wi_bracket[1], xtol=1e-9)
    A1, (Ur1_m, Ux1_m), b = pipe_axi_linear(pg, kx, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G)
    ev, vec = spla.eigs(A1, k=4, sigma=0.002 - kx * b['U'][-1] * 1j)
    idx = np.argmax(ev.real); lam1 = ev[idx]; q1 = vec[:, idx]
    ux1_raw = Ux1_m @ q1
    q1 = q1 / ux1_raw[np.argmax(np.abs(ux1_raw))]
    ur1, ux1 = Ur1_m @ q1, Ux1_m @ q1

    ev_l, vec_l = spla.eigs(A1.conj().T, k=4, sigma=np.conj(lam1))
    q1_dag = vec_l[:, np.argmin(np.abs(ev_l - np.conj(lam1)))]
    q1_dag = q1_dag / np.conj(np.vdot(q1_dag, q1))

    dW = 1e-4 * Wi_c
    Ap, *_ = pipe_axi_linear(pg, kx, Wi_c + dW, beta, model=model, eps=eps, alpha_G=alpha_G)
    Am, *_ = pipe_axi_linear(pg, kx, Wi_c - dW, beta, model=model, eps=eps, alpha_G=alpha_G)
    sigma_1 = np.vdot(q1_dag, ((Ap - Am) / (2.0 * dW)) @ q1)

    A0, (Ur0_m, Ux0_m), _ = pipe_axi_linear(pg, 0.0, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G, base=b)
    rhs20 = (pipe_axi_quad_N_model(q1, kx, np.conj(q1), -kx, ur1, ux1, pg, Wi_c, model, eps, alpha_G)
             + pipe_axi_quad_N_model(np.conj(q1), -kx, q1, kx, np.conj(ur1), np.conj(ux1), pg, Wi_c, model, eps, alpha_G))
    q20 = la.solve(-A0, rhs20).real.astype(complex)
    ur20, ux20 = Ur0_m @ q20, Ux0_m @ q20

    A2, (Ur2_m, Ux2_m), _ = pipe_axi_linear(pg, 2.0 * kx, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G, base=b)
    rhs22 = pipe_axi_quad_N_model(q1, kx, q1, kx, ur1, ux1, pg, Wi_c, model, eps, alpha_G)
    q22 = la.solve(2.0 * lam1 * np.eye(4 * Nr) - A2, rhs22)
    ur22, ux22 = Ur2_m @ q22, Ux2_m @ q22

    F20 = (pipe_axi_quad_N_model(q1, kx, q20, 0.0, ur1, ux1, pg, Wi_c, model, eps, alpha_G)
           + pipe_axi_quad_N_model(q20, 0.0, q1, kx, ur20, ux20, pg, Wi_c, model, eps, alpha_G))
    F22 = (pipe_axi_quad_N_model(np.conj(q1), -kx, q22, 2.0 * kx, np.conj(ur1), np.conj(ux1), pg, Wi_c, model, eps, alpha_G)
           + pipe_axi_quad_N_model(q22, 2.0 * kx, np.conj(q1), -kx, ur22, ux22, pg, Wi_c, model, eps, alpha_G))
    c3m = np.vdot(q1_dag, F20); c3h = np.vdot(q1_dag, F22); c3 = c3m + c3h
    return dict(
        Nr=Nr, kx=kx, beta=beta, model=model, eps=eps, alpha_G=alpha_G,
        Wi_c=float(Wi_c), c0=float(-lam1.imag / kx), U0=float(b['U'][-1]),
        sigma_1=[float(sigma_1.real), float(sigma_1.imag)],
        c3=[float(c3.real), float(c3.imag)],
        c3_mean=[float(c3m.real), float(c3m.imag)],
        c3_harm=[float(c3h.real), float(c3h.imag)],
        bifurcation='SUBCRITICAL' if c3.real > 0 else 'SUPERCRITICAL'
    )


def chan_2d_linear_model(cg, kx_n, Wi, beta, model='sPTT', eps=1e-3, alpha_G=0.0, base=None):
    D1, D2, M, y = cg['D1'], cg['D2'], cg['M'], cg['y']
    I = np.eye(M, dtype=complex)
    fac = -(1.0 - beta) / Wi
    if base is None:
        base = laminar_base(y, Wi, beta, model=model, eps=eps, alpha_G=alpha_G, D1_for_U=D1)
    if abs(kx_n) < 1e-14:
        S_x = beta * D2; S_x[0, :] = 0.0; S_x[0, 0] = 1.0; S_x[M-1, :] = D1[-1, :]
        RHS_x = np.zeros((M, 4 * M), dtype=complex); RHS_x[:, M:2*M] = fac * D1; RHS_x[0, :] = 0.0; RHS_x[M-1, :] = 0.0
        Uy_map, Ux_map = np.zeros((M, 4 * M), dtype=complex), la.solve(S_x, RHS_x)
    else:
        ikx = 1j * kx_n * I; Lap = D2 - (kx_n**2) * I
        S = np.zeros((3 * M, 3 * M), dtype=complex)
        S[0:M, 0:M] = beta * Lap; S[0:M, 2*M:3*M] = -D1
        S[M:2*M, M:2*M] = beta * Lap; S[M:2*M, 2*M:3*M] = -ikx
        S[2*M:3*M, 0:M] = D1; S[2*M:3*M, M:2*M] = ikx
        S[0, :] = 0.0; S[0, 0] = 1.0; S[M, :] = 0.0; S[M, M] = 1.0
        S[M-1, :] = 0.0; S[M-1, M-1] = 1.0; S[2*M-1, :] = 0.0; S[2*M-1, M:2*M] = D1[-1, :]
        Div = np.zeros((3 * M, 4 * M), dtype=complex)
        Div[0:M, M:2*M] = fac * ikx; Div[0:M, 2*M:3*M] = fac * D1
        Div[M:2*M, 0:M] = fac * ikx; Div[M:2*M, M:2*M] = fac * D1
        for row in (0, M-1, M, 2*M-1): Div[row, :] = 0.0
        sol = la.solve(S, Div)
        Uy_map, Ux_map = sol[0:M, :], sol[M:2*M, :]

    ikx = 1j * kx_n * I
    U, Up = base['U'], base['Up']
    Cxx, Cxy, Cyy, Czz = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz']
    dCxx, dCxy, dCyy, dCzz = D1 @ Cxx, D1 @ Cxy, D1 @ Cyy, D1 @ Czz
    A = np.zeros((4 * M, 4 * M), dtype=complex)
    for j in range(4): A[j*M:(j+1)*M, j*M:(j+1)*M] = np.diag(-1j * kx_n * U)
    A[0:M, M:2*M] += np.diag(2.0 * Up); A[M:2*M, 2*M:3*M] += np.diag(Up)
    if model == 'sPTT':
        for j in range(4): A[j*M:(j+1)*M, j*M:(j+1)*M] -= np.diag(base['f0'] / Wi)
        CmI = [Cxx - 1.0, Cxy, Cyy - 1.0, Czz - 1.0]
        for j in range(4):
            for ti in (0, 2, 3):
                if np.any(CmI[j] != 0.0): A[j*M:(j+1)*M, ti*M:(ti+1)*M] -= np.diag((eps / Wi) * CmI[j])
    elif model == 'Giesekus':
        Bxx, Bxy, Byy, Bzz = Cxx - 1.0, Cxy, Cyy - 1.0, Czz - 1.0
        for j in range(4): A[j*M:(j+1)*M, j*M:(j+1)*M] -= (1.0 / Wi) * I
        cg_f = -alpha_G / Wi
        A[0:M, 0:M] += np.diag(cg_f * 2 * Bxx); A[0:M, M:2*M] += np.diag(cg_f * 2 * Bxy)
        A[M:2*M, 0:M] += np.diag(cg_f * Bxy); A[M:2*M, M:2*M] += np.diag(cg_f * (Bxx + Byy)); A[M:2*M, 2*M:3*M] += np.diag(cg_f * Bxy)
        A[2*M:3*M, M:2*M] += np.diag(cg_f * 2 * Bxy); A[2*M:3*M, 2*M:3*M] += np.diag(cg_f * 2 * Byy)
        A[3*M:4*M, 3*M:4*M] += np.diag(cg_f * 2 * Bzz)
    Gyy = D1 @ Uy_map; Gyx = D1 @ Ux_map; Gxy = ikx @ Uy_map; Gxx = ikx @ Ux_map
    A[0:M] += -dCxx[:, None] * Uy_map + 2.0 * (Cxx[:, None] * Gxx + Cxy[:, None] * Gyx)
    A[M:2*M] += -dCxy[:, None] * Uy_map + Cxx[:, None] * Gxy + Cxy[:, None] * (Gxx + Gyy) + Cyy[:, None] * Gyx
    A[2*M:3*M] += -dCyy[:, None] * Uy_map + 2.0 * (Cxy[:, None] * Gxy + Cyy[:, None] * Gyy)
    A[3*M:4*M] += -dCzz[:, None] * Uy_map
    return A, (Uy_map, Ux_map), base


def chan_2d_quad_N_model(qa, kxa, qb, kxb, uy_a, ux_a, cg, Wi, model='sPTT', eps=1e-3, alpha_G=0.0):
    D1, M = cg['D1'], cg['M']
    qxx_a, qxy_a, qyy_a, qzz_a = qa[0:M], qa[M:2*M], qa[2*M:3*M], qa[3*M:4*M]
    qxx_b, qxy_b, qyy_b, qzz_b = qb[0:M], qb[M:2*M], qb[2*M:3*M], qb[3*M:4*M]
    Gyy = D1 @ uy_a; Gyx = D1 @ ux_a; Gxy = 1j * kxa * uy_a; Gxx = 1j * kxa * ux_a
    out_xx = -(uy_a * (D1 @ qxx_b) + 1j * kxb * ux_a * qxx_b) + 2.0 * (qxx_b * Gxx + qxy_b * Gyx)
    out_xy = -(uy_a * (D1 @ qxy_b) + 1j * kxb * ux_a * qxy_b) + qxx_b * Gxy + qxy_b * (Gxx + Gyy) + qyy_b * Gyx
    out_yy = -(uy_a * (D1 @ qyy_b) + 1j * kxb * ux_a * qyy_b) + 2.0 * (qxy_b * Gxy + qyy_b * Gyy)
    out_zz = -(uy_a * (D1 @ qzz_b) + 1j * kxb * ux_a * qzz_b)
    if model == 'sPTT':
        fac = -(eps / Wi) * (qxx_a + qyy_a + qzz_a)
        out_xx += fac * qxx_b; out_xy += fac * qxy_b; out_yy += fac * qyy_b; out_zz += fac * qzz_b
    elif model == 'Giesekus':
        cg_f = -alpha_G / Wi
        out_xx += cg_f * (qxx_a * qxx_b + qxy_a * qxy_b)
        out_xy += cg_f * (qxx_a * qxy_b + qxy_a * qyy_b)
        out_yy += cg_f * (qxy_a * qxy_b + qyy_a * qyy_b)
        out_zz += cg_f * (qzz_a * qzz_b)
    return np.concatenate([out_xx, out_xy, out_yy, out_zz])


def stuart_landau_channel(N, kx, beta, model='sPTT', eps=1e-3, alpha_G=0.0, Wi_bracket=(20.0, 180.0)):
    cg = channel_half_grid(N); M = cg['M']
    def growth(Wi):
        A, _, b = chan_2d_linear_model(cg, kx, Wi, beta, model=model, eps=eps, alpha_G=alpha_G)
        ev = la.eigvals(A)
        cm = [e for e in ev if abs(e.imag + kx * b['U'][-1]) < 0.08]
        return float(max(e.real for e in cm))
    Wi_c = brentq(growth, Wi_bracket[0], Wi_bracket[1], xtol=1e-9)
    A1, (Uy1_m, Ux1_m), b = chan_2d_linear_model(cg, kx, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G)
    ev, vec = la.eig(A1)
    cm_idx = [i for i, e in enumerate(ev) if abs(e.imag + kx * b['U'][-1]) < 0.08]
    idx = max(cm_idx, key=lambda i: ev[i].real)
    lam1 = ev[idx]; q1 = vec[:, idx]
    ux1_raw = Ux1_m @ q1; q1 = q1 / ux1_raw[np.argmax(np.abs(ux1_raw))]
    uy1, ux1 = Uy1_m @ q1, Ux1_m @ q1
    ev_l, vec_l = la.eig(A1.conj().T)
    q1_dag = vec_l[:, np.argmin(np.abs(ev_l - np.conj(lam1)))]
    q1_dag = q1_dag / np.conj(np.vdot(q1_dag, q1))

    dW = 1e-4 * Wi_c
    Ap, *_ = chan_2d_linear_model(cg, kx, Wi_c + dW, beta, model=model, eps=eps, alpha_G=alpha_G)
    Am, *_ = chan_2d_linear_model(cg, kx, Wi_c - dW, beta, model=model, eps=eps, alpha_G=alpha_G)
    sigma_1 = np.vdot(q1_dag, ((Ap - Am) / (2.0 * dW)) @ q1)

    A0, (Uy0_m, Ux0_m), _ = chan_2d_linear_model(cg, 0.0, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G, base=b)
    rhs20 = (chan_2d_quad_N_model(q1, kx, np.conj(q1), -kx, uy1, ux1, cg, Wi_c, model, eps, alpha_G)
             + chan_2d_quad_N_model(np.conj(q1), -kx, q1, kx, np.conj(uy1), np.conj(ux1), cg, Wi_c, model, eps, alpha_G))
    q20 = la.solve(-A0, rhs20).real.astype(complex)
    uy20, ux20 = Uy0_m @ q20, Ux0_m @ q20

    A2, (Uy2_m, Ux2_m), _ = chan_2d_linear_model(cg, 2.0 * kx, Wi_c, beta, model=model, eps=eps, alpha_G=alpha_G, base=b)
    rhs22 = chan_2d_quad_N_model(q1, kx, q1, kx, uy1, ux1, cg, Wi_c, model, eps, alpha_G)
    q22 = la.solve(2.0 * lam1 * np.eye(4 * M) - A2, rhs22)
    uy22, ux22 = Uy2_m @ q22, Ux2_m @ q22

    F20 = (chan_2d_quad_N_model(q1, kx, q20, 0.0, uy1, ux1, cg, Wi_c, model, eps, alpha_G)
           + chan_2d_quad_N_model(q20, 0.0, q1, kx, uy20, ux20, cg, Wi_c, model, eps, alpha_G))
    F22 = (chan_2d_quad_N_model(np.conj(q1), -kx, q22, 2.0 * kx, np.conj(uy1), np.conj(ux1), cg, Wi_c, model, eps, alpha_G)
           + chan_2d_quad_N_model(q22, 2.0 * kx, np.conj(q1), -kx, uy22, ux22, cg, Wi_c, model, eps, alpha_G))
    c3m = np.vdot(q1_dag, F20); c3h = np.vdot(q1_dag, F22); c3 = c3m + c3h
    return dict(
        N=N, kx=kx, beta=beta, model=model, eps=eps, alpha_G=alpha_G,
        Wi_c=float(Wi_c), c0=float(-lam1.imag / kx), U0=float(b['U'][-1]),
        sigma_1=[float(sigma_1.real), float(sigma_1.imag)],
        c3=[float(c3.real), float(c3.imag)],
        c3_mean=[float(c3m.real), float(c3m.imag)],
        c3_harm=[float(c3h.real), float(c3h.imag)],
        bifurcation='SUBCRITICAL' if c3.real > 0 else 'SUPERCRITICAL'
    )


def main():
    t0 = time.time()
    out = {'convergence': {}, 'pipe_sPTT_sweep': [], 'pipe_Giesekus_sweep': [], 'chan_sPTT_sweep': [], 'chan_Giesekus_sweep': []}

    print("=== 1. CONVERGENCE TABLES (Nr = 48, 64, 80, 96, 120) ===", flush=True)
    out['convergence']['pipe_sPTT'] = [stuart_landau_pipe(Nr, 1.470, 0.65, 'sPTT', eps=1e-3, Wi_bracket=(95.0, 125.0)) for Nr in [48, 64, 80, 96, 120]]
    out['convergence']['pipe_Giesekus'] = [stuart_landau_pipe(Nr, 1.40, 0.65, 'Giesekus', alpha_G=1e-3, Wi_bracket=(45.0, 80.0)) for Nr in [48, 64, 80, 96, 120]]
    out['convergence']['chan_sPTT'] = [stuart_landau_channel(N, 0.856, 0.65, 'sPTT', eps=1e-3, Wi_bracket=(60.0, 90.0)) for N in [48, 64, 80, 96]]
    for k, rows in out['convergence'].items():
        print(f"  {k}:")
        for r in rows:
            n_val = r.get('Nr', r.get('N'))
            print(f"    N={n_val:3d}: Wi_c={r['Wi_c']:.7f}, s1={r['sigma_1'][0]:+.6e}, c3={r['c3'][0]:+.5e}{r['c3'][1]:+.4e}i (mean={r['c3_mean'][0]:+.4e}, harm={r['c3_harm'][0]:+.4e}) [{r['bifurcation']}]", flush=True)

    print("\n=== 2. PARAMETER SWEEP (beta, kx): PIPE vs CHANNEL ===", flush=True)
    for beta, kx, br in [(0.55, 1.20, (55.0, 130.0)), (0.60, 1.35, (65.0, 135.0)), (0.65, 1.470, (90.0, 130.0)),
                         (0.65, 1.20, (90.0, 150.0)), (0.65, 1.80, (90.0, 160.0)), (0.70, 1.65, (110.0, 220.0))]:
        try:
            r = stuart_landau_pipe(80, kx, beta, 'sPTT', eps=1e-3, Wi_bracket=br)
            out['pipe_sPTT_sweep'].append(r)
            print(f"  PIPE sPTT beta={beta:.2f} kx={kx:.3f}: Wi_c={r['Wi_c']:7.3f}, c3={r['c3'][0]:+.4e} (mean={r['c3_mean'][0]:+.3e}, harm={r['c3_harm'][0]:+.3e}) => {r['bifurcation']}", flush=True)
        except Exception as e:
            print(f"  PIPE sPTT beta={beta:.2f} kx={kx:.3f}: skipped ({e})", flush=True)

    for beta, kx, br in [(0.55, 1.20, (30.0, 80.0)), (0.65, 1.40, (45.0, 80.0)), (0.70, 1.40, (55.0, 120.0))]:
        try:
            r = stuart_landau_pipe(80, kx, beta, 'Giesekus', alpha_G=1e-3, Wi_bracket=br)
            out['pipe_Giesekus_sweep'].append(r)
            print(f"  PIPE Gies beta={beta:.2f} kx={kx:.3f}: Wi_c={r['Wi_c']:7.3f}, c3={r['c3'][0]:+.4e} (mean={r['c3_mean'][0]:+.3e}, harm={r['c3_harm'][0]:+.3e}) => {r['bifurcation']}", flush=True)
        except Exception as e:
            print(f"  PIPE Gies beta={beta:.2f} kx={kx:.3f}: skipped ({e})", flush=True)

    for beta, kx, br in [(0.55, 0.856, (40.0, 100.0)), (0.65, 0.856, (60.0, 95.0)), (0.65, 1.10, (55.0, 95.0)),
                         (0.65, 1.30, (55.0, 110.0)), (0.75, 1.20, (60.0, 160.0))]:
        try:
            r = stuart_landau_channel(80, kx, beta, 'sPTT', eps=1e-3, Wi_bracket=br)
            out['chan_sPTT_sweep'].append(r)
            print(f"  CHAN sPTT beta={beta:.2f} kx={kx:.3f}: Wi_c={r['Wi_c']:7.3f}, c3={r['c3'][0]:+.4e} (mean={r['c3_mean'][0]:+.3e}, harm={r['c3_harm'][0]:+.3e}) => {r['bifurcation']}", flush=True)
        except Exception as e:
            print(f"  CHAN sPTT beta={beta:.2f} kx={kx:.3f}: skipped ({e})", flush=True)

    for beta, kx, br in [(0.65, 1.0, (25.0, 75.0)), (0.70, 1.0, (30.0, 95.0))]:
        try:
            r = stuart_landau_channel(80, kx, beta, 'Giesekus', alpha_G=1e-3, Wi_bracket=br)
            out['chan_Giesekus_sweep'].append(r)
            print(f"  CHAN Gies beta={beta:.2f} kx={kx:.3f}: Wi_c={r['Wi_c']:7.3f}, c3={r['c3'][0]:+.4e} (mean={r['c3_mean'][0]:+.3e}, harm={r['c3_harm'][0]:+.3e}) => {r['bifurcation']}", flush=True)
        except Exception as e:
            print(f"  CHAN Gies beta={beta:.2f} kx={kx:.3f}: skipped ({e})", flush=True)

    out['runtime_s'] = time.time() - t0
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'part2_wnl_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_s']:.1f}s.", flush=True)


if __name__ == '__main__':
    main()

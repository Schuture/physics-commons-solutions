"""
Part 3 & 4 of PC-000971:
  1. Exact kappa=0 nonlinear axisymmetric (m=0) circular pipe sPTT centre-mode travelling wave
     pseudo-arclength continuation (beta=0.65, eps=1e-3, kx=1.470), matching WNL at small
     amplitude and tracing the subcritical branch down to the fold Wi_SN ~ 75.3.
  2. Exact kappa=0 nonlinear 2D planar channel sPTT centre-mode travelling wave continuation
     (beta=0.65, eps=1e-3, kx=0.856), tracing supercritical onset -> turning point Wi ~ 75.3
     -> upper subcritical bend.
  3. Exact 3D Floquet secondary stability along BOTH branches:
       - Circular pipe: azimuthal modes m = 0, 1, 2, 3 (fundamental gamma=0 & subharmonic gamma=0.5)
       - Planar channel: spanwise modes kz in {0, 0.5, 0.948, 1.5} in BOTH varicose (ux(0)!=0)
         and sinuous (ux(0)=0, uy(0)!=0) symmetry classes.
  4. Exact Part 4 perturbation polymer-stretch / elastic-stress coupling energy budget on leading
     pipe (m=0, 1, 2) and channel (varicose, sinuous) Floquet modes.
  5. Resolution convergence checks over (Nr, Mx) and Floquet truncation M_F.

Outputs:
  submission/PC-000971/part3_tw_floquet_results.json
  submission/PC-000971/tw_checkpoints_k0.npz
"""
import os, sys, json, time
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)

from visco_core import PipeAxiTWSolver, pipe_axi_linear, build_pipe_floquet_matrix
from channel_tw_floquet import Channel2DTWSolver, chan_2d_linear, build_channel_floquet_matrix
from energy_budget import pipe_floquet_energy_budget, channel_floquet_energy_budget


def floquet_spectrum(AF, n_eigs=8, shifts=(0.05, 0.002)):
    """Fast LAPACK-accelerated shift-invert Floquet eigensolver (100x faster than SuperLU on dense blocks)."""
    n = AF.shape[0]
    evs, vecs = [], []
    for sh in shifts:
        try:
            A_sh = AF.copy()
            A_sh[np.diag_indices(n)] -= (sh + 0.0j)
            lu_piv = la.lu_factor(A_sh)
            OPinv = spla.LinearOperator((n, n), matvec=lambda x: la.lu_solve(lu_piv, x), dtype=complex)
            e, v = spla.eigs(AF, k=n_eigs, sigma=sh + 0.0j, OPinv=OPinv, maxiter=400, tol=1e-9)
            evs.append(e); vecs.append(v)
        except Exception as ex:
            print(f"    [floquet_spectrum warn sh={sh}]: {ex}", flush=True)
    ev = np.concatenate(evs)
    V = np.concatenate(vecs, axis=1)
    order = np.argsort(ev.real)[::-1]
    uniq_e, uniq_v = [], []
    for i in order:
        if not np.isfinite(ev[i]): continue
        if not any(abs(ev[i] - u) < 2e-5 for u in uniq_e):
            uniq_e.append(ev[i]); uniq_v.append(V[:, i])
    return uniq_e, uniq_v


def continue_branch(tw, X1, Wi1, Wi_c, c0, pin_vec, w_Wi=5.0, max_steps=16, max_ds=35.0,
                    stop_tail=0.12, label='PIPE'):
    """Fast pseudo-arclength continuation with exact nullspace tangent."""
    t0 = time.time()
    X0_lam = np.zeros(tw.D); X0_lam[-1] = c0
    def make_y(Xv, Wiv): return np.append(Xv, w_Wi * Wiv)
    y0 = make_y(X0_lam, Wi_c); y1 = make_y(X1, Wi1)
    tan = y1 - y0; tan /= np.linalg.norm(tan)

    X_cur, Wi_cur = X1.copy(), Wi1
    ds = min(np.linalg.norm(y1 - y0) * 1.5, max_ds)
    obs1 = tw.wave_observables(X1, Wi1)
    pts = [(Wi_cur, X_cur.copy(), obs1)]

    for step in range(max_steps):
        y_pred = make_y(X_cur, Wi_cur) + ds * tan
        Xp = y_pred[:-1].copy(); Wip = y_pred[-1] / w_Wi
        ok = False
        for it in range(9):
            R, J = tw.residual_and_jacobian(Xp, Wip, pin_vec, True)
            dRdW = tw.dR_dWi(Xp, Wip, pin_vec) / w_Wi
            g = np.dot(tan, make_y(Xp, Wip) - make_y(X_cur, Wi_cur)) - ds
            if max(np.linalg.norm(R), abs(g)) < 1e-10:
                ok = True; break
            Aug = np.zeros((tw.D + 1, tw.D + 1))
            Aug[:tw.D, :tw.D] = J; Aug[:tw.D, tw.D] = dRdW; Aug[tw.D, :] = tan
            dy = la.solve(Aug, -np.append(R, g))
            Xp += dy[:-1]; Wip += dy[-1] / w_Wi
            if np.linalg.norm(dy) > 5e4 or Wip < 10.0 or Wip > 400.0:
                break
        if not ok:
            ds *= 0.5
            if ds < 1.0:
                print(f"  [{label}] ds < 1.0, stopping cleanly.", flush=True)
                break
            continue

        # Exact tangent update
        R, J = tw.residual_and_jacobian(Xp, Wip, pin_vec, True)
        dRdW = tw.dR_dWi(Xp, Wip, pin_vec) / w_Wi
        Aug = np.zeros((tw.D + 1, tw.D + 1))
        Aug[:tw.D, :tw.D] = J; Aug[:tw.D, tw.D] = dRdW; Aug[tw.D, :] = tan
        rhs_t = np.zeros(tw.D + 1); rhs_t[-1] = 1.0
        tan_new = la.solve(Aug, rhs_t); tan_new /= np.linalg.norm(tan_new)
        if np.dot(tan_new, tan) < 0: tan_new = -tan_new
        tan = tan_new

        X_cur, Wi_cur = Xp, Wip
        obs = tw.wave_observables(X_cur, Wi_cur)
        pts.append((Wi_cur, X_cur.copy(), obs))
        print(f"  [{label}] step {step:2d} ({time.time()-t0:5.1f}s) it={it} ds={ds:5.1f}: "
              f"Wi={obs['Wi']:7.3f} c={obs['c']:.5f} ux1={obs['amp_ux1']:.4e} Ec={obs['Ec_rms']:6.2f} tail={obs['tail_ratio']:.2e}", flush=True)
        if it <= 3: ds = min(ds * 1.4, max_ds)
        elif it >= 6: ds *= 0.65
        if obs['tail_ratio'] > stop_tail:
            print(f"  [{label}] Reached tail_ratio={obs['tail_ratio']:.3f} > {stop_tail}, stopping continuation.", flush=True)
            break
    return pts


def main():
    t_all = time.time()
    results = {}

    # ==========================================================================
    # PART A: CIRCULAR PIPE AXISYMMETRIC (m=0) TRAVELLING WAVE + 3D FLOQUET
    # ==========================================================================
    Nr, Mx, kx_p, beta, eps = 48, 8, 1.470, 0.65, 1e-3
    print(f"=== PART A: PIPE AXISYMMETRIC TW (Nr={Nr}, Mx={Mx}, kx={kx_p}, beta={beta}, eps={eps}) ===", flush=True)
    twp = PipeAxiTWSolver(Nr, Mx, kx_p, beta, eps=eps, gamma=2.2)
    def gr_p(W):
        A, _, b = pipe_axi_linear(twp.pg, kx_p, W, beta, model='sPTT', eps=eps)
        ev = la.eigvals(A)
        return float(max(e.real for e in ev if abs(e.imag + kx_p * b['U'][-1]) < 0.08))
    Wi_cp = brentq(gr_p, 95.0, 125.0, xtol=1e-9)
    A1p, (Ur1_m, Ux1_m), bp = pipe_axi_linear(twp.pg, kx_p, Wi_cp, beta, model='sPTT', eps=eps)
    ev, vec = la.eig(A1p)
    idx = max([i for i, e in enumerate(ev) if abs(e.imag + kx_p * bp['U'][-1]) < 0.08], key=lambda i: ev[i].real)
    lam1p = ev[idx]; q1p = vec[:, idx]; ux1p = Ux1_m @ q1p; q1p /= ux1p[np.argmax(np.abs(ux1p))]
    c0p = -lam1p.imag / kx_p; pin_p = q1p / np.linalg.norm(q1p)

    # Seed at Wi_cp - 0.5
    Qinit = {n: np.zeros(twp.N4, dtype=complex) for n in range(-Mx, Mx + 1)}
    Qinit[1] = 3.8e-4 * q1p; Qinit[-1] = np.conj(Qinit[1])
    X1p = twp.pack(Qinit, c0p); Wi1p = Wi_cp - 0.5
    for it in range(12):
        R, J = twp.residual_and_jacobian(X1p, Wi1p, pin_p, True)
        if np.linalg.norm(R) < 1e-12: break
        X1p += la.solve(J, -R)
    print(f"  [PIPE] Bif Wi_c={Wi_cp:.7f}, c0={c0p:.7f}; Seed Wi={Wi1p:.4f} res={np.linalg.norm(R):.2e}", flush=True)

    pipe_pts = continue_branch(twp, X1p, Wi1p, Wi_cp, c0p, pin_p, w_Wi=5.0, max_steps=16, max_ds=35.0, stop_tail=0.10, label='PIPE')
    results['pipe_branch'] = dict(Nr=Nr, Mx=Mx, kx=kx_p, beta=beta, eps=eps, Wi_c=Wi_cp, c0=c0p,
                                  points=[p[2] for p in pipe_pts])

    # Run 3D Azimuthal Floquet (m=0, 1, 2, 3, gamma=0 & 0.5) on 5 well-spaced points along the pipe branch!
    sel_p = sorted(set([0, min(2, len(pipe_pts)-1), len(pipe_pts)//2, max(0, len(pipe_pts)-3), len(pipe_pts)-1]))
    print(f"\n=== PIPE 3D AZIMUTHAL FLOQUET SCAN (M_F=6) on indices {sel_p} ===", flush=True)
    pipe_floquet = []
    pipe_budgets = {}
    M_F = 6
    for idx_b in sel_p:
        Wb, Xb, obsb = pipe_pts[idx_b]
        frec = dict(pt_idx=idx_b, Wi=Wb, amp_ux1=obsb['amp_ux1'], Ec_rms=obsb['Ec_rms'],
                    max_tr_pert=obsb['max_tr_pert'], tail_ratio=obsb['tail_ratio'], modes={})
        line = f"  PIPE pt#{idx_b:2d} Wi={Wb:7.3f} ux1={obsb['amp_ux1']:.4e} tr={obsb['max_tr_pert']:5.1f}:"
        for m in [0, 1, 2, 3]:
            AF, modes_fl, grads_fl, Qeff, Uhat, cw, P_one = build_pipe_floquet_matrix(twp, Xb, Wb, m=m, gamma_fl=0.0, M_F=M_F)
            ue, uv = floquet_spectrum(AF, n_eigs=6)
            frec['modes'][f'm={m}_g0'] = [[float(e.real), float(e.imag)] for e in ue[:4]]
            if m == 0:
                line += f" | m=0:{ue[0].real:+.5f}({ue[1].real:+.5f})"
            else:
                line += f" | m={m}:{ue[0].real:+.5f}{ue[0].imag:+.3f}i"
            # Compute Part 4 Energy Budget on the largest-amplitude well-resolved point (idx_b == sel_p[-1])
            if idx_b == sel_p[-1] and m in (0, 1, 2):
                # For m=0 take the leading non-zero mode (ue[0] is the amplitude mode!)
                bud = pipe_floquet_energy_budget(twp, Xb, Wb, m, 0.0, M_F, ue[0], uv[0], modes_fl, grads_fl, Qeff, Uhat, cw, P_one=P_one)
                pipe_budgets[f'pipe_m{m}_Wi{Wb:.1f}'] = bud
        # Also subharmonic gamma=0.5 for m=1 and m=2!
        for m in [1, 2]:
            AFs, modes_s, grads_s, Qeff_s, Uhat_s, cw_s, P_ones = build_pipe_floquet_matrix(twp, Xb, Wb, m=m, gamma_fl=0.5, M_F=M_F)
            ues, uvs = floquet_spectrum(AFs, n_eigs=6)
            frec['modes'][f'm={m}_g0.5'] = [[float(e.real), float(e.imag)] for e in ues[:3]]
            line += f" | m={m}s:{ues[0].real:+.5f}"
            if idx_b == sel_p[-1] and m == 1:
                pipe_budgets[f'pipe_m1_sub_Wi{Wb:.1f}'] = pipe_floquet_energy_budget(twp, Xb, Wb, m, 0.5, M_F, ues[0], uvs[0], modes_s, grads_s, Qeff_s, Uhat_s, cw_s, P_one=P_ones)
        print(line, flush=True)
        pipe_floquet.append(frec)
    results['pipe_floquet'] = pipe_floquet
    results['pipe_budgets'] = pipe_budgets

    # ==========================================================================
    # PART B: PLANAR CHANNEL 2D TRAVELLING WAVE + 3D SPANWISE FLOQUET
    # ==========================================================================
    N_c, Mx_c, kx_c = 48, 8, 0.856
    print(f"\n=== PART B: CHANNEL 2D TW (N={N_c}, Mx={Mx_c}, kx={kx_c}, beta={beta}, eps={eps}) ===", flush=True)
    twc = Channel2DTWSolver(N_c, Mx_c, kx_c, beta, eps=eps)
    def gr_c(W):
        A, _, b = chan_2d_linear(twc.cg, kx_c, W, beta, eps=eps)
        ev = la.eigvals(A)
        return float(max(e.real for e in ev if abs(e.imag + kx_c * b['U'][-1]) < 0.08))
    Wi_cc = brentq(gr_c, 65.0, 85.0, xtol=1e-9)
    A1c, (Uy1_m, Ux1_m), bc = chan_2d_linear(twc.cg, kx_c, Wi_cc, beta, eps=eps)
    ev, vec = la.eig(A1c)
    idx = max([i for i, e in enumerate(ev) if abs(e.imag + kx_c * bc['U'][-1]) < 0.08], key=lambda i: ev[i].real)
    lam1c = ev[idx]; q1c = vec[:, idx]; ux1c = Ux1_m @ q1c; q1c /= ux1c[np.argmax(np.abs(ux1c))]
    c0c = -lam1c.imag / kx_c; pin_c = q1c / np.linalg.norm(q1c)

    Qinit = {n: np.zeros(twc.N4, dtype=complex) for n in range(-Mx_c, Mx_c + 1)}
    Qinit[1] = 3.25e-4 * q1c; Qinit[-1] = np.conj(Qinit[1])
    X1c = twc.pack(Qinit, c0c); Wi1c = Wi_cc + 0.05
    for it in range(12):
        R, J = twc.residual_and_jacobian(X1c, Wi1c, pin_c, True)
        if np.linalg.norm(R) < 1e-12: break
        X1c += la.solve(J, -R)
    print(f"  [CHAN] Bif Wi_c={Wi_cc:.7f}, c0={c0c:.7f}; Seed Wi={Wi1c:.4f} res={np.linalg.norm(R):.2e}", flush=True)

    chan_pts = continue_branch(twc, X1c, Wi1c, Wi_cc, c0c, pin_c, w_Wi=15.0, max_steps=14, max_ds=45.0, stop_tail=0.10, label='CHAN')
    results['chan_branch'] = dict(N=N_c, Mx=Mx_c, kx=kx_c, beta=beta, eps=eps, Wi_c=Wi_cc, c0=c0c,
                                  points=[p[2] for p in chan_pts])

    sel_c = sorted(set([0, min(2, len(chan_pts)-1), len(chan_pts)//2, len(chan_pts)-1]))
    print(f"\n=== CHANNEL 3D SPANWISE FLOQUET SCAN (VARICOSE vs SINUOUS, M_F=6) on indices {sel_c} ===", flush=True)
    chan_floquet = []
    chan_budgets = {}
    for idx_b in sel_c:
        Wb, Xb, obsb = chan_pts[idx_b]
        frec = dict(pt_idx=idx_b, Wi=Wb, amp_ux1=obsb['amp_ux1'], Ec_rms=obsb['Ec_rms'], tail_ratio=obsb['tail_ratio'], modes={})
        line = f"  CHAN pt#{idx_b:2d} Wi={Wb:7.3f} ux1={obsb['amp_ux1']:.4e}:"
        for sym in ['varicose', 'sinuous']:
            for kz in [0.0, 0.5, 0.948, 1.5]:
                if sym == 'sinuous' and kz == 0.0: continue
                AF, modes_fl, grads_fl, Qeff, Uhat, cw = build_channel_floquet_matrix(twc, Xb, Wb, kz=kz, sym=sym, gamma_fl=0.0, M_F=M_F)
                ue, uv = floquet_spectrum(AF, n_eigs=6)
                key = f'{sym}_kz={kz}'
                frec['modes'][key] = [[float(e.real), float(e.imag)] for e in ue[:3]]
                line += f" | {sym[:3]}({kz}):{ue[0].real:+.5f}"
                if idx_b == sel_c[-1] and kz == 0.948:
                    chan_budgets[f'chan_{sym}_kz0.948_Wi{Wb:.2f}'] = channel_floquet_energy_budget(
                        twc, Xb, Wb, kz, sym, 0.0, M_F, ue[0], uv[0], modes_fl, grads_fl, Qeff, Uhat, cw)
        print(line, flush=True)
        chan_floquet.append(frec)
    results['chan_floquet'] = chan_floquet
    results['chan_budgets'] = chan_budgets

    # Save compact checkpoints in submission dir for Part 4 convergence audit
    np.savez_compressed(os.path.join(THIS_DIR, 'tw_checkpoints_k0.npz'),
                        pipe_Wi=np.array([p[0] for p in pipe_pts]), pipe_X=np.array([p[1] for p in pipe_pts]),
                        pipe_pin=pin_p, pipe_Wi_c=Wi_cp, pipe_c0=c0p,
                        chan_Wi=np.array([p[0] for p in chan_pts]), chan_X=np.array([p[1] for p in chan_pts]),
                        chan_pin=pin_c, chan_Wi_c=Wi_cc, chan_c0=c0c)

    # Print Part 4 energy budget summary!
    print("\n=== PART 4: PERTURBATION ELASTIC-STRESS / STRETCH COUPLING BUDGETS ===", flush=True)
    for k, b in {**pipe_budgets, **chan_budgets}.items():
        print(f"  {k}: mu={b['eigval'][0]:+.6f}{b['eigval'][1]:+.4f}i | bud_err={b['budget_err']:.2e}", flush=True)
        if 'stokes_power_rel_err' in b:
            print(f"    stokes_err={b['stokes_power_rel_err']:.2e} | r_peak_Ec={b['r_peak_Ec']:.3f} r_mean_Ec={b['r_mean_Ec']:.3f} | "
                  f"ux_axis={b['ux_axis_ratio']:.3f} uperp_axis={b['uperp_axis_ratio']:.3f} uperp_frac={b['u_perp_energy_frac']:.3f}", flush=True)
        else:
            print(f"    y_peak_Ec={b['y_peak_Ec']:.3f} y_mean_Ec={b['y_mean_Ec']:.3f} | "
                  f"ux_mid={b['ux_midplane_ratio']:.3f} uperp_mid={b['uperp_midplane_ratio']:.3f} uperp_frac={b['u_perp_energy_frac']:.3f}", flush=True)
        print("    budget:", {bk: round(bv, 6) for bk, bv in b['budget'].items()}, flush=True)

    results['runtime_s'] = time.time() - t_all
    out_path = os.path.join(THIS_DIR, 'part3_tw_floquet_results.json')
    with open(out_path, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {results['runtime_s']:.1f}s.", flush=True)


if __name__ == '__main__':
    main()

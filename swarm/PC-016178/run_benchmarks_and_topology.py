"""Benchmark characterization, topology (FHS + BdG Chern), Wannier comparison,
quasi-static hysteresis continuation, controls, convergence, and pure-Python cross-check.
"""
import json
import os
import sys
import time
import numpy as np
from scipy.fft import fft, ifft, fftfreq

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sim_lib as sl

DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)


def run_benchmark(cfg, M=256, dt=0.002, ncyc=5, om=None, dir_sign=1.0, model_override=None,
                  extra=None, th0=0.0, center=None, N=None, pbc=1, d2=None, loss_rate=1.0,
                  snap_per_cyc=16, pre_T=30.0, seed_mode="dimer", keep_snaps=False):
    mtype = cfg["model_type"] if model_override is None else model_override
    q = cfg["q"]
    N = cfg["N"] if N is None else N
    d2 = cfg["d2"] if d2 is None else d2
    om = cfg["om"] if om is None else om
    center = cfg["center"] if center is None else center
    z0, dz, J0, dJ, f = cfg["zeta0"], cfg["d_zeta"], cfg["J0"], cfg["d_J"], cfg["f"]
    ev0 = sl.lowest_band_edge(cfg["model_type"], N, q, th0, z0, dz, J0, dJ)
    A0 = sl.make_seed(N, M, d2, f, max(ev0, 2.0), mode=seed_mode, center=center)
    fv = np.full(N, f, dtype=np.complex128)
    bu, _, Ar, _ = sl.run_lle(
        A0, model_type=mtype, q=q, pbc=pbc, loss_rate=loss_rate,
        d2=d2, zeta0=z0, d_zeta=dz, J0=J0, d_J=dJ, extra=extra, f_vec=fv,
        theta_start=th0, theta_rate=0.0, dt=dt, T=pre_T, sample_every=500,
    )
    T_cyc = 2.0 * np.pi / om
    n_steps_cyc = int(round(T_cyc / dt))
    # Choose snap_every dividing n_steps_cyc cleanly when snap_per_cyc > 0
    if snap_per_cyc > 0:
        dt_eff = T_cyc / (round(n_steps_cyc / snap_per_cyc) * snap_per_cyc)
        snap_every = int(round((T_cyc / dt_eff) / snap_per_cyc))
    else:
        dt_eff = dt
        snap_every = 0
    sample_every = max(1, int(round(min(0.5, T_cyc / 120.0) / dt_eff)))
    bu, h, Aend, snaps = sl.run_lle(
        Ar, model_type=mtype, q=q, pbc=pbc, loss_rate=loss_rate,
        d2=d2, zeta0=z0, d_zeta=dz, J0=J0, d_J=dJ, extra=extra, f_vec=fv,
        theta_start=th0, theta_rate=dir_sign * om, dt=dt_eff, T=ncyc * T_cyc,
        sample_every=sample_every, snap_every=snap_every,
    )
    x0 = float(h[0, 2])
    cum_uc = []
    for c in range(1, ncyc + 1):
        idx = int(np.argmin(np.abs(h[:, 1] - c * T_cyc)))
        cum_uc.append(float((h[idx, 2] - x0) / q))
    per_uc = np.diff([0.0] + cum_uc).tolist()
    # Exact cycle-boundary snapshots for stroboscopic complex-field return
    strob = {}
    if snaps is not None and snap_per_cyc > 0:
        cyc_idxs = [c * snap_per_cyc for c in range(ncyc + 1) if c * snap_per_cyc < len(snaps)]
        if len(cyc_idxs) >= 3:
            s_a = snaps[cyc_idxs[1]]
            s_b = snaps[cyc_idxs[2]]
            best_sh, best_err = 0, 1e9
            for sh in range(-N // 2, N // 2 + 1):
                err = float(np.linalg.norm(np.roll(s_b, -sh, axis=0) - s_a) / (np.linalg.norm(s_a) + 1e-30))
                if err < best_err:
                    best_err, best_sh = err, sh
            strob = dict(shift_rings=int(best_sh), shift_uc=float(best_sh / q), rel_err_cyc1_2=best_err)
            if len(cyc_idxs) >= 4:
                s_c = snaps[cyc_idxs[3]]
                strob["rel_err_cyc2_3"] = float(np.linalg.norm(np.roll(s_c, -best_sh, axis=0) - s_b) / (np.linalg.norm(s_b) + 1e-30))
            if len(cyc_idxs) >= 5:
                s_d = snaps[cyc_idxs[4]]
                strob["rel_err_cyc3_4"] = float(np.linalg.norm(np.roll(s_d, -best_sh, axis=0) - s_c) / (np.linalg.norm(s_c) + 1e-30))
    # Comb and sech^2 metrics on cycle 2 start snapshot
    comb_info = {}
    if snaps is not None and snap_per_cyc > 0 and len(snaps) > 2 * snap_per_cyc:
        cyc2_snaps = snaps[snap_per_cyc:2 * snap_per_cyc + 1]
        lines_20 = []
        lines_30 = []
        ratios = []
        hi_tail = []
        for s in cyc2_snaps:
            I = np.abs(s) ** 2
            bgr = np.min(I, axis=1)
            Er = np.sum(np.maximum(I - bgr[:, None], 0.0), axis=1) * (2 * np.pi / M)
            rm = int(np.argmax(Er))
            ratios.append(float(np.max(I[rm]) / (bgr[rm] + 1e-12)))
            sp = np.abs(fftshift_1d(fft(s[rm] - np.mean(s[rm][:max(4, M // 8)])))) ** 2
            sp_n = sp / (np.max(sp) + 1e-30)
            lines_20.append(int(np.sum(sp_n > 1e-2)))
            lines_30.append(int(np.sum(sp_n > 1e-3)))
            hi_tail.append(float(sp_n[0]))
        comb_info = dict(
            lines_20db_min=int(min(lines_20)), lines_20db_max=int(max(lines_20)),
            lines_30db_min=int(min(lines_30)), lines_30db_max=int(max(lines_30)),
            pk_to_bg_ring_min=float(min(ratios)), pk_to_bg_ring_max=float(max(ratios)),
            nyquist_tail_max=float(max(hi_tail)),
        )
    res = dict(
        label=cfg["name"], N=N, M=M, dt=dt, om=dir_sign * om, ncyc=ncyc, d2=d2, loss_rate=loss_rate, pbc=pbc,
        blowup=int(bu), cum_uc=cum_uc, per_uc=per_uc,
        mean_uc_after_cyc1=float(np.mean(per_uc[1:])) if len(per_uc) > 1 else float(per_uc[0]),
        E_min=float(h[:, 3].min()), E_max=float(h[:, 3].max()),
        pk_min=float(h[:, 4].min()), pk_max=float(h[:, 4].max()),
        bg_max=float(h[:, 5].max()),
        PR_min=float(h[:, 6].min()), PR_max=float(h[:, 6].max()),
        fw_min=float(h[:, 7].min()), fw_max=float(h[:, 7].max()),
        strob=strob, comb=comb_info,
    )
    if keep_snaps:
        return res, h, snaps
    return res


def fftshift_1d(a):
    return np.fft.fftshift(a)


def quasi_static_loop(cfg, M=128, dt=0.003, n_pts=36, T_relax=18.0):
    """Forward and backward quasi-static continuation over one reduced pump period."""
    q = cfg["q"]
    N = cfg["N"]
    d2 = cfg["d2"]
    z0, dz, J0, dJ, f = cfg["zeta0"], cfg["d_zeta"], cfg["J0"], cfg["d_J"], cfg["f"]
    mtype = cfg["model_type"]
    period = 2.0 * np.pi / q if mtype == 1 else 2.0 * np.pi
    fv = np.full(N, f, dtype=np.complex128)
    ev0 = sl.lowest_band_edge(mtype, N, q, 0.0, z0, dz, J0, dJ)
    A0 = sl.make_seed(N, M, d2, f, max(ev0, 2.0), mode="dimer", center=cfg["center"])
    _, _, A_start, _ = sl.run_lle(A0, mtype, q, 1, 1.0, d2, z0, dz, J0, dJ, f_vec=fv, theta_start=0.0, theta_rate=0.0, dt=dt, T=30.0, sample_every=1000)

    def sweep(thetas, A_in):
        out = []
        Ac = A_in.copy()
        for th in thetas:
            _, _, Ac, _ = sl.run_lle(Ac, mtype, q, 1, 1.0, d2, z0, dz, J0, dJ, f_vec=fv, theta_start=float(th), theta_rate=0.0, dt=dt, T=T_relax, sample_every=1000)
            I = np.abs(Ac) ** 2
            bgr = np.min(I, axis=1)
            Er = np.sum(np.maximum(I - bgr[:, None], 0.0), axis=1) * (2 * np.pi / M)
            Et = float(np.sum(Er))
            rm = int(np.argmax(Er))
            out.append(dict(th=float(th), th_frac=float(th / period), Et=Et, pk=float(np.max(I)), bg=float(np.max(bgr)), rmax=rm, pr=float(Et ** 2 / (np.sum(Er ** 2) + 1e-30)) if Et > 1e-5 else 0.0))
        return out, Ac

    ths_fwd = np.linspace(0.0, period, n_pts + 1)
    fwd, A_end = sweep(ths_fwd, A_start)
    # Also backward from theta = 0 (reversed sweep) starting from the relaxed state at theta=0
    ths_bwd = np.linspace(0.0, -period, n_pts + 1)
    bwd, _ = sweep(ths_bwd, A_start)
    return dict(period=period, fwd=fwd, bwd=bwd)


def independent_python_rk4ip(cfg, M=128, dt=0.002, ncyc=2, om=None):
    """Completely independent pure-Python scipy.fft RK4IP (interaction-picture) integrator.
    Zero shared C code with lle_core.c.
    """
    mtype, q, N, d2 = cfg["model_type"], cfg["q"], cfg["N"], cfg["d2"]
    z0, dz, J0, dJ, f = cfg["zeta0"], cfg["d_zeta"], cfg["J0"], cfg["d_J"], cfg["f"]
    om = cfg["om"] if om is None else om
    mu = fftfreq(M, d=1.0 / M)
    # Exact linear dispersion operator in Fourier space: L_phi = -i d2 mu^2 - 1
    lin = -1.0 - 1j * d2 * (mu ** 2)
    eh = np.exp(0.5 * dt * lin)

    def params(th):
        return sl.lattice_params(mtype, N, q, th, z0, dz, J0, dJ)

    def nl_rhs(A, th):
        z, J = params(th)
        coup = J[:, None] * np.roll(A, -1, axis=0) + np.roll(J, 1)[:, None] * np.roll(A, 1, axis=0)
        return -1j * z[:, None] * A + 1j * (np.abs(A) ** 2) * A + 1j * coup + f

    def step_rk4ip(A, th, rate):
        # Hult (2007) RK4IP with linear operator lin = -1 - i*d2*mu^2
        A_I = ifft(eh[None, :] * fft(A, axis=1), axis=1)
        k1 = ifft(eh[None, :] * fft(nl_rhs(A, th), axis=1), axis=1)
        k2 = nl_rhs(A_I + 0.5 * dt * k1, th + 0.5 * dt * rate)
        k3 = nl_rhs(A_I + 0.5 * dt * k2, th + 0.5 * dt * rate)
        tmp = ifft(eh[None, :] * fft(A_I + dt * k3, axis=1), axis=1)
        k4 = nl_rhs(tmp, th + dt * rate)
        return ifft(eh[None, :] * fft(A_I + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3), axis=1), axis=1) + (dt / 6.0) * k4

    ev0 = sl.lowest_band_edge(mtype, N, q, 0.0, z0, dz, J0, dJ)
    A = sl.make_seed(N, M, d2, f, max(ev0, 2.0), mode="dimer", center=cfg["center"])
    # Pre-relax 30 tau
    for _ in range(int(round(30.0 / dt))):
        A = step_rk4ip(A, 0.0, 0.0)
    A_after_pre = A.copy()

    # Compare against C solver starting from exact same A_after_pre!
    T_cyc = 2.0 * np.pi / om
    nsteps = int(round(ncyc * T_cyc / dt))
    th = 0.0
    for _ in range(nsteps):
        A = step_rk4ip(A, th, om)
        th += dt * om

    fv = np.full(N, f, dtype=np.complex128)
    _, h_c, A_c, _ = sl.run_lle(A_after_pre, mtype, q, 1, 1.0, d2, z0, dz, J0, dJ, f_vec=fv, theta_start=0.0, theta_rate=om, dt=dt, T=ncyc * T_cyc, sample_every=max(1, nsteps // 100))
    rel_diff = float(np.linalg.norm(A - A_c) / (np.linalg.norm(A_c) + 1e-30))
    dx_c = float((h_c[-1, 2] - h_c[0, 2]) / q)
    # Peak ring shift
    def peak_ring(X):
        I = np.abs(X) ** 2
        return int(np.argmax(np.sum(np.maximum(I - np.min(I, axis=1)[:, None], 0.0), axis=1)))
    return dict(
        label=cfg["name"], M=M, dt=dt, om=om, ncyc=ncyc,
        rel_L2_diff_complex=rel_diff,
        peak_ring_start=peak_ring(A_after_pre),
        peak_ring_py=peak_ring(A),
        peak_ring_c=peak_ring(A_c),
        dx_uc_c=dx_c,
    )


def main():
    t0 = time.time()
    aah2 = dict(name="AAH2_adiab", model_type=1, q=3, N=12, d2=0.05, zeta0=4.9, d_zeta=2.0, J0=0.5, d_J=0.0, f=1.7, om=0.04, center=4)
    aah1 = dict(name="AAH1_relay", model_type=1, q=3, N=12, d2=0.05, zeta0=6.098076211353315, d_zeta=3.0, J0=0.5, d_J=0.0, f=1.9, om=0.04, center=4)
    rm = dict(name="RM_q2", model_type=0, q=2, N=12, d2=0.05, zeta0=4.6, d_zeta=1.0, J0=0.7, d_J=0.56, f=1.9, om=0.10, center=5)

    out = {"benchmarks": {}, "topology": {}, "controls": {}, "convergence": {}, "hysteresis": {}, "py_crosscheck": {}, "loss_sweep": {}}

    # 1. Linear FHS Chern + Wannier + Bogoliubov-band Chern + CW stability
    print("=== 1. Topology & CW BdG stability ===", flush=True)
    for cfg in [aah2, aah1, rm]:
        topo = sl.fhs_chern_and_wannier(cfg["model_type"], cfg["q"], cfg["d_zeta"], cfg["J0"], cfg["d_J"], Nk=51, Nt=51)
        bdg = sl.cw_bloch_bdg_check(cfg["model_type"], cfg["q"], cfg["d2"], cfg["zeta0"], cfg["d_zeta"], cfg["J0"], cfg["d_J"], cfg["f"], Nk=31, Nt=31, mu_max=32)
        out["topology"][cfg["name"]] = dict(
            cherns=topo["cherns"], gaps=topo["gaps"],
            evals_min=topo["evals_min"], evals_max=topo["evals_max"],
            xw_shift=float(topo["xw"][-1] - topo["xw"][0]),
            bdg=bdg,
        )
        np.savez(os.path.join(DATA, f"wannier_{cfg['name']}.npz"), thetas=topo["thetas"], xw=topo["xw"])
        print(f"  {cfg['name']}: C={np.round(topo['cherns'],4).tolist()} gaps={np.round(topo['gaps'],3).tolist()} xW_shift={topo['xw'][-1]-topo['xw'][0]:.4f} | BdG: C={bdg['bdg_chern']:.4f} maxIm={bdg['max_re']:.4f} maxI_cw={bdg['max_cw_I']:.4f} minGap={bdg['min_bdg_gap']:.3f}", flush=True)

    # 2. High-resolution reference runs (save compact trajectory + cycle-2 snaps for figures)
    print("\n=== 2. Reference runs (M=256, dt=0.002, 5 cycles) ===", flush=True)
    for cfg in [aah2, aah1, rm]:
        res, h, snaps = run_benchmark(cfg, M=256, dt=0.002, ncyc=5, snap_per_cyc=24, keep_snaps=True)
        out["benchmarks"][cfg["name"]] = res
        # Save history + cycle-2 snapshots (25 snapshots -> tiny! ~1 MB each)
        s_cyc2 = snaps[24:49] if len(snaps) >= 49 else snaps
        np.savez_compressed(os.path.join(DATA, f"traj_{cfg['name']}.npz"), hist=h, cyc2_snaps=s_cyc2, cyc_bounds=snaps[::24])
        print(f"  {cfg['name']}: mean_uc={res['mean_uc_after_cyc1']:.5f} per={np.round(res['per_uc'],4).tolist()} sh={res['strob'].get('shift_rings')} err={res['strob'].get('rel_err_cyc1_2',np.nan):.2e} R=[{res['comb'].get('pk_to_bg_ring_min',0):.1f},{res['comb'].get('pk_to_bg_ring_max',0):.1f}] lines20=[{res['comb'].get('lines_20db_min',0)},{res['comb'].get('lines_20db_max',0)}] tail={res['comb'].get('nyquist_tail_max',0):.2e}", flush=True)

    # 3. Controls: reversal, trivial loop, initial phase, initial ring, OBC, 10-cycle stability
    print("\n=== 3. Controls (reversal, trivial loop, th0, center, OBC, 10-cycle stability) ===", flush=True)
    controls = {}
    controls["AAH2_rev"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=5, dir_sign=-1.0)
    controls["AAH2_triv"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=5, model_override=6, extra=[0.0, 0.9])
    controls["AAH2_triv_pi"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=5, model_override=6, extra=[np.pi, 0.9])
    controls["AAH2_th0_pi2"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=4, th0=0.5 * np.pi)
    controls["AAH2_th0_pi"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=4, th0=np.pi)
    controls["AAH2_shift_uc"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=4, center=7)
    controls["AAH2_single_seed"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=4, center=5, seed_mode="single")
    controls["AAH2_10cyc"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=10, snap_per_cyc=2)
    controls["AAH2_OBC"] = run_benchmark(aah2, M=128, dt=0.005, ncyc=5, center=7, pbc=0, snap_per_cyc=4)
    controls["AAH1_rev"] = run_benchmark(aah1, M=128, dt=0.005, ncyc=5, dir_sign=-1.0)
    controls["AAH1_triv"] = run_benchmark(aah1, M=128, dt=0.005, ncyc=5, model_override=6, extra=[0.0, 0.9])
    controls["AAH1_10cyc"] = run_benchmark(aah1, M=128, dt=0.005, ncyc=10, snap_per_cyc=2)
    controls["RM_rev"] = run_benchmark(rm, M=128, dt=0.004, ncyc=5, dir_sign=-1.0)
    controls["RM_triv_dJc"] = run_benchmark(rm, M=128, dt=0.004, ncyc=5, model_override=2, extra=[0.0, 0.8])
    controls["RM_triv_small"] = run_benchmark(
        dict(name="RM_triv_small", model_type=0, q=2, N=12, d2=0.05, zeta0=4.6, d_zeta=0.5, J0=0.7, d_J=0.25, f=1.9, om=0.10, center=5),
        M=128, dt=0.004, ncyc=5, model_override=2, extra=[0.0, 0.45]
    )
    controls["RM_OBC"] = run_benchmark(rm, M=128, dt=0.004, ncyc=5, center=7, pbc=0, snap_per_cyc=4)
    controls["RM_10cyc"] = run_benchmark(rm, M=256, dt=0.003, ncyc=10, snap_per_cyc=2)
    for k, v in controls.items():
        print(f"  {k:18s}: mean={v['mean_uc_after_cyc1']:+7.4f} per={np.round(v['per_uc'][:5],3).tolist()} E=[{v['E_min']:.2f},{v['E_max']:.2f}] sh={v['strob'].get('shift_rings')} err={v['strob'].get('rel_err_cyc1_2',np.nan):.2e}", flush=True)
    out["controls"] = controls

    # 4. Quasi-static hysteresis loops
    print("\n=== 4. Quasi-static continuation (forward & backward) ===", flush=True)
    for cfg in [aah2, aah1, rm]:
        qs = quasi_static_loop(cfg, M=128, dt=0.005, n_pts=30, T_relax=18.0)
        out["hysteresis"][cfg["name"]] = qs
        alive_fwd = sum(1 for p in qs["fwd"] if p["Et"] > 0.2)
        alive_bwd = sum(1 for p in qs["bwd"] if p["Et"] > 0.2)
        print(f"  {cfg['name']}: alive fwd={alive_fwd}/{len(qs['fwd'])}, bwd={alive_bwd}/{len(qs['bwd'])}", flush=True)

    # 5. Convergence in M, dt, N, d2 (AAH2 + AAH1 + RM key checks)
    print("\n=== 5. Convergence in M, dt, N, d2 ===", flush=True)
    conv = {"AAH2_M": [], "AAH2_dt": [], "AAH2_N": [], "AAH2_d2": [], "AAH1_M": [], "RM_M": [], "AAH2_N_obc": None}
    for M in [64, 128, 256, 512]:
        dt_c = 0.003 if M <= 256 else 0.0015
        r = run_benchmark(aah2, M=M, dt=dt_c, ncyc=4, snap_per_cyc=4)
        conv["AAH2_M"].append(r)
        print(f"  AAH2 M={M:3d}: mean={r['mean_uc_after_cyc1']:+.5f} E=[{r['E_min']:.3f},{r['E_max']:.3f}] pk=[{r['pk_min']:.2f},{r['pk_max']:.2f}] err={r['strob'].get('rel_err_cyc1_2',np.nan):.2e}", flush=True)
    for dt_c in [0.008, 0.004, 0.002, 0.001]:
        r = run_benchmark(aah2, M=128, dt=dt_c, ncyc=4, snap_per_cyc=4)
        conv["AAH2_dt"].append(r)
        print(f"  AAH2 dt={dt_c:.4f}: mean={r['mean_uc_after_cyc1']:+.5f} E=[{r['E_min']:.3f},{r['E_max']:.3f}] err={r['strob'].get('rel_err_cyc1_2',np.nan):.2e}", flush=True)
    for N in [9, 12, 18, 24]:
        r = run_benchmark(aah2, M=128, dt=0.005, ncyc=4, N=N, center=min(4, N // 2 - 1), snap_per_cyc=4)
        conv["AAH2_N"].append(r)
        print(f"  AAH2 N={N:2d}: mean={r['mean_uc_after_cyc1']:+.5f} E=[{r['E_min']:.3f},{r['E_max']:.3f}] err={r['strob'].get('rel_err_cyc1_2',np.nan):.2e}", flush=True)
    for d2 in [0.025, 0.05, 0.10]:
        M_d = 256 if d2 == 0.025 else 128
        r = run_benchmark(aah2, M=M_d, dt=0.003, ncyc=4, d2=d2, snap_per_cyc=4)
        conv["AAH2_d2"].append(r)
        print(f"  AAH2 d2={d2:.3f}: mean={r['mean_uc_after_cyc1']:+.5f} E/sqrt(d2)=[{r['E_min']/np.sqrt(d2):.2f},{r['E_max']/np.sqrt(d2):.2f}] pk=[{r['pk_min']:.2f},{r['pk_max']:.2f}] fw/sqrt(d2)=[{r['fw_min']/np.sqrt(d2):.2f},{r['fw_max']/np.sqrt(d2):.2f}]", flush=True)
    for M in [128, 256, 512]:
        dt_c = 0.003 if M <= 256 else 0.0015
        r1 = run_benchmark(aah1, M=M, dt=dt_c, ncyc=4, snap_per_cyc=4)
        conv["AAH1_M"].append(r1)
        print(f"  AAH1 M={M:3d}: mean={r1['mean_uc_after_cyc1']:+.5f} E=[{r1['E_min']:.3f},{r1['E_max']:.3f}] err={r1['strob'].get('rel_err_cyc1_2',np.nan):.2e}", flush=True)
    for M in [128, 256, 512]:
        dt_c = 0.003 if M <= 256 else 0.0015
        rr = run_benchmark(rm, M=M, dt=dt_c, ncyc=4, snap_per_cyc=4)
        conv["RM_M"].append(rr)
        print(f"  RM   M={M:3d}: mean={rr['mean_uc_after_cyc1']:+.5f} E=[{rr['E_min']:.3f},{rr['E_max']:.3f}] err={rr['strob'].get('rel_err_cyc1_2',np.nan):.2e}", flush=True)
    out["convergence"] = conv

    # 6. Pure-Python scipy.fft RK4IP cross-check (0 shared C code)
    print("\n=== 6. Independent pure-Python RK4IP cross-check ===", flush=True)
    for cfg in [aah2, aah1, rm]:
        pc = independent_python_rk4ip(cfg, M=128, dt=0.004, ncyc=2)
        out["py_crosscheck"][cfg["name"]] = pc
        print(f"  {cfg['name']}: rel_L2_complex={pc['rel_L2_diff_complex']:.3e} ring {pc['peak_ring_start']} -> py:{pc['peak_ring_py']}, c:{pc['peak_ring_c']} (dx={pc['dx_uc_c']:.4f} uc)", flush=True)

    # 7. Direct loss_rate sweep (gamma in [0.6, 1.4]) at fixed lattice parameters for AAH2
    print("\n=== 7. Direct loss-rate gamma sweep (AAH2 fixed params) ===", flush=True)
    ls = []
    for g in [0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.3, 1.4]:
        r = run_benchmark(aah2, M=128, dt=0.005, ncyc=4, loss_rate=g, snap_per_cyc=2)
        ls.append(r)
        print(f"  gamma={g:.2f}: mean={r['mean_uc_after_cyc1']:+.4f} E=[{r['E_min']:.2f},{r['E_max']:.2f}] bg={r['bg_max']:.2f} PR=[{r['PR_min']:.2f},{r['PR_max']:.2f}]", flush=True)
    out["loss_sweep"]["AAH2"] = ls

    with open(os.path.join(DATA, "benchmarks_summary.json"), "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved benchmarks_summary.json in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

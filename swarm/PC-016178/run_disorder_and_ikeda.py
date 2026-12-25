"""Disorder robustness sweeps (detuning & coupling disorder) + independent
1D Ikeda-map cross-check (Hashemi & Mittal 2024 SI Eqs. S3-S5) for PC-016178.
"""
import json
import os
import sys
import time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sim_lib as sl

DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)


def disorder_sweep(cfg, kind="detuning", sigmas=None, n_trials=20, ncyc=5, M=128, dt=0.003):
    rng = np.random.default_rng(20261224 + (0 if kind == "detuning" else 100) + cfg["model_type"] * 10)
    mtype, q, N, d2 = cfg["model_type"], cfg["q"], cfg["N"], cfg["d2"]
    z0, dz, J0, dJ, f, om = cfg["zeta0"], cfg["d_zeta"], cfg["J0"], cfg["d_J"], cfg["f"], cfg["om"]
    fv = np.full(N, f, dtype=np.complex128)
    T_cyc = 2.0 * np.pi / om
    results = []
    for sig in sigmas:
        n_quant = 0
        n_trap = 0
        n_die = 0
        n_mi = 0
        n_other = 0
        dxs = []
        for _ in range(n_trials):
            dis_z = rng.uniform(-sig, sig, size=N) if kind == "detuning" else None
            dis_J = rng.uniform(-sig, sig, size=N) if kind == "coupling" else None
            ev0 = sl.lowest_band_edge(mtype, N, q, 0.0, z0, dz, J0, dJ)
            A0 = sl.make_seed(N, M, d2, f, max(ev0, 2.0), mode="dimer", center=cfg["center"])
            bu, _, Ar, _ = sl.run_lle(A0, mtype, q, 1, 1.0, d2, z0, dz, J0, dJ, dis_z=dis_z, dis_J=dis_J, f_vec=fv, theta_start=0.0, theta_rate=0.0, dt=dt, T=25.0, sample_every=500)
            if bu:
                n_mi += 1; continue
            bu, h, _, _ = sl.run_lle(Ar, mtype, q, 1, 1.0, d2, z0, dz, J0, dJ, dis_z=dis_z, dis_J=dis_J, f_vec=fv, theta_start=0.0, theta_rate=om, dt=dt, T=ncyc * T_cyc, sample_every=max(1, int(round(0.6 / dt))))
            if bu or h[:, 5].max() >= 1.5 or h[:, 3].max() > 30.0:
                n_mi += 1; continue
            if h[:, 3].min() < 0.25:
                n_die += 1; continue
            if h[:, 6].max() >= 5.5:
                n_mi += 1; continue
            x0 = float(h[0, 2])
            cum = [float((h[int(np.argmin(np.abs(h[:, 1] - c * T_cyc))), 2] - x0) / q) for c in range(1, ncyc + 1)]
            per = np.diff([0.0] + cum)
            mdx = float(np.mean(per[1:]))
            dxs.append(mdx)
            if abs(mdx + 1.0) < 0.05 and np.all(np.abs(per[1:] + 1.0) < 0.12):
                n_quant += 1
            elif abs(mdx) < 0.05:
                n_trap += 1
            else:
                n_other += 1
        rec = dict(
            sigma=float(sig), n_trials=n_trials,
            frac_quant=n_quant / n_trials, frac_trap=n_trap / n_trials,
            frac_die=n_die / n_trials, frac_mi=n_mi / n_trials, frac_other=n_other / n_trials,
            mean_dx_surv=float(np.mean(dxs)) if dxs else None,
        )
        results.append(rec)
        print(f"  [{cfg['name']} {kind}] sig={sig:.3f}: quant={rec['frac_quant']:.2f} trap={rec['frac_trap']:.2f} die={rec['frac_die']:.2f} mi={rec['frac_mi']:.2f} other={rec['frac_other']:.2f}", flush=True)
    return results


def ikeda_crosscheck(cfg, Lam, ncyc=4, M=128, n_sub=1, pre_tau=25.0):
    """Run exact unitary-beam-splitter 1D Ikeda map matched to cfg with round-trip amplitude loss Lam.
    Choose critical coupling: alpha = Lam, theta_io = 1 - exp(-Lam) ~ Lam.
    Then -ln(sqrt(1-theta_io)) + alpha/2 = Lam EXACTLY!
    """
    mtype, q, N, d2 = cfg["model_type"], cfg["q"], cfg["N"], cfg["d2"]
    z0, dz, J0, dJ, f, om = cfg["zeta0"], cfg["d_zeta"], cfg["J0"], cfg["d_J"], cfg["f"], cfg["om"]
    alpha = Lam
    theta_io = 1.0 - np.exp(-Lam)
    D2 = 2.0 * Lam * d2
    delta0 = Lam * z0
    d_delta = Lam * dz
    kappa0 = Lam * J0
    d_kappa = Lam * dJ
    Ein = (f * (Lam ** 1.5)) / np.sqrt(theta_io)
    Ein_vec = np.full(N, Ein, dtype=np.complex128)
    dtheta = Lam * om
    T_cyc_rt = 2.0 * np.pi / dtheta
    n_rt_pre = int(round(pre_tau / Lam))
    n_rt = int(round(ncyc * T_cyc_rt))

    ev0 = sl.lowest_band_edge(mtype, N, q, 0.0, z0, dz, J0, dJ)
    A0 = sl.make_seed(N, M, d2, f, max(ev0, 2.0), mode="dimer", center=cfg["center"])
    E0 = np.sqrt(Lam) * A0
    bu, _, Er = sl.run_ikeda(
        E0, model_type=mtype, q=q, pbc=1,
        alpha=alpha, theta_io=theta_io, D2=D2,
        delta0=delta0, d_delta=d_delta, kappa0=kappa0, d_kappa=d_kappa,
        Ein_vec=Ein_vec, theta_start=0.0, dtheta_per_rt=0.0,
        n_rt=n_rt_pre, n_sub=n_sub, sample_every=max(1, n_rt_pre // 20),
    )
    se = max(1, int(round(0.5 / Lam)))
    bu, h, Eend = sl.run_ikeda(
        Er, model_type=mtype, q=q, pbc=1,
        alpha=alpha, theta_io=theta_io, D2=D2,
        delta0=delta0, d_delta=d_delta, kappa0=kappa0, d_kappa=d_kappa,
        Ein_vec=Ein_vec, theta_start=0.0, dtheta_per_rt=dtheta,
        n_rt=n_rt, n_sub=n_sub, sample_every=se,
    )
    # Rescale observables back to LLE units: |A|^2 = |E|^2 / Lam
    x0 = float(h[0, 2])
    cum = [float((h[int(np.argmin(np.abs(h[:, 1] - c * T_cyc_rt))), 2] - x0) / q) for c in range(1, ncyc + 1)]
    per = np.diff([0.0] + cum).tolist()
    # Also compare final field Eend / sqrt(Lam) with coupled-LLE run from Er / sqrt(Lam)!
    fv = np.full(N, f, dtype=np.complex128)
    T_tot = n_rt * Lam
    dt_lle = min(Lam, 0.002)
    _, h_lle, A_lle, _ = sl.run_lle(
        Er / np.sqrt(Lam), model_type=mtype, q=q, pbc=1, loss_rate=1.0,
        d2=d2, zeta0=z0, d_zeta=dz, J0=J0, d_J=dJ,
        f_vec=fv, theta_start=0.0, theta_rate=om, dt=dt_lle, T=T_tot, sample_every=max(1, int(round(0.5 / dt_lle))),
    )
    A_ik = Eend / np.sqrt(Lam)
    rel_err = float(np.linalg.norm(A_ik - A_lle) / (np.linalg.norm(A_lle) + 1e-30))
    return dict(
        label=cfg["name"], Lam=Lam, alpha=alpha, theta_io=theta_io, D2=D2, kappa0=kappa0, Ein=Ein,
        n_rt=n_rt, n_sub=n_sub, M=M, ncyc=ncyc, blowup=int(bu),
        cum_uc=cum, per_uc=per,
        mean_uc_after_cyc1=float(np.mean(per[1:])),
        E_min=float(h[:, 3].min() / Lam), E_max=float(h[:, 3].max() / Lam),
        pk_min=float(h[:, 4].min() / Lam), pk_max=float(h[:, 4].max() / Lam),
        bg_max=float(h[:, 5].max() / Lam),
        PR_min=float(h[:, 6].min()), PR_max=float(h[:, 6].max()),
        rel_L2_vs_LLE=rel_err,
        finesse=float(np.pi / Lam),
        hist_scaled=np.column_stack([h[:, 0], h[:, 1] * Lam, h[:, 2], h[:, 3] / Lam, h[:, 4] / Lam, h[:, 5] / Lam, h[:, 6]]),
    )


def main():
    t0 = time.time()
    aah2 = dict(name="AAH2_adiab", model_type=1, q=3, N=12, d2=0.05, zeta0=4.9, d_zeta=2.0, J0=0.5, d_J=0.0, f=1.7, om=0.04, center=4)
    aah1 = dict(name="AAH1_relay", model_type=1, q=3, N=12, d2=0.05, zeta0=6.098076211353315, d_zeta=3.0, J0=0.5, d_J=0.0, f=1.9, om=0.04, center=4)
    rm = dict(name="RM_q2", model_type=0, q=2, N=12, d2=0.05, zeta0=4.6, d_zeta=1.0, J0=0.7, d_J=0.56, f=1.9, om=0.10, center=5)

    out = {"disorder": {}, "ikeda": []}

    print("=== 1. Disorder robustness sweeps (15 trials per point) ===", flush=True)
    out["disorder"]["AAH2_detuning"] = disorder_sweep(aah2, "detuning", [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5], n_trials=15, ncyc=3, M=128, dt=0.006)
    out["disorder"]["AAH2_coupling"] = disorder_sweep(aah2, "coupling", [0.0, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16], n_trials=15, ncyc=3, M=128, dt=0.006)
    out["disorder"]["AAH1_detuning"] = disorder_sweep(aah1, "detuning", [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3], n_trials=15, ncyc=3, M=128, dt=0.006)
    out["disorder"]["RM_detuning"] = disorder_sweep(rm, "detuning", [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3], n_trials=15, ncyc=3, M=128, dt=0.005)

    print("\n=== 2. Independent 1D Ikeda-map cross-check (Lam -> 0 convergence) ===", flush=True)
    ik_plot = {}
    for cfg in [aah2, aah1, rm]:
        lams = [5e-3, 2e-3, 1e-3]
        for lam in lams:
            res = ikeda_crosscheck(cfg, lam, ncyc=4, M=128, n_sub=1)
            hs = res.pop("hist_scaled")
            if lam == 1e-3:
                ik_plot[cfg["name"]] = hs
            out["ikeda"].append(res)
            print(f"  {cfg['name']} Lam={lam:.0e} (F={res['finesse']:.0f}, {res['n_rt']} rt): mean={res['mean_uc_after_cyc1']:+.4f} per={np.round(res['per_uc'],3).tolist()} E=[{res['E_min']:.2f},{res['E_max']:.2f}] pk=[{res['pk_min']:.1f},{res['pk_max']:.1f}] rel_L2_vs_LLE={res['rel_L2_vs_LLE']:.3e}", flush=True)

    np.savez_compressed(os.path.join(DATA, "ikeda_trajs.npz"), **ik_plot)
    with open(os.path.join(DATA, "disorder_and_ikeda.json"), "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved disorder_and_ikeda.json in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

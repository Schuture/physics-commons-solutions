"""Production runner for PC-002776:
3D super-comoving pseudospectral MHD across cosmological recombination (z=3000 -> 100)
comparing non-helical (h=0), partially helical (0<h<1), and maximally helical (h=1) PMFs.

Outputs compact JSON + npz time-series/spectra for reproducibility and verification.
"""
import argparse
import json
import math
import os
import time
import numpy as np

from mhd_solver import MhdSolver, make_helical_field, peaked_narrow_spectrum, batchelor_spectrum
from recomb import CosmoBg, KPC_TO_CM, K_B, M_P


def run_cosmo_sim(
    N=128,
    nthreads=5,
    measure=True,
    L_kpc=8.0,
    B0_nG=0.02,
    kp=16.0,
    alpha_spec=4.0,
    spec_type="gauss",
    helicity_frac=0.0,
    seed=42,
    nu=2.0e-3,
    eta=2.0e-3,
    hyper_order=1,
    z_start=3000.0,
    z_end=100.0,
    cfl=0.25,
    dtau_max=0.015,
    couple_heating=True,
    save_spectra_z=(3000, 1500, 1200, 1000, 800, 600, 400, 200, 100),
    out_prefix=None,
    quiet=False,
):
    bg = CosmoBg()
    taus_tab, zs_tab = bg.build_tau_z_table(z_start, z_end, n_pts=8001)
    tau_tot = float(taus_tab[-1])

    def tau_to_z(tau):
        return float(np.interp(tau, taus_tab, zs_tab))

    # Physical unit conversions
    L_cm = L_kpc * KPC_TO_CM
    L0 = L_cm / (2.0 * math.pi)
    u0 = L0 * bg.Hm                                  # cm/s
    B0_G = B0_nG * 1e-9                              # Gauss
    vA0_tilde = B0_G / math.sqrt(4.0 * math.pi * bg.rho_b0)  # cm/s
    b_rms0 = vA0_tilde / u0                          # dimensionless code units
    cs_tilde_neut = math.sqrt((5.0/3.0) * K_B * bg.T0 / M_P) # cm/s (neutral gas reference)
    dx = 2.0 * math.pi / N

    # Build unheated background history (needed for frozen toggle & delta comparisons)
    zs_std, xeH_std, xe_std, Tb_std = bg.standard_history(z_start, z_end, n_pts=1001)

    if spec_type == "gauss":
        spec_fn = peaked_narrow_spectrum(kp=kp, alpha=alpha_spec)
    else:
        spec_fn = batchelor_spectrum(kp=kp, alpha=alpha_spec, beta=5.0/3.0)

    bx, by, bz = make_helical_field(N, spec_fn, b_rms=b_rms0, helicity_frac=helicity_frac, seed=seed)
    ux = np.zeros_like(bx); uy = np.zeros_like(bx); uz = np.zeros_like(bx)

    solver = MhdSolver(N, nthreads=nthreads, measure=measure)
    t_wall0 = time.perf_counter()

    # Initial ionization & temperature at z_start
    xeH = float(xeH_std[0])
    Tb = bg.T0 * (1.0 + z_start)
    z = z_start
    tau = 0.0

    # Diagnostics & ledger accumulators (dimensionless super-comoving units)
    sc_prev, specs0 = solver.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=True, hyper_order=hyper_order)
    EB0 = sc_prev[1]
    HM0 = sc_prev[4]
    kI0 = sc_prev[1] / sc_prev[6] if sc_prev[6] > 0 else kp
    IH0, _, _ = solver.hosking_lowk(bx, by, bz, kmax_avg=max(2, int(kp // 4)))

    Q_drag = 0.0   # integral 2 alpha_dim E_K dtau
    Q_hub = 0.0    # integral H_tilde_ratio E_K dtau
    Q_nu = 0.0     # integral nu <|w|^2> dtau
    Q_eta = 0.0    # integral eta <|j|^2> dtau
    Q_hm = 0.0     # integral 2 eta <j.b> dtau
    s_drag = 0.0   # drag-weighted clock integral dtau / alpha_dim(tau)

    # Record history
    hist = {
        "tau": [], "z": [], "s_drag": [],
        "EK": [], "EB": [], "HM": [], "IH": [],
        "kI_B": [], "kI_K": [],
        "eps_nu": [], "eps_eta": [], "eps_drag": [], "eps_hub": [],
        "Q_nu": [], "Q_eta": [], "Q_drag": [], "Q_hub": [],
        "xeH": [], "xe": [], "Tb": [], "Tg": [],
        "alpha_dim": [], "gamma_dim": [], "H_ratio": [],
        "umax": [], "bmax": [], "divu": [], "divb": [],
        "dQheat_rho_g_dlnz": [],  # physical d(Q_heat/rho_gamma)/d(-ln(1+z))
    }
    saved_spectra = {}
    save_z_rem = sorted(list(save_spectra_z), reverse=True)

    def record(tau_v, z_v, sc, umax_v, bmax_v, IH_v, xeH_v, Tb_v, save_spec=False, spec_pack=None):
        xHe_v = bg.x_He_saha(z_v)
        xe_v = xeH_v + xHe_v
        ad = bg.alpha_dim(z_v, xe_v)
        hr = bg.H_tilde_ratio(z_v)
        gd = ad + 0.5 * hr
        en = nu * sc[2]
        ee = eta * sc[3]
        ed = 2.0 * ad * sc[0]
        eh = hr * sc[0]
        # d(Q_heat/rho_gamma)/d(-ln(1+z)) = (rho_b0/rho_g0) * u0^2 * (en + ee) / hr
        dqg = (bg.rho_b0 / bg.rho_g0) * (u0**2) * (en + ee) / hr
        hist["tau"].append(tau_v)
        hist["z"].append(z_v)
        hist["s_drag"].append(s_drag)
        hist["EK"].append(sc[0]); hist["EB"].append(sc[1])
        hist["HM"].append(sc[4]); hist["IH"].append(IH_v)
        hist["kI_B"].append(sc[1] / sc[6] if sc[6] > 0 else 0.0)
        hist["kI_K"].append(sc[0] / sc[7] if sc[7] > 0 else 0.0)
        hist["eps_nu"].append(en); hist["eps_eta"].append(ee)
        hist["eps_drag"].append(ed); hist["eps_hub"].append(eh)
        hist["Q_nu"].append(Q_nu); hist["Q_eta"].append(Q_eta)
        hist["Q_drag"].append(Q_drag); hist["Q_hub"].append(Q_hub)
        hist["xeH"].append(xeH_v); hist["xe"].append(xe_v)
        hist["Tb"].append(Tb_v); hist["Tg"].append(bg.T0 * (1.0 + z_v))
        hist["alpha_dim"].append(ad); hist["gamma_dim"].append(gd); hist["H_ratio"].append(hr)
        hist["umax"].append(umax_v); hist["bmax"].append(bmax_v)
        hist["divu"].append(sc[8]); hist["divb"].append(sc[9])
        hist["dQheat_rho_g_dlnz"].append(dqg)
        if save_spec and spec_pack is not None:
            key = f"z{int(round(z_v))}"
            saved_spectra[key] = {
                "z": z_v, "tau": tau_v,
                "EK": spec_pack[0].tolist(),
                "EB": spec_pack[1].tolist(),
                "HM": spec_pack[2].tolist(),
                "JB": spec_pack[3].tolist(),
            }

    umax_cur = 0.0
    bmax_cur = b_rms0 * 3.0
    # Compute initial spectra and record
    record(0.0, z_start, sc_prev, 0.0, bmax_cur, IH0, xeH, Tb, save_spec=True, spec_pack=specs0)
    if save_z_rem and save_z_rem[0] >= z_start - 1e-6:
        save_z_rem.pop(0)

    # First-guess step size using initial parameters
    step = 0
    eps_sc_prev = 0.0
    while tau < tau_tot - 1e-12:
        kI_cur = sc_prev[1] / sc_prev[6] if sc_prev[6] > 0 else kp
        xe_cur = xeH + bg.x_He_saha(z)
        gd_cur = bg.gamma_dim(z, xe_cur)
        # Advective / Alfven CFL
        v_est = max(umax_cur + bmax_cur, math.sqrt(2.0 * sc_prev[1]) * 2.0, 1e-6)
        dt_cfl = cfl * dx / v_est
        # Overdamped TVA coupling stability limit: k_eff^2 * b_max^2 * dt / gamma_cur <= cfl*2
        # Use k_act = max(kI_cur, kp) conservatively at early steps
        if gd_cur > 1.0:
            k_act = max(kI_cur, kp) * 1.5
            dt_tva = cfl * 2.0 * gd_cur / max((k_act * bmax_cur)**2, 1e-12)
            # When strongly overdamped (gamma >> 10), linear ETD handles drag exactly; only dt_tva matters
            dt = min(dt_tva, dtau_max) if gd_cur > 10.0 else min(dt_cfl, dt_tva, dtau_max)
        else:
            dt = min(dt_cfl, dtau_max)
        # Cap step at next spectrum save redshift or tau_tot
        if tau + dt > tau_tot:
            dt = tau_tot - tau
        z_next_est = tau_to_z(tau + dt)
        if save_z_rem and z_next_est <= save_z_rem[0]:
            z_tgt = save_z_rem[0]
            tau_tgt = float(np.interp(z_tgt, zs_tab[::-1], taus_tab[::-1]))
            if tau_tgt > tau + 1e-12 and tau_tgt - tau < dt:
                dt = tau_tgt - tau
                z_next_est = z_tgt

        # Step recombination & baryon temperature over [z, z_next_est] using previous eps_sc (in cm^2/s^3)
        if couple_heating:
            xeH_next, Tb_next, gamma_avg = bg.step_recomb_thermal(z, z_next_est, xeH, Tb, eps_sc_prev)
        else:
            # Interpolate unheated standard history, still compute exact gamma_avg
            xeH_next = float(np.interp(z_next_est, zs_std[::-1], xeH_std[::-1]))
            Tb_next = float(np.interp(z_next_est, zs_std[::-1], Tb_std[::-1]))
            z_m = 0.5 * (z + z_next_est)
            xe_m = float(np.interp(z_m, zs_std[::-1], xe_std[::-1]))
            gamma_avg = bg.gamma_dim(z_m, xe_m)

        vmax_s, umax_s, bmax_s = solver.step(ux, uy, uz, bx, by, bz, dt, gamma_avg, nu, eta, hyper_order=hyper_order)
        tau += dt
        z_new = tau_to_z(tau)
        umax_cur, bmax_cur = umax_s, bmax_s
        step += 1

        # Determine if we save spectra or full diagnostics
        want_spec = False
        if save_z_rem and z_new <= save_z_rem[0] + 1e-6:
            want_spec = True
            save_z_rem.pop(0)

        sc_cur, spec_pack = solver.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=want_spec, hyper_order=hyper_order)

        # Accumulate exact trapezoidal energy & helicity ledger
        xHe_old = bg.x_He_saha(z); xHe_new = bg.x_He_saha(z_new)
        ad_old = bg.alpha_dim(z, xeH + xHe_old)
        ad_new = bg.alpha_dim(z_new, xeH_next + xHe_new)
        hr_old = bg.H_tilde_ratio(z)
        hr_new = bg.H_tilde_ratio(z_new)
        Q_drag += 0.5 * dt * (2.0 * ad_old * sc_prev[0] + 2.0 * ad_new * sc_cur[0])
        Q_hub  += 0.5 * dt * (hr_old * sc_prev[0] + hr_new * sc_cur[0])
        Q_nu   += 0.5 * dt * (nu * sc_prev[2] + nu * sc_cur[2])
        Q_eta  += 0.5 * dt * (eta * sc_prev[3] + eta * sc_cur[3])
        Q_hm   += 0.5 * dt * (2.0 * eta * sc_prev[5] + 2.0 * eta * sc_cur[5])
        s_drag += 0.5 * dt * (1.0 / max(ad_old, 1e-30) + 1.0 / max(ad_new, 1e-30))

        eps_sc_prev = (nu * sc_cur[2] + eta * sc_cur[3]) * (u0**2) * bg.Hm
        xeH = xeH_next; Tb = Tb_next; z = z_new; sc_prev = sc_cur

        # Record every 10 steps or at spectrum saves or end
        if want_spec or (step % 10 == 0) or (tau >= tau_tot - 1e-12):
            IH_v = 0.0
            if want_spec or (step % 50 == 0) or (tau >= tau_tot - 1e-12):
                IH_v, _, _ = solver.hosking_lowk(bx, by, bz, kmax_avg=max(2, int(kp // 4)))
            else:
                IH_v = hist["IH"][-1]
            record(tau, z, sc_cur, umax_cur, bmax_cur, IH_v, xeH, Tb, save_spec=want_spec, spec_pack=spec_pack)

    wall = time.perf_counter() - t_wall0
    solver.close()

    # Summary metrics
    dE = (sc_prev[0] + sc_prev[1]) - EB0
    res_E = abs(dE + Q_drag + Q_hub + Q_nu + Q_eta) / EB0
    res_H = abs((sc_prev[4] - HM0) + Q_hm) / max(abs(HM0), EB0 / kp)
    arr_z = np.array(hist["z"])
    arr_dq = np.array(hist["dQheat_rho_g_dlnz"])
    arr_ek = np.array(hist["EK"])
    arr_eb = np.array(hist["EB"])
    arr_kI = np.array(hist["kI_B"])
    arr_eps_heat = np.array(hist["eps_nu"]) + np.array(hist["eps_eta"])
    arr_eps_drag = np.array(hist["eps_drag"])

    # Peak heating redshift (d(Q_heat/rho_gamma)/d(-ln(1+z)))
    i_pk = int(np.argmax(arr_dq))
    z_peak_heat = float(arr_z[i_pk])
    dq_peak = float(arr_dq[i_pk])
    # Peak raw dimensionless heating rate eps_nu + eps_eta
    i_pk_e = int(np.argmax(arr_eps_heat))
    z_peak_eps = float(arr_z[i_pk_e])
    # Peak kinetic energy (saturation of turbulence buildup!)
    i_pk_k = int(np.argmax(arr_ek))
    z_peak_EK = float(arr_z[i_pk_k])
    # Peak EK/EB ratio
    ratio_kb = arr_ek / np.maximum(arr_eb, 1e-30)
    z_eq_max = float(arr_z[int(np.argmax(ratio_kb))])
    # Drag-to-heating crossover redshift (skip initial u=0 transient: look after z < 0.98 * z_start)
    valid_cross = np.where((arr_z < 0.95 * z_start) & (arr_eps_heat >= arr_eps_drag))[0]
    z_heat_gt_drag = float(arr_z[valid_cross[0]]) if len(valid_cross) > 0 else float("nan")
    # Maximum physical Mach number (v_rms / cs_tilde_neut)
    mach_rms_max = float(np.max(np.sqrt(2.0 * arr_ek)) * u0 / cs_tilde_neut)
    # Dissipation peak wavenumber at z~800 (check bottleneck / resolution!)
    diss_k_peak = {}
    for kname, sp in saved_spectra.items():
        eb_s = np.array(sp["EB"])
        ks = np.arange(len(eb_s), dtype=np.float64)
        dk = (ks ** (2 * hyper_order)) * eb_s
        diss_k_peak[kname] = int(np.argmax(dk))

    summary = {
        "params": {
            "N": N, "L_kpc": L_kpc, "B0_nG": B0_nG, "b_rms0": b_rms0,
            "u0_cm_s": u0, "kp": kp, "alpha_spec": alpha_spec, "spec_type": spec_type,
            "helicity_frac": helicity_frac, "seed": seed, "nu": nu, "eta": eta,
            "hyper_order": hyper_order,
            "z_start": z_start, "z_end": z_end, "cfl": cfl, "dtau_max": dtau_max,
            "couple_heating": couple_heating,
        },
        "steps": step, "wall_s": wall,
        "EB0": EB0, "EB_fin": float(sc_prev[1]), "EB_ratio": float(sc_prev[1] / EB0),
        "EK_max": float(np.max(arr_ek)), "EK_fin": float(sc_prev[0]),
        "HM0": HM0, "HM_fin": float(sc_prev[4]),
        "HM_ret": float(sc_prev[4] / HM0) if abs(HM0) > 1e-12 * EB0 / kp else 0.0,
        "kI0": float(kI0), "kI_fin": float(arr_kI[-1]),
        "xi_growth": float(kI0 / arr_kI[-1]) if arr_kI[-1] > 0 else 0.0,
        "f_heat_nu": float(Q_nu / EB0), "f_heat_eta": float(Q_eta / EB0),
        "f_heat_tot": float((Q_nu + Q_eta) / EB0),
        "f_drag": float(Q_drag / EB0), "f_hub": float(Q_hub / EB0),
        "res_E": float(res_E), "res_H": float(res_H),
        "z_peak_heat": z_peak_heat, "dq_peak": dq_peak, "z_peak_eps": z_peak_eps,
        "z_peak_EK": z_peak_EK, "z_eq_max": z_eq_max, "EK_EB_max": float(np.max(ratio_kb)),
        "z_heat_gt_drag": z_heat_gt_drag,
        "Tb_fin": float(Tb), "Tg_fin": float(bg.T0 * (1.0 + z_end)),
        "dTb_fin_K": float(Tb - Tb_std[-1]),
        "xe_fin": float(xeH + bg.x_He_saha(z_end)), "xe_std_fin": float(xe_std[-1]),
        "mach_rms_max": mach_rms_max,
        "divu_max": float(np.max(hist["divu"])), "divb_max": float(np.max(hist["divb"])),
        "diss_k_peak": diss_k_peak,
        "kmax_dealias": N / 3.0,
    }
    if not quiet:
        print(
            f"[N={N} h={helicity_frac:.2f} nu={nu:.1e} kp={kp:.0f} B0={B0_nG}nG L={L_kpc}kpc s={seed}] "
            f"{step} steps {wall:.1f}s | EBf/0={summary['EB_ratio']:.3f} kI:{kI0:.1f}->{arr_kI[-1]:.2f} "
            f"| f_heat={summary['f_heat_tot']:.3f} f_drag={summary['f_drag']:.3f} f_hub={summary['f_hub']:.3f} "
            f"| z_pk={z_peak_heat:.0f} z_h>d={z_heat_gt_drag:.0f} z_EK={z_peak_EK:.0f} "
            f"| HM_ret={summary['HM_ret']:.3f} resE={res_E:.1e} Ma_max={mach_rms_max:.2f}"
        )

    if out_prefix:
        os.makedirs(os.path.dirname(out_prefix) or ".", exist_ok=True)
        with open(out_prefix + "_summary.json", "w") as f:
            json.dump({"summary": summary, "spectra": saved_spectra}, f, indent=2)
        np.savez_compressed(out_prefix + "_hist.npz", **{k: np.array(v) for k, v in hist.items()})
    return summary, hist, saved_spectra


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=64)
    ap.add_argument("--threads", type=int, default=5)
    ap.add_argument("--L_kpc", type=float, default=8.0)
    ap.add_argument("--B0_nG", type=float, default=0.02)
    ap.add_argument("--kp", type=float, default=16.0)
    ap.add_argument("--alpha_spec", type=float, default=4.0)
    ap.add_argument("--spec_type", type=str, default="gauss")
    ap.add_argument("--h", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--nu", type=float, default=2e-3)
    ap.add_argument("--eta", type=float, default=2e-3)
    ap.add_argument("--hyper_order", type=int, default=1)
    ap.add_argument("--z_start", type=float, default=3000.0)
    ap.add_argument("--z_end", type=float, default=100.0)
    ap.add_argument("--cfl", type=float, default=0.25)
    ap.add_argument("--dtau_max", type=float, default=0.015)
    ap.add_argument("--no_couple", action="store_true")
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    run_cosmo_sim(
        N=args.N, nthreads=args.threads, L_kpc=args.L_kpc, B0_nG=args.B0_nG,
        kp=args.kp, alpha_spec=args.alpha_spec, spec_type=args.spec_type,
        helicity_frac=args.h, seed=args.seed, nu=args.nu, eta=args.eta,
        hyper_order=args.hyper_order,
        z_start=args.z_start, z_end=args.z_end, cfl=args.cfl, dtau_max=args.dtau_max,
        couple_heating=(not args.no_couple), out_prefix=args.out,
    )

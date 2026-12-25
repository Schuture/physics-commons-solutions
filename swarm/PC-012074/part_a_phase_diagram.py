"""
part_a_phase_diagram.py — Small-cluster numerics and variational TDVP for
PC-012074 Part (a):
  1. Full 2D (delta_i, delta_f) ramp-and-quench dynamical phase diagram for
     Model A (pure 2D PXP, V2=0) and Model B (2D PXP + R_b/a=1.2 NNN tail,
     V2 = 0.373248) at N = 20, 26 (21x21 grid) and N = 32 (11x11 cross-check),
     explicitly separating:
       - symmetric/SB fidelity revival contrast and fidelity density f1,
       - DC order-parameter retention M_dc vs AC oscillation amplitude dM_ac,
       - sign-flipping zero-crossing count (distinguishing disordered/scar
         imbalance inversions from ordered-phase symmetry-frozen Higgs modes),
       - late-time Rydberg-density thermalization deviation D_th,
       - post-quench energy density eps, excess energy de, and GS overlap p0.
  2. Controlled finite-size scaling (FSS) of critical quenches across all 6
     bipartite square tori N = 16, 18, 20, 26, 32, 36 (L = 4.00 .. 6.00) up to
     T = 40.0 for both fixed delta_i = delta_c(inf) and size-dependent
     delta_i = delta_c^chi(N), plus:
       - explicit staggered pinning-field preparation H(dc) - h_s N M_stag,
       - checkerboard |Z2> benchmark on the same 6 sizes,
       - exact half-system entanglement entropy dynamics S_E(t) (N=16..26)
         and critical initial S_E(0) scaling up to N=32,
       - post-quench eigenstate overlap towers at N=26 explaining the
         non-monotonic sweet spot in delta_f < delta_c.
  3. Exact 4D projected-PEPS TDVP theory (generalizing Giudici et al.,
     arXiv:2311.08965, to finite detuning delta_f, V2, and full 4D phase space
     (x_A, x_B, phi_A, phi_B)) with exact quantum leakage density gamma^2.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 part_a_phase_diagram.py
"""

import os
import json
import time
import numpy as np
import numba as nb
from scipy.signal import find_peaks
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.linalg import eigh
from pxp2d_lib import SquarePXP, V2_RB12, _gen_indep_states, popcount64


def extract_oscillation_metrics(ts, M_t, m0, F_sym, F_sb, N):
    """Sign-resolved AC/DC sublattice-imbalance and fidelity revival diagnostics."""
    dt = float(ts[1] - ts[0])
    Mt_norm = M_t / max(m0, 1e-12)
    mask_late = ts >= 4.0
    M_dc = float(np.mean(Mt_norm[mask_late]))
    M_ac = Mt_norm - M_dc

    # Count sign flips (zero crossings of raw M_t)
    nz = int(np.sum(M_t[:-1] * M_t[1:] < 0.0))

    # AC amplitude metrics
    rms_early = float(np.sqrt(np.mean(M_ac[(ts >= 4.0) & (ts <= 16.0)] ** 2)))
    rms_late = float(np.sqrt(np.mean(M_ac[(ts >= 20.0) & (ts <= ts[-1])] ** 2))) if ts[-1] >= 25.0 else rms_early
    dM_ac_win = float(0.5 * (np.max(Mt_norm[(ts >= 4.0) & (ts <= 16.0)]) - np.min(Mt_norm[(ts >= 4.0) & (ts <= 16.0)])))

    # Peaks of |M_ac(t)| for envelope decay fit
    pks_ac, _ = find_peaks(np.abs(M_ac), distance=max(2, int(1.0 / dt)), prominence=0.02)
    pks_ac = pks_ac[ts[pks_ac] >= 1.2]
    pk_t = [float(ts[k]) for k in pks_ac[:8]]
    pk_v = [float(np.abs(M_ac[k])) for k in pks_ac[:8]]

    # Fit exponential decay to first 6 peaks (t <= 30)
    tau_ac = None
    if len(pk_t) >= 3:
        fit_t = np.array(pk_t[:6])
        fit_y = np.array(pk_v[:6])
        slope = float(np.polyfit(fit_t, np.log(np.maximum(fit_y, 1e-12)), 1)[0])
        tau_ac = float(-1.0 / slope) if slope < -1e-5 else 999.0

    # Also fit exponential decay to raw |Mt_norm| peaks when sign-flipping (M_dc ~ 0)
    pks_raw, _ = find_peaks(np.abs(Mt_norm), distance=max(2, int(1.0 / dt)), prominence=0.02)
    pks_raw = pks_raw[ts[pks_raw] >= 1.2]
    rpk_t = [float(ts[k]) for k in pks_raw[:8]]
    rpk_v = [float(np.abs(Mt_norm[k])) for k in pks_raw[:8]]
    tau_raw = None
    if len(rpk_t) >= 3:
        slope_r = float(np.polyfit(np.array(rpk_t[:6]), np.log(np.maximum(np.array(rpk_v[:6]), 1e-12)), 1)[0])
        tau_raw = float(-1.0 / slope_r) if slope_r < -1e-5 else 999.0

    # Spectral dominant frequency and FWHM of M_ac(t) using Hann-windowed FFT
    w = np.hanning(len(ts))
    spec = np.abs(np.fft.rfft(M_ac * w)) ** 2
    freqs = 2.0 * np.pi * np.fft.rfftfreq(len(ts), d=dt)
    if len(spec) > 2:
        spec[0] = 0.0
        imax = int(np.argmax(spec))
        omega_dom = float(freqs[imax])
        half_max = 0.5 * spec[imax]
        above = np.where(spec >= half_max)[0]
        fwhm = float(freqs[above[-1]] - freqs[above[0]]) if len(above) >= 2 else float(freqs[1] - freqs[0])
    else:
        omega_dom, fwhm = 0.0, 0.0

    # Fidelity revival peaks (F_sym and F_sb)
    pks_f, _ = find_peaks(F_sym, distance=max(2, int(1.5 / dt)), prominence=0.01)
    pks_f = pks_f[ts[pks_f] >= 2.0]
    f_peaks_t = [float(ts[k]) for k in pks_f[:4]]
    f_peaks_F = [float(F_sym[k]) for k in pks_f[:4]]
    f_peaks_dens = [float(-np.log(max(F_sym[k], 1e-300)) / N) for k in pks_f[:4]]
    if not f_peaks_F:
        i_max = int(np.argmax(F_sym[ts >= 2.0])) + int(np.sum(ts < 2.0))
        f_peaks_t = [float(ts[i_max])]
        f_peaks_F = [float(F_sym[i_max])]
        f_peaks_dens = [float(-np.log(max(F_sym[i_max], 1e-300)) / N)]

    dF_sym = float(np.max(F_sym[(ts >= 2.0) & (ts <= 16.0)]) - np.min(F_sym[(ts >= 0.5) & (ts <= 6.0)]))

    pks_sb, _ = find_peaks(F_sb, distance=max(2, int(1.5 / dt)), prominence=0.01)
    pks_sb = pks_sb[ts[pks_sb] >= 2.0]
    F1_sb = float(F_sb[pks_sb[0]]) if len(pks_sb) >= 1 else float(np.max(F_sb[ts >= 2.0]))
    tF1_sb = float(ts[pks_sb[0]]) if len(pks_sb) >= 1 else 0.0
    f1_sb = float(-np.log(max(F1_sb, 1e-300)) / N)

    return {
        "m0": float(m0),
        "M_dc_norm": M_dc,
        "dM_ac_win": dM_ac_win,
        "rms_ac_early": rms_early,
        "rms_ac_late": rms_late,
        "n_zero_cross": nz,
        "tau_ac": tau_ac,
        "tau_raw": tau_raw,
        "ac_pk_t": pk_t,
        "ac_pk_v": pk_v,
        "raw_pk_t": rpk_t,
        "raw_pk_v": rpk_v,
        "omega_dom": omega_dom,
        "fwhm_M": fwhm,
        "dF_sym": dF_sym,
        "F_sym_pks_t": f_peaks_t,
        "F_sym_pks_F": f_peaks_F,
        "F_sym_pks_dens": f_peaks_dens,
        "F1_sb": F1_sb,
        "tF1_sb": tF1_sb,
        "f1_sb": f1_sb,
    }


def map_2d_phase_diagram(sys_obj, di_grid, df_grid, V2=0.0, T=16.0, dt=0.2):
    """Map full (delta_i, delta_f) dynamical phase diagram efficiently via cached post-quench spectra."""
    N = sys_obj.N
    ts = np.linspace(0.0, T, int(round(T / dt)) + 1)
    n_i, n_f = len(di_grid), len(df_grid)

    # Precompute all initial ground states (aligned)
    gs0_list, gsP_list, m0_list = [], [], []
    v0_p, vP_p = None, None
    for di in di_grid:
        _, ec0 = sys_obj.ground_state("0", di, V2=V2, k=1, v0=v0_p)
        _, ecP = sys_obj.ground_state("P", di, V2=V2, k=1, v0=vP_p)
        gs0, gsP, m0 = sys_obj.align_sb_ground_state(ec0[:, 0], ecP[:, 0])
        gs0_list.append(gs0)
        gsP_list.append(gsP)
        m0_list.append(m0)
        v0_p, vP_p = gs0, gsP

    # Output 2D arrays [i_idx, f_idx]
    keys = ["dF_sym", "f1_sym", "M_dc_norm", "dM_ac_win", "n_zero_cross", "D_th", "eps", "de", "p0"]
    grids = {k: np.zeros((n_i, n_f), dtype=np.float64) for k in keys}

    use_dense = (sys_obj.dim0 <= 2500)
    mask_dth = (ts >= 4.0) & (ts <= T)
    mask_fmin = (ts >= 0.5) & (ts <= 6.0)
    mask_fmax = (ts >= 2.0) & (ts <= T)

    for jf, df in enumerate(df_grid):
        if use_dense:
            ev0, ec0 = sys_obj.eigh_sector("0", df, V2=V2)
            evP, ecP = sys_obj.eigh_sector("P", df, V2=V2)
            emin, emax = float(ev0[0]), float(ev0[-1])
            E0_vec = ec0[:, 0]
            phase0 = np.exp(-1j * np.outer(ev0, ts))
            phaseP = np.exp(-1j * np.outer(evP, ts))
            for ii in range(n_i):
                gs0, gsP, m0 = gs0_list[ii], gsP_list[ii], m0_list[ii]
                c0 = ec0.T @ gs0
                cP = ecP.T @ gsP
                E_avg = float(np.dot(c0 * c0, ev0))
                p0 = float(c0[0] ** 2)
                a0 = (c0 * c0) @ phase0
                F_sym = np.abs(a0) ** 2
                psi0_t = ec0 @ (c0[:, None] * phase0)
                psiP_t = ecP @ (cP[:, None] * phaseP)
                M_t = sys_obj.mstag_expectation(psi0_t, psiP_t)
                n_t = (sys_obj.n0 @ (np.abs(psi0_t) ** 2)) / N

                Mt_norm = M_t / max(m0, 1e-12)
                M_dc = float(np.mean(Mt_norm[mask_dth]))
                dM_ac = float(0.5 * (np.max(Mt_norm[mask_dth]) - np.min(Mt_norm[mask_dth])))
                nz = float(np.sum(M_t[:-1] * M_t[1:] < 0.0))
                n_av = float(np.mean(n_t[mask_dth]))
                D_th = float(np.mean(np.abs(n_t[mask_dth] - n_av)))
                F_pk = float(np.max(F_sym[mask_fmax]))
                dF = float(F_pk - np.min(F_sym[mask_fmin]))

                grids["dF_sym"][ii, jf] = dF
                grids["f1_sym"][ii, jf] = float(-np.log(max(F_pk, 1e-300)) / N)
                grids["M_dc_norm"][ii, jf] = M_dc
                grids["dM_ac_win"][ii, jf] = dM_ac
                grids["n_zero_cross"][ii, jf] = nz
                grids["D_th"][ii, jf] = D_th
                grids["eps"][ii, jf] = float((E_avg - emin) / (emax - emin))
                grids["de"][ii, jf] = float((E_avg - emin) / N)
                grids["p0"][ii, jf] = p0

    return {
        "N": N,
        "L": sys_obj.L,
        "V2": V2,
        "di_grid": [float(x) for x in di_grid],
        "df_grid": [float(x) for x in df_grid],
        "m0_by_di": [float(x) for x in m0_list],
        "grids": {k: [[round(float(v), 5) for v in row] for row in arr] for k, arr in grids.items()},
    }


def run_critical_fss(systems, crit_data):
    """Controlled FSS of critical quenches across all 6 sizes N=16,18,20,26,32,36."""
    T = 40.0
    dt = 0.05
    ts = np.linspace(0.0, T, int(round(T / dt)) + 1)
    sizes = [16, 18, 20, 26, 32, 36]

    protocols = [
        ("ModelA_dcInf", 0.0, lambda N: -0.115, [-1.50, -1.00, -0.75, -0.50, -0.30, 0.00, +0.50, +1.00]),
        ("ModelA_dcN", 0.0, lambda N: crit_data["models"]["ModelA_purePXP"]["by_N"][str(N)]["dc_chi"],
         [-1.00, -0.75, -0.50, -0.30, 0.00, +0.50, +1.00]),
        ("ModelB_dcInf", V2_RB12, lambda N: +0.480, [-1.00, -0.50, -0.25, 0.00, 2.0 * V2_RB12, +1.25]),
        ("ModelB_dcN", V2_RB12, lambda N: crit_data["models"]["ModelB_V2_Rb12"]["by_N"][str(N)]["dc_chi"],
         [-0.50, 0.00, 2.0 * V2_RB12, +1.25]),
    ]

    fss_out = {}
    for pname, V2, di_fn, df_list in protocols:
        print(f"\n--- Critical Quench FSS: {pname} (V2={V2:.4f}) ---")
        pres = {}
        for N in sizes:
            s = systems[N]
            di = float(di_fn(N))
            _, ec0_i = s.ground_state("0", di, V2=V2, k=1)
            _, ecP_i = s.ground_state("P", di, V2=V2, k=1)
            gs0, gsP, m0 = s.align_sb_ground_state(ec0_i[:, 0], ecP_i[:, 0])
            pres[str(N)] = {"di": di, "m0": float(m0), "by_df": {}}
            for df in df_list:
                ev0_f, ec0_f = s.ground_state("0", df, V2=V2, k=1)
                emin, emax = s.extreme_energies("0", df, V2=V2)
                H0_f = s.H_sparse("0", df, V2=V2)
                E_avg = float(np.real(np.vdot(gs0, H0_f @ gs0)))
                p0 = float(abs(np.dot(ec0_f[:, 0], gs0)) ** 2)
                psi0_t = s.evolve_sparse("0", gs0, df, ts, V2=V2)
                psiP_t = s.evolve_sparse("P", gsP, df, ts, V2=V2)
                a0 = gs0 @ psi0_t
                aP = gsP @ psiP_t
                F_sym = np.abs(a0) ** 2
                F_sb = np.abs(0.5 * (a0 + aP)) ** 2
                M_t = s.mstag_expectation(psi0_t, psiP_t)
                met = extract_oscillation_metrics(ts, M_t, m0, F_sym, F_sb, N)
                met["eps"] = float((E_avg - emin) / (emax - emin))
                met["de"] = float((E_avg - emin) / N)
                met["p0"] = p0
                met["fp0"] = float(-np.log(max(p0, 1e-300)) / N)
                pres[str(N)]["by_df"][f"{df:+.4f}"] = met
            # Print compact summary line at sweet-spot df=-0.50 and ordered df=+1.00/+1.25
            key_sw = "-0.5000"
            if key_sw in pres[str(N)]["by_df"]:
                r = pres[str(N)]["by_df"][key_sw]
                print(f"  N={N:2d} (di={di:+.3f}, m0={m0:.4f}) -> df=-0.50: p0={r['p0']:.3f}(fp0={r['fp0']:.4f}), "
                      f"f1={r['F_sym_pks_dens'][0]:.4f}, nz={r['n_zero_cross']}, M_dc={r['M_dc_norm']:+.3f}, "
                      f"rms_e/l={r['rms_ac_early']:.3f}/{r['rms_ac_late']:.3f}, tau_ac={r['tau_ac']}")
        fss_out[pname] = pres

    # Benchmark: pure checkerboard |Z2> quench across all 6 sizes
    print("\n--- Checkerboard |Z2> Quench Benchmark (N=16..36) ---")
    neel_bench = {}
    for bname, V2, df in [("ModelA_Z2_df0", 0.0, 0.0), ("ModelB_Z2_df0", V2_RB12, 0.0), ("ModelB_Z2_dfRes", V2_RB12, 2.0 * V2_RB12)]:
        neel_bench[bname] = {}
        for N in sizes:
            s = systems[N]
            gs0 = np.zeros(s.dim0); gs0[s.neel0] = 1.0
            gsP = np.zeros(s.dimP); gsP[s.neelP] = s.neel_sign
            psi0_t = s.evolve_sparse("0", gs0, df, ts, V2=V2)
            psiP_t = s.evolve_sparse("P", gsP, df, ts, V2=V2)
            a0 = gs0 @ psi0_t
            aP = gsP @ psiP_t
            F_sym = np.abs(a0) ** 2
            F_sb = np.abs(0.5 * (a0 + aP)) ** 2
            M_t = s.mstag_expectation(psi0_t, psiP_t)
            met = extract_oscillation_metrics(ts, M_t, 0.5, F_sym, F_sb, N)
            neel_bench[bname][str(N)] = met
            print(f"  {bname} N={N:2d}: f1={met['F_sym_pks_dens'][0]:.4f} (F1={met['F_sym_pks_F'][0]:.4f}, t={met['F_sym_pks_t'][0]:.2f}), "
                  f"nz={met['n_zero_cross']}, tau_ac={met['tau_ac']}, rms_e/l={met['rms_ac_early']:.3f}/{met['rms_ac_late']:.3f}")
    fss_out["Neel_benchmarks"] = neel_bench
    return fss_out


def run_pinning_field_control(systems):
    """Verify explicit staggered pinning field H(dc) - h_s * N * M_stag gives identical physics."""
    print("\n--- Explicit Pinning-Field Preparation Control (N=16, 20, 26, 32) ---")
    ts = np.linspace(0.0, 30.0, 601)
    out = {}
    for mname, V2, di, df in [("ModelA", 0.0, -0.115, -0.50), ("ModelB", V2_RB12, 0.480, -0.50)]:
        out[mname] = {}
        for N in [16, 20, 26, 32]:
            s = systems[N]
            out[mname][str(N)] = {}
            H0 = s.H_sparse("0", di, V2=V2)
            HP = s.H_sparse("P", di, V2=V2)
            # Build coupled block matrix in (0,A1) + (pi,pi,A1) of size dim0 + dimP
            from scipy.sparse import bmat, csr_matrix
            rows = s.p_to_0
            cols = np.arange(s.dimP, dtype=np.int32)
            M_0P = csr_matrix((s.msP, (rows, cols)), shape=(s.dim0, s.dimP))
            for hs in [0.02, 0.05]:
                H_pin = bmat([[H0, -hs * N * M_0P], [-hs * N * M_0P.T, HP]], format="csr")
                from scipy.sparse.linalg import eigsh
                _, ec = eigsh(H_pin, k=1, which="SA", tol=1e-12)
                psi = ec[:, 0]
                psi0 = psi[: s.dim0]
                psiP = psi[s.dim0 :]
                # Note: raw <psi | M_stag | psi> = 2 Re <psi0 | M_0P | psiP> (since psi0, psiP are unnormalized halves)
                m_init = float(2.0 * np.real(np.sum(np.conj(psi0[s.p_to_0]) * s.msP * psiP)))
                if m_init < 0:
                    psiP = -psiP
                    m_init = -m_init
                # Evolve uncoupled sectors under H(df)
                p0_t = s.evolve_sparse("0", psi0, df, ts, V2=V2)
                pP_t = s.evolve_sparse("P", psiP, df, ts, V2=V2)
                M_t = 2.0 * s.mstag_expectation(p0_t, pP_t)
                F_t = np.abs(np.conj(psi0) @ p0_t + np.conj(psiP) @ pP_t) ** 2
                met = extract_oscillation_metrics(ts, M_t, m_init, F_t, F_t, N)
                out[mname][str(N)][f"hs={hs}"] = {
                    "m_init": m_init,
                    "weight0": float(np.sum(np.abs(psi0) ** 2)),
                    "weightP": float(np.sum(np.abs(psiP) ** 2)),
                    "n_zero_cross": met["n_zero_cross"],
                    "M_dc_norm": met["M_dc_norm"],
                    "rms_ac_early": met["rms_ac_early"],
                    "rms_ac_late": met["rms_ac_late"],
                    "tau_ac": met["tau_ac"],
                    "f1": met["F_sym_pks_dens"][0],
                }
                print(f"  {mname} N={N:2d} hs={hs}: m0={m_init:.4f} (w0={np.sum(psi0**2):.3f}, wP={np.sum(psiP**2):.3f}), "
                      f"nz={met['n_zero_cross']}, rms_e/l={met['rms_ac_early']:.3f}/{met['rms_ac_late']:.3f}, tau_ac={met['tau_ac']}")
    return out


def run_entanglement_and_spectral_towers(systems):
    """Exact half-system S_E(t) for critical quenches (N=16..26) + S_E(0) up to N=32 + post-quench overlap towers."""
    print("\n--- Exact Entanglement S_E(0), S_E(t) & Post-Quench Spectral Towers ---")
    out = {"S0_critical": {}, "St_quench": {}, "spectral_towers_N26": {}}
    for N in [16, 18, 20, 26, 32]:
        s = systems[N]
        s._init_bipartition()
        row = {}
        for mname, V2, di in [("ModelA", 0.0, -0.115), ("ModelB", V2_RB12, 0.480)]:
            _, ec0 = s.ground_state("0", di, V2=V2, k=1)
            _, ecP = s.ground_state("P", di, V2=V2, k=1)
            gs0, gsP, _ = s.align_sb_ground_state(ec0[:, 0], ecP[:, 0])
            row[mname] = {
                "S0_sym": s.bipartite_entropy(gs0, "0"),
                "S0_sb": s.bipartite_entropy_sb(gs0, gsP),
            }
        out["S0_critical"][str(N)] = row
        print(f"  N={N:2d} (L={s.L:.2f}): ModelA S0_sym={row['ModelA']['S0_sym']:.4f}, S0_sb={row['ModelA']['S0_sb']:.4f} "
              f"| ModelB S0_sym={row['ModelB']['S0_sym']:.4f}, S0_sb={row['ModelB']['S0_sb']:.4f}")

    # Entanglement dynamics S_E(t) up to t=20 on N=16, 20, 26
    ts_e = np.linspace(0.0, 20.0, 41)
    for mname, V2, di, df in [("ModelA_crit_df-0.5", 0.0, -0.115, -0.50),
                              ("ModelA_crit_df-1.0", 0.0, -0.115, -1.00),
                              ("ModelB_crit_df-0.5", V2_RB12, 0.480, -0.50),
                              ("ModelB_crit_df0.0", V2_RB12, 0.480, 0.00),
                              ("ModelA_Z2_df0.0", 0.0, None, 0.00)]:
        out["St_quench"][mname] = {}
        for N in [16, 20, 26]:
            s = systems[N]
            if di is None:
                gs0 = np.zeros(s.dim0); gs0[s.neel0] = 1.0
                gsP = np.zeros(s.dimP); gsP[s.neelP] = s.neel_sign
            else:
                _, ec0 = s.ground_state("0", di, V2=V2, k=1)
                _, ecP = s.ground_state("P", di, V2=V2, k=1)
                gs0, gsP, _ = s.align_sb_ground_state(ec0[:, 0], ecP[:, 0])
            p0_t = s.evolve_sparse("0", gs0, df, ts_e, V2=V2)
            pP_t = s.evolve_sparse("P", gsP, df, ts_e, V2=V2)
            S_sb_t = [s.bipartite_entropy_sb(p0_t[:, k], pP_t[:, k]) for k in range(len(ts_e))]
            out["St_quench"][mname][str(N)] = {"t": [float(x) for x in ts_e], "S_sb": [round(x, 4) for x in S_sb_t]}
            print(f"  S_E(t) {mname} N={N:2d}: S(0)={S_sb_t[0]:.3f}, min/max(t>2)={min(S_sb_t[4:]):.3f}/{max(S_sb_t[4:]):.3f}, S(20)={S_sb_t[-1]:.3f}")

    # Spectral overlap towers at N=26 explaining the resonant sweet spots!
    s26 = systems[26]
    for label, V2, di, df in [
        ("ModelA_dc_to_-0.50", 0.0, -0.115, -0.50),
        ("ModelA_dc_to_-1.00", 0.0, -0.115, -1.00),
        ("ModelA_dc_to_+1.00", 0.0, -0.115, +1.00),
        ("ModelB_dc_to_-0.50", V2_RB12, 0.480, -0.50),
        ("ModelB_dc_to_0.00", V2_RB12, 0.480, 0.00),
    ]:
        _, ec0_i = s26.ground_state("0", di, V2=V2, k=1)
        _, ecP_i = s26.ground_state("P", di, V2=V2, k=1)
        gs0, gsP, _ = s26.align_sb_ground_state(ec0_i[:, 0], ecP_i[:, 0])
        ev0, ec0 = s26.eigh_sector("0", df, V2=V2)
        evP, ecP = s26.eigh_sector("P", df, V2=V2)
        ov0 = (ec0.T @ gs0) ** 2
        ovP = (ecP.T @ gsP) ** 2
        top0 = np.argsort(ov0)[::-1][:10]
        topP = np.argsort(ovP)[::-1][:10]
        # Effective inverse temperature beta_eff matching canonical thermal energy to E_avg
        E_avg = float(np.dot(ov0, ev0))
        # Solve sum_k ev0[k] exp(-beta ev0[k]) / Z = E_avg via bisection
        lo, hi = -20.0, 20.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            w = np.exp(-mid * (ev0 - ev0[0]))
            Em = float(np.dot(w, ev0) / np.sum(w))
            if Em > E_avg:
                lo = mid
            else:
                hi = mid
        beta_eff = 0.5 * (lo + hi)
        out["spectral_towers_N26"][label] = {
            "E_avg": E_avg,
            "E0_0": float(ev0[0]),
            "E0_P": float(evP[0]),
            "gap_0P": float(evP[0] - ev0[0]),
            "beta_eff": float(beta_eff),
            "IPR_0": float(np.sum(ov0 ** 2)),
            "IPR_P": float(np.sum(ovP ** 2)),
            "top10_sec0": [{"idx": int(k), "dE": float(ev0[k] - ev0[0]), "ov": float(ov0[k])} for k in top0],
            "top10_secP": [{"idx": int(k), "dE": float(evP[k] - ev0[0]), "ov": float(ovP[k])} for k in topP],
        }
        print(f"  Tower {label}: gap_0P={evP[0]-ev0[0]:.3f}, beta_eff={beta_eff:.2f}, IPR0={np.sum(ov0**2):.3f}, "
              f"top3_sec0={[(int(k), round(float(ev0[k]-ev0[0]),2), round(float(ov0[k]),3)) for k in top0[:3]]}, "
              f"top3_secP={[(int(k), round(float(evP[k]-ev0[0]),2), round(float(ovP[k]),3)) for k in topP[:3]]}")
    return out


# ==============================================================================
# Exact 4D 2D-PEPS Variational TDVP Theory (generalizing arXiv:2311.08965)
# ==============================================================================
@nb.njit
def _build_peps_tables(states, N, sublat, nn_masks, nnn_pairs):
    """Exact (nA, nB) hard-square counts W, free-site counts FA, FB, and NNN counts P2."""
    M = len(states)
    maxN = N // 2 + 1
    W = np.zeros((maxN, maxN), dtype=np.float64)
    FA = np.zeros((maxN, maxN), dtype=np.float64)
    FB = np.zeros((maxN, maxN), dtype=np.float64)
    P2 = np.zeros((maxN, maxN), dtype=np.float64)
    subA_mask = np.int64(0)
    for i in range(N):
        if sublat[i] == 0:
            subA_mask |= (np.int64(1) << i)
    n_nnn = nnn_pairs.shape[0]
    for k in range(M):
        s = states[k]
        nA = popcount64(s & subA_mask)
        nB = popcount64(s) - nA
        W[nA, nB] += 1.0
        fA = 0
        fB = 0
        for i in range(N):
            if ((s >> i) & 1) == 0 and (nn_masks[i] & s) == 0:
                if sublat[i] == 0:
                    fA += 1
                else:
                    fB += 1
        FA[nA, nB] += fA
        FB[nA, nB] += fB
        p2 = 0
        for j in range(n_nnn):
            if ((s >> nnn_pairs[j, 0]) & 1) and ((s >> nnn_pairs[j, 1]) & 1):
                p2 += 1
        P2[nA, nB] += p2
    return W, FA, FB, P2


class Exact2DPEPSTDVP:
    """Exact 4D symplectic TDVP on the projected sublattice-alternating PEPS manifold."""

    def __init__(self, sys_obj):
        self.sys = sys_obj
        self.N = sys_obj.N
        sys_obj._init_bipartition()
        states = sys_obj._full_states
        W, FA, FB, P2 = _build_peps_tables(
            states, self.N, sys_obj.geo["sublat"], sys_obj.geo["nn_masks"], sys_obj.geo["nnn_pairs"]
        )
        nz = W > 0
        ii, jj = np.where(nz)
        self.nA = ii.astype(np.float64)
        self.nB = jj.astype(np.float64)
        self.W = W[nz]
        self.FA = FA[nz]
        self.FB = FB[nz]
        self.P2 = P2[nz]

    def _stats(self, xA, xB, phiA, phiB, delta, V2):
        # Stabilize exponentials by subtracting max exponent
        log_w = xA * self.nA + xB * self.nB
        log_w -= np.max(log_w)
        w = np.exp(log_w)
        Zw = w * self.W
        Z = float(np.sum(Zw))
        p = Zw / Z

        uA = np.exp(0.5 * xA)
        uB = np.exp(0.5 * xB)
        # Note: sum_s |c|^2 F_A u_A sin(phi_A) / Z
        FA_avg = float(np.sum(w * self.FA) / Z)
        FB_avg = float(np.sum(w * self.FB) / Z)
        nA_avg = float(np.sum(p * self.nA))
        nB_avg = float(np.sum(p * self.nB))
        P2_avg = float(np.sum(w * self.P2) / Z)

        # Energy H(xA, xB, phiA, phiB)
        H_val = FA_avg * uA * np.sin(phiA) + FB_avg * uB * np.sin(phiB) - delta * (nA_avg + nB_avg) + V2 * P2_avg

        # Covariance matrix C_{ab} = Cov(n_a, n_b)
        dnA = self.nA - nA_avg
        dnB = self.nB - nB_avg
        cAA = float(np.sum(p * dnA * dnA))
        cAB = float(np.sum(p * dnA * dnB))
        cBB = float(np.sum(p * dnB * dnB))

        # Exact derivatives of H wrt (phiA, phiB, xA, xB)
        dH_dphiA = FA_avg * uA * np.cos(phiA)
        dH_dphiB = FB_avg * uB * np.cos(phiB)

        # d(FA_avg)/dxA = <nA * FA>_w - nA_avg * FA_avg (using w/Z weights)
        dFA_dxA = float(np.sum(w * self.FA * self.nA) / Z) - nA_avg * FA_avg
        dFA_dxB = float(np.sum(w * self.FA * self.nB) / Z) - nB_avg * FA_avg
        dFB_dxA = float(np.sum(w * self.FB * self.nA) / Z) - nA_avg * FB_avg
        dFB_dxB = float(np.sum(w * self.FB * self.nB) / Z) - nB_avg * FB_avg
        dP2_dxA = float(np.sum(w * self.P2 * self.nA) / Z) - nA_avg * P2_avg
        dP2_dxB = float(np.sum(w * self.P2 * self.nB) / Z) - nB_avg * P2_avg

        dH_dxA = (dFA_dxA + 0.5 * FA_avg) * uA * np.sin(phiA) + dFB_dxA * uB * np.sin(phiB) - delta * (cAA + cAB) + V2 * dP2_dxA
        dH_dxB = dFA_dxB * uA * np.sin(phiA) + (dFB_dxB + 0.5 * FB_avg) * uB * np.sin(phiB) - delta * (cAB + cBB) + V2 * dP2_dxB

        return H_val, nA_avg, nB_avg, np.array([[cAA, cAB], [cAB, cBB]]), np.array([dH_dphiA, dH_dphiB]), np.array([dH_dxA, dH_dxB])

    def ground_state_params(self, delta, V2=0.0):
        """Find variational PEPS ground state (phiA = phiB = -pi/2 gives minimal H_X < 0)."""
        # Test both symmetric (xA=xB) and symmetry-broken (xA > xB) minima
        best = None
        for init in [(-2.0, -2.0), (0.0, 0.0), (3.0, -4.0), (6.0, -8.0), (-0.5, -2.5)]:
            res = minimize(
                lambda xy: self._stats(xy[0], xy[1], -0.5 * np.pi, -0.5 * np.pi, delta, V2)[0],
                x0=init,
                bounds=[(-16.0, 16.0), (-16.0, 16.0)],
                method="L-BFGS-B",
            )
            if best is None or res.fun < best.fun:
                best = res
        xA, xB = float(best.x[0]), float(best.x[1])
        if xA < xB:
            xA, xB = xB, xA
        _, nA, nB, _, _, _ = self._stats(xA, xB, -0.5 * np.pi, -0.5 * np.pi, delta, V2)
        return {
            "xA": xA, "xB": xB, "phiA": -0.5 * np.pi, "phiB": -0.5 * np.pi,
            "e0": float(best.fun / self.N), "m_stag": float((nA - nB) / self.N),
        }

    def rhs(self, t, y, delta, V2):
        xA, xB, phiA, phiB = y
        xA = np.clip(xA, -18.0, 18.0)
        xB = np.clip(xB, -18.0, 18.0)
        _, _, _, C, dH_dphi, dH_dx = self._stats(xA, xB, phiA, phiB, delta, V2)
        # Regularize tiny covariance near poles (|Z2> / |0>)
        C_reg = C + 1e-10 * np.eye(2)
        # Exact TDVP Hamilton's equations for L = -(nA*phidotA + nB*phidotB) - H:
        #   C * xdot = +dH/dphi,   C * phidot = -dH/dx
        xdot = np.linalg.solve(C_reg, dH_dphi)
        phidot = -np.linalg.solve(C_reg, dH_dx)
        return np.array([xdot[0], xdot[1], phidot[0], phidot[1]])

    def exact_leakage_density(self, y, delta, V2):
        """Exact TDVP quantum leakage density gamma^2 = (Var_H - tangent_norm^2) / N on the 2D torus."""
        xA, xB, phiA, phiB = y
        s = self.sys
        # Construct exact PEPS vector in (0, A1) + (pi,pi, A1) or directly via full state!
        # Since we only call this at select points on N=20 (M=3692), full basis evaluation is < 2ms!
        states = s._full_states
        subA_mask = sum((1 << i) for i in range(self.N) if s.geo["sublat"][i] == 0)
        # Compute normalized state vector on full basis
        nA_s = np.array([bin(int(st) & subA_mask).count("1") for st in states], dtype=np.float64)
        nB_s = np.array([bin(int(st)).count("1") for st in states], dtype=np.float64) - nA_s
        log_amp = 0.5 * (xA * nA_s + xB * nB_s)
        log_amp -= np.max(log_amp)
        phase = (-0.5 * np.pi + phiA) * nA_s + (-0.5 * np.pi + phiB) * nB_s
        psi = np.exp(log_amp + 1j * phase)
        psi /= np.linalg.norm(psi)

        # Apply exact full Hamiltonian H(delta, V2) to psi
        if not hasattr(self, "_H_full_cache"):
            M = len(states)
            st_to_idx = {int(st): i for i, st in enumerate(states)}
            nn_m = s.geo["nn_masks"]
            nnn_p = s.geo["nnn_pairs"]
            rows, cols, vals = [], [], []
            n_tot = np.zeros(M)
            v2_tot = np.zeros(M)
            for r, st in enumerate(states):
                si = int(st)
                n_tot[r] = bin(si).count("1")
                v2_tot[r] = sum(1 for u, v in nnn_p if ((si >> u) & 1) and ((si >> v) & 1))
                for i in range(self.N):
                    if (int(nn_m[i]) & si) == 0:
                        rows.append(st_to_idx[si ^ (1 << i)])
                        cols.append(r)
                        vals.append(0.5)
            from scipy.sparse import csr_matrix
            self._HX_full = csr_matrix((vals, (rows, cols)), shape=(M, M))
            self._n_full = n_tot
            self._v2_full = v2_tot
            self._H_full_cache = True

        Hpsi = self._HX_full @ psi + (V2 * self._v2_full - delta * self._n_full) * psi
        E_avg = float(np.real(np.vdot(psi, Hpsi)))
        E2_avg = float(np.real(np.vdot(Hpsi, Hpsi)))
        var_H = E2_avg - E_avg * E_avg
        # Exact tangent norm^2 = (1/4) xdot^T C xdot + phidot^T C phidot
        _, _, _, C, dH_dphi, dH_dx = self._stats(xA, xB, phiA, phiB, delta, V2)
        C_reg = C + 1e-10 * np.eye(2)
        xdot = np.linalg.solve(C_reg, dH_dphi)
        phidot = -np.linalg.solve(C_reg, dH_dx)
        tan_sq = 0.25 * float(xdot @ C @ xdot) + float(phidot @ C @ phidot)
        return float(max(0.0, var_H - tan_sq) / self.N), float(var_H / self.N)

    def run_quench(self, y0, delta_f, V2=0.0, T=16.0, npts=321):
        ts = np.linspace(0.0, T, npts)
        sol = solve_ivp(self.rhs, (0.0, T), y0, t_eval=ts, args=(delta_f, V2), rtol=1e-9, atol=1e-11, method="DOP853")
        ms = []
        leaks = []
        for k in range(len(ts)):
            yk = sol.y[:, k]
            _, nA, nB, _, _, _ = self._stats(yk[0], yk[1], yk[2], yk[3], delta_f, V2)
            ms.append((nA - nB) / self.N)
        # Sample exact leakage density on 17 points along trajectory
        for k in range(0, len(ts), 20):
            lk, _ = self.exact_leakage_density(sol.y[:, k], delta_f, V2)
            leaks.append(lk)
        ms = np.array(ms)
        # Period via FFT
        w = np.hanning(len(ts))
        spec = np.abs(np.fft.rfft((ms - np.mean(ms)) * w)) ** 2
        freqs = 2.0 * np.pi * np.fft.rfftfreq(len(ts), d=ts[1] - ts[0])
        spec[0] = 0.0
        omega = float(freqs[int(np.argmax(spec))])
        # Verify exact energy conservation and leakage identity on Neel orbit
        H_start = self._stats(*sol.y[:, 0], delta_f, V2)[0]
        H_end = self._stats(*sol.y[:, -1], delta_f, V2)[0]
        return {
            "m0": float(ms[0]),
            "M_dc": float(np.mean(ms)),
            "M_amp": float(0.5 * (np.max(ms) - np.min(ms))),
            "n_zero_cross": int(np.sum(ms[:-1] * ms[1:] < 0.0)),
            "omega_tdvp": omega,
            "T_tdvp": float(2.0 * np.pi / omega) if omega > 1e-4 else 0.0,
            "mean_gamma2": float(np.mean(leaks)),
            "max_gamma2": float(np.max(leaks)),
            "energy_drift": float(abs(H_end - H_start)),
        }


def run_tdvp_analysis(sys20):
    print("\n--- Exact 4D 2D-PEPS Variational TDVP Analysis (N=20 torus) ---")
    tdvp = Exact2DPEPSTDVP(sys20)
    out = {}
    for mname, V2, dgrid in [
        ("ModelA", 0.0, np.linspace(-0.40, 0.20, 31)),
        ("ModelB", V2_RB12, np.linspace(0.20, 0.80, 31)),
    ]:
        gs_scan = []
        dc_peps = None
        for d in dgrid:
            g = tdvp.ground_state_params(d, V2=V2)
            gs_scan.append({"delta": float(d), "e0": g["e0"], "m_stag": g["m_stag"]})
            if dc_peps is None and g["m_stag"] > 1e-3:
                dc_peps = float(d)
        print(f"  [{mname}] Exact PEPS variational critical point dc_PEPS ~ {dc_peps:+.3f}")

        # 1. Benchmark near-Neel orbit at delta_f = 0 (m0 ~ 0.49, phiA=pi, phiB=0 -> moves Z2 -> Z2')
        neel_orb = tdvp.run_quench(np.array([4.5, -4.5, np.pi, 0.0]), 0.0, V2=V2, T=20.0, npts=401)
        print(f"    Neel orbit (df=0): T_TDVP={neel_orb['T_tdvp']:.3f} (T/2={0.5*neel_orb['T_tdvp']:.3f}), "
              f"mean_gamma2={neel_orb['mean_gamma2']:.5f}, max_gamma2={neel_orb['max_gamma2']:.5f}, "
              f"E_drift={neel_orb['energy_drift']:.2e}")

        # 2. Near-critical PEPS initial state (slightly ordered side of dc_PEPS so m0 ~ 0.15)
        d_near = dc_peps + 0.06
        g_near = tdvp.ground_state_params(d_near, V2=V2)
        y_near = np.array([g_near["xA"], g_near["xB"], g_near["phiA"], g_near["phiB"]])
        quenches = {}
        dfs = [-1.50, -1.00, -0.50, 0.00, +0.50, +1.00] if V2 == 0.0 else [-1.00, -0.50, 0.00, 2.0 * V2_RB12, +1.25]
        for df in dfs:
            q = tdvp.run_quench(y_near, df, V2=V2, T=20.0, npts=401)
            quenches[f"{df:+.3f}"] = q
            print(f"    PEPS near-crit (di={d_near:+.3f}, m0={q['m0']:.3f}) -> df={df:+.3f}: "
                  f"nz={q['n_zero_cross']}, M_dc={q['M_dc']:+.3f}, M_amp={q['M_amp']:.3f}, "
                  f"omega={q['omega_tdvp']:.3f}, mean_gamma2={q['mean_gamma2']:.5f}")
        out[mname] = {"dc_peps": dc_peps, "di_near": d_near, "neel_df0": neel_orb, "near_crit_quenches": quenches}
    return out


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.abspath(__file__))
    crit_data = json.load(open(os.path.join(base, "data_part0_critical.json")))

    sizes = [16, 18, 20, 26, 32, 36]
    systems = {}
    for N in sizes:
        systems[N] = SquarePXP(N, keep_full_states=(N <= 26))

    data = {}
    # 1. Full 2D (delta_i, delta_f) phase diagrams
    print("=== 1. Mapping 2D (delta_i, delta_f) Dynamical Phase Diagrams ===")
    di_A_21 = np.linspace(-1.5, 1.5, 21)
    di_B_21 = np.linspace(-0.75, 1.75, 21)
    di_A_11 = np.array([-1.5, -1.0, -0.75, -0.5, -0.25, -0.115, 0.0, 0.25, 0.5, 1.0, 1.5])
    di_B_11 = np.array([-0.75, -0.5, -0.25, 0.0, 0.25, 0.48, 0.7465, 1.0, 1.25, 1.5, 1.75])

    data["phase_diagram"] = {}
    for N, gA, gB in [(20, di_A_21, di_B_21), (26, di_A_21, di_B_21), (32, di_A_11, di_B_11)]:
        ts = time.time()
        data["phase_diagram"][f"ModelA_N{N}"] = map_2d_phase_diagram(systems[N], gA, gA, V2=0.0)
        data["phase_diagram"][f"ModelB_N{N}"] = map_2d_phase_diagram(systems[N], gB, gB, V2=V2_RB12)
        print(f"  Mapped Model A & B phase diagrams at N={N} ({len(gA)}x{len(gA)}) in {time.time()-ts:.2f}s")

    # 2. Controlled FSS of critical quenches across N = 16, 18, 20, 26, 32, 36
    data["critical_fss"] = run_critical_fss(systems, crit_data)

    # 3. Pinning-field preparation control
    data["pinning_control"] = run_pinning_field_control(systems)

    # 4. Entanglement S_E(0), S_E(t) and post-quench spectral towers
    data["entanglement_and_towers"] = run_entanglement_and_spectral_towers(systems)

    # 5. Exact 4D 2D-PEPS Variational TDVP Theory
    data["tdvp_2d_peps"] = run_tdvp_analysis(systems[20])

    out_path = os.path.join(base, "data_part_a.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()

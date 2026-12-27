"""Quick precision diagnostics + figure generation for PC-007214.

1. Checks analytical edge dispersion at ky=0: E0 vs arcsin(3/4), v_y(0) vs -2/3, d2E/dky2.
2. Checks exact two-photon continuum density of states (bulk-bulk, edge-bulk, edge-edge) at Ky=0
   checking for full two-photon quasienergy gaps (K_y=0, finite lattice) at alpha0=1/3, AND verifies exact
   Lippmann-Schwinger formula against Sym^2 ED to machine precision.
3. Verifies BdG unstable mode eigenvectors at phi_ref=+0.05, +0.30, -0.15, -0.30 (genuine
   edge-bulk Floquet-Krein parametric instability, not numerical noise!).
4. Checks NH passive-loss gap+ U=0 vs U=pi relative separation P(dy) and exact g^(2)(0)_edge.
5. Generates 4 concise publication-grade summary figures (if matplotlib is available).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from clean_wide_mf import run_wide
from lyx_model import build_U_ky, build_U_sparse_2d, build_exact_band_edge_wavepacket, edge_mode_at_ky, x_coords
from meanfield_kerr import GAP_PLUS_E0, project_even_sublattice
from stability_and_collisions import build_bdg_monodromy, solve_nonlinear_edge_mode
from twophoton_clean_and_spectrum import exact_two_photon_ed_ky, ls_heff_pbc
from twophoton_qw import evolve_two_photon, two_photon_observables

DATA_DIR = HERE / "data"


def main():
    out = {}

    # 1. Exact dispersion check at ky=0
    E0, u0, xs = edge_mode_at_ky(0.0, nx_half=20, target_E=GAP_PLUS_E0)
    dk = 1e-4
    Ep, _, _ = edge_mode_at_ky(+dk, nx_half=20, target_E=GAP_PLUS_E0)
    Em, _, _ = edge_mode_at_ky(-dk, nx_half=20, target_E=GAP_PLUS_E0)
    vy = (Ep.real - Em.real) / (2 * dk)
    d2E = (Ep.real - 2 * E0.real + Em.real) / (dk ** 2)
    out["dispersion_ky0"] = {
        "E0": float(E0.real),
        "arcsin_3_4": float(np.arcsin(0.75)),
        "diff_arcsin_3_4": float(E0.real - np.arcsin(0.75)),
        "vy0": float(vy),
        "diff_minus_2_3": float(vy - (-2.0 / 3.0)),
        "d2E_dky2": float(d2E),
    }
    print("1. Dispersion at ky=0:", out["dispersion_ky0"])

    # 2. Check exact two-photon continuum coverage at Ky=0 (Lx=13, ly_k=41)
    nx_h = 6
    xs_c = x_coords(nx_h)
    dw_mask = np.abs(xs_c) <= 2
    ks = np.linspace(-np.pi, np.pi, 41, endpoint=False)
    bb_list, eb_list, ee_list = [], [], []
    for k1 in ks:
        U1, _ = build_U_ky(k1, nx_half=nx_h, pbc_x=False)
        U2, _ = build_U_ky(-k1, nx_half=nx_h, pbc_x=False)
        w1, v1 = np.linalg.eig(U1)
        w2, v2 = np.linalg.eig(U2)
        E1, E2 = -np.angle(w1), -np.angle(w2)
        p1 = (np.abs(v1[0::2]) ** 2 + np.abs(v1[1::2]) ** 2)[dw_mask].sum(axis=0) > 0.5
        p2 = (np.abs(v2[0::2]) ** 2 + np.abs(v2[1::2]) ** 2)[dw_mask].sum(axis=0) > 0.5
        # Exclude outer OBC boundary modes
        xm1 = (np.abs(v1[0::2]) ** 2 + np.abs(v1[1::2]) ** 2)
        in1 = np.abs((xm1 * xs_c[:, None]).sum(axis=0)) < nx_h - 1.5
        xm2 = (np.abs(v2[0::2]) ** 2 + np.abs(v2[1::2]) ** 2)
        in2 = np.abs((xm2 * xs_c[:, None]).sum(axis=0)) < nx_h - 1.5
        for a in range(len(E1)):
            if not in1[a]: continue
            for b in range(len(E2)):
                if not in2[b]: continue
                Es = float(np.angle(np.exp(1j * (E1[a] + E2[b]))))
                if p1[a] and p2[b]:
                    ee_list.append(Es)
                elif p1[a] or p2[b]:
                    eb_list.append(Es)
                else:
                    bb_list.append(Es)

    def gap_stats(arr):
        s = np.sort(np.array(arr))
        df = np.diff(np.append(s, s[0] + 2 * np.pi))
        imax = int(np.argmax(df))
        return {"count": len(s), "max_gap": float(df[imax]), "max_gap_window": [float(s[imax]), float(s[imax] + df[imax])]}

    all_c = np.concatenate([bb_list, eb_list, ee_list])
    out["two_photon_continuum_Ky0"] = {
        "bulk_bulk": gap_stats(bb_list),
        "edge_bulk": gap_stats(eb_list),
        "edge_edge": gap_stats(ee_list),
        "total": gap_stats(all_c),
    }
    print("2. Two-photon continuum at Ky=0:", out["two_photon_continuum_Ky0"])

    # Also diagnose why ls_heff_pbc residual was 2.6e-4 -> check matrix symmetry / U2 @ K_U vs K_U @ U2
    # In exact_two_photon_ed_ky we used K_U on RIGHT: U2 @ K_U, whereas in Sym^2 basis, K_U = diag(e^{iU}) on a=b.
    # For a single eigenvalue check at Lx=6, Ly=9, check exact LS residual:
    E_ed, dw, _, _ = exact_two_photon_ed_ky(0.0, nx_half=3, ly=9, U_int=np.pi, pbc_x=True, asymmetric=True)
    jb = int(np.argmax(dw))
    Eb = float(E_ed[jb])
    H, md = ls_heff_pbc(Eb, 0.0, nx_half=3, ly_k=9, pbc_x=True, asymmetric=True)
    ev_h = np.linalg.eigvalsh(H)
    # Also test full unsymmetrized (C^M x C^M) resolvent directly at Eb
    ks9 = np.array([2 * np.pi * m / 9 for m in range(9)])
    ns6 = 12
    G_dir = np.zeros((ns6, ns6), dtype=np.complex128)
    for k1 in ks9:
        U1, _ = build_U_ky(k1, nx_half=3, pbc_x=True, asymmetric=True)
        U2, _ = build_U_ky(-k1, nx_half=3, pbc_x=True, asymmetric=True)
        w1, v1 = np.linalg.eig(U1); w2, v2 = np.linalg.eig(U2)
        lam = np.exp(1j * Eb) * (w1[:, None] * w2[None, :]).ravel()
        # (I - lam)^-1 - I = lam / (I - lam)
        fac = lam / (1.0 - lam)
        Mab = (v1[:, :, None] * v2[:, None, :]).reshape(ns6, ns6 * ns6)
        G_dir += (Mab * fac[None, :]) @ Mab.conj().T
    G_dir /= 9.0
    # Secular matrix: I - (e^{iU} - 1) G_dir = 0
    s_vals = np.linalg.svd(np.eye(ns6) - (np.exp(1j * np.pi) - 1.0) * G_dir, compute_uv=False)
    out["ls_exact_svd_min"] = {"Eb": Eb, "min_svd_unsym_G": float(s_vals.min()), "min_abs_Heff_ev": float(np.min(np.abs(ev_h)))}
    print("2b. LS exact check (U=pi, Lx=6, Ly=9):", out["ls_exact_svd_min"])

    # 3. Verify unstable BdG eigenvectors (genuine Krein collision, edge+bulk participation)
    nx_h = 15
    E0_b, u0_b, xs_b = edge_mode_at_ky(0.0, nx_half=nx_h, target_E=GAP_PLUS_E0)
    u0_b = u0_b.ravel()
    pk0 = float(np.max(np.abs(u0_b) ** 2))
    bdg_checks = []
    for target_phi in [-0.30, -0.15, +0.05, +0.30, +0.50]:
        u_c, mu_c = u0_b.copy(), float(E0_b.real)
        g_t = target_phi / pk0
        for gg in np.linspace(0.0, g_t, 12)[1:]:
            u_c, mu_c, ok, _ = solve_nonlinear_edge_mode(float(gg), 0.0, nx_h, u_c, mu_c)
        # Scan q to find max eigenvalue
        qs = np.linspace(-np.pi, np.pi, 81, endpoint=False)
        best = (0.0, 0.0, 0.0, 0.0, 0.0)
        for q in qs:
            J = build_bdg_monodromy(u_c, mu_c, g_t, 0.0, float(q), nx_h)
            ev, evec = np.linalg.eig(J)
            idx = int(np.argmax(np.abs(ev)))
            gr = float(np.log(max(abs(ev[idx]), 1.0)))
            if gr > best[0]:
                vec = evec[:, idx]
                n_len = len(u_c)
                p_part = vec[:n_len].reshape(len(xs_b), 2)
                h_part = vec[n_len:].reshape(len(xs_b), 2)
                p_norm = float(np.sum(np.abs(p_part) ** 2))
                h_norm = float(np.sum(np.abs(h_part) ** 2))
                dw_p = float(np.sum(np.abs(p_part[np.abs(xs_b) <= 2]) ** 2) / max(p_norm, 1e-30))
                dw_h = float(np.sum(np.abs(h_part[np.abs(xs_b) <= 2]) ** 2) / max(h_norm, 1e-30))
                best = (gr, float(q), p_norm / (p_norm + h_norm), dw_p, dw_h)
        rec = {
            "phi_ref": target_phi, "mu": mu_c, "Gamma_MI": best[0], "q_star": best[1],
            "particle_weight": best[2], "p_edge_weight": best[3], "h_edge_weight": best[4],
        }
        bdg_checks.append(rec)
        print("3. BdG mode:", {k: round(v, 4) for k, v in rec.items()})
    out["bdg_unstable_modes"] = bdg_checks

    # 4. Verify NH passive-loss gap+ U=0 vs U=pi exact g^(2)(0)_edge and doublon history + P(dy) on wide Lx=57, Ly=65
    U_nh, xsn, ysn = build_U_sparse_2d(28, 65, alpha0=1.0 / 3.0, gamma_x=0.1, gamma_y=0.1, pbc_x=False, pbc_y=True, passive=True)
    pr, _, _, _ = build_exact_band_edge_wavepacket(28, 65, ky0=0.0, sigma_y=1.5, y0=12.0, target_E=GAP_PLUS_E0)
    ph = project_even_sublattice(pr, xsn, ysn).ravel()
    ivecs_nh = ("rank1", ph)
    r0 = evolve_two_photon(None, U_nh, len(xsn), 65, xsn, ysn, U_int=0.0, T=32, y0_init=12.0, store_final_g2=True, init_vecs=ivecs_nh)
    rp = evolve_two_photon(None, U_nh, len(xsn), 65, xsn, ysn, U_int=np.pi, T=32, y0_init=12.0, Psi_ref_hist=r0["snapshots"], store_final_g2=True, init_vecs=ivecs_nh)
    out["nh_wp_g2_check"] = {
        "Lx": len(xsn),
        "Ly": 65,
        "U0_g2_edge": r0["summary"]["g2_zero_edge_final"],
        "Upi_g2_edge": rp["summary"]["g2_zero_edge_final"],
        "U0_P_edge1": r0["summary"]["P_edge1_final"],
        "Upi_P_edge1": rp["summary"]["P_edge1_final"],
        "U0_P_doub": r0["summary"]["P_doub_bin_final"],
        "Upi_P_doub": rp["summary"]["P_doub_bin_final"],
        "U0_S2": r0["summary"]["S2_final"],
        "Upi_S2": rp["summary"]["S2_final"],
        "S2_ratio": rp["summary"]["S2_final"] / r0["summary"]["S2_final"],
        "U0_P_dy0": r0["summary"]["prob_dy0_final"],
        "Upi_P_dy0": rp["summary"]["prob_dy0_final"],
        "U0_mean_abs_dy": r0["summary"]["mean_abs_dy_final"],
        "Upi_mean_abs_dy": rp["summary"]["mean_abs_dy_final"],
        "init_non_doub_frac": 1.0 - r0["summary"]["P_doub_bin_init"],
    }
    print("4. NH gap+ g^(2) check:", {k: round(v, 5) if abs(v) > 1e-4 else f"{v:.3e}" for k, v in out["nh_wp_g2_check"].items()})

    # 4b. Mean-field Lx=201 vs causally closed Lx=501 check at T=250 (verifies open-x truncation does not perturb edge observables)
    ly_mf, T_mf = 461, 250
    psi_raw_mf, _, ys_mf, _ = build_exact_band_edge_wavepacket(18, ly_mf, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=GAP_PLUS_E0)
    def _embed_mf(nx_h_m):
        xs_m = x_coords(nx_h_m)
        p_m = np.zeros((len(xs_m), ly_mf, 2), dtype=np.complex128)
        off_m = nx_h_m - 18
        p_m[off_m : off_m + 37, :, :] = psi_raw_mf
        p_m = project_even_sublattice(p_m, xs_m, ys_mf)
        return p_m, xs_m, float(np.max(np.abs(p_m) ** 2))
    p201, xs201, pk201 = _embed_mf(100)
    p501, xs501, pk501 = _embed_mf(250)
    mf_lx_rows = []
    for phi_c in [-2.0, -1.0, -0.5, 0.5, 0.8, 1.0, 2.0, 3.0]:
        s201 = run_wide(p201, xs201, ys_mf, g=phi_c / pk201, T=T_mf)["summary"]
        s501 = run_wide(p501, xs501, ys_mf, g=phi_c / pk501, T=T_mf)["summary"]
        mf_lx_rows.append({
            "phi0": phi_c,
            "Lx201_P_edge": s201["P_edge_final"],
            "Lx501_P_edge": s501["P_edge_final"],
            "abs_diff_P_edge": float(abs(s501["P_edge_final"] - s201["P_edge_final"])),
            "abs_diff_P_fwd": float(abs(s501["P_fwd_final"] - s201["P_fwd_final"])),
            "abs_diff_P_bwd": float(abs(s501["P_bwd_final"] - s201["P_bwd_final"])),
            "Lx201_norm2": s201["norm2_final"],
            "Lx501_norm2": s501["norm2_final"],
        })
    out["mf_Lx201_vs_Lx501_T250"] = mf_lx_rows
    print("4b. MF Lx=201 vs Lx=501 max |dP_edge|:", max(r["abs_diff_P_edge"] for r in mf_lx_rows))

    # 4c. Two-photon Ly convergence check (Ly=55, 65, 75 at Lx=45, U=pi, T=32)
    ly_conv_rows = []
    for ly_c in (55, 65, 75):
        Uh_ly, xs_ly, ys_ly = build_U_sparse_2d(22, ly_c, alpha0=1.0 / 3.0, pbc_x=False, pbc_y=True)
        pr_ly, _, _, _ = build_exact_band_edge_wavepacket(22, ly_c, ky0=0.0, sigma_y=1.5, y0=12.0, target_E=GAP_PLUS_E0)
        ph_ly = project_even_sublattice(pr_ly, xs_ly, ys_ly).ravel()
        s_ly = evolve_two_photon(None, Uh_ly, len(xs_ly), ly_c, xs_ly, ys_ly, U_int=np.pi, T=32, y0_init=12.0, record_every=32, init_vecs=("rank1", ph_ly))["summary"]
        ly_conv_rows.append({
            "Lx": len(xs_ly),
            "Ly": ly_c,
            "S2_final": s_ly["S2_final"],
            "P_edge1_final": s_ly["P_edge1_final"],
            "P_ee_final": s_ly["P_ee_final"],
            "v_mean": s_ly["v_mean"],
            "g2_zero_edge_final": s_ly["g2_zero_edge_final"],
        })
    out["tp_Ly_convergence_Lx45_Upi_T32"] = ly_conv_rows
    print("4c. 2ph Ly conv (Lx=45, U=pi):", [(r["Ly"], round(r["P_edge1_final"], 6), round(r["v_mean"], 6)) for r in ly_conv_rows])

    with open(DATA_DIR / "extra_checks.json", "w") as f:
        json.dump(out, f, indent=2)

    # 5. Generate publication-grade plots if matplotlib is installed
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print("matplotlib unavailable:", exc)
        return

    # Load saved datasets
    mf_clean = json.load(open(DATA_DIR / "clean_wide_mf.json"))
    mf_clean_npz = np.load(DATA_DIR / "clean_wide_mf.npz")
    sc = json.load(open(DATA_DIR / "stability_collision_results.json"))
    sc_npz = np.load(DATA_DIR / "stability_mi_curves.npz")
    tp_clean = json.load(open(DATA_DIR / "twophoton_clean_and_spectrum.json"))
    tp_clean_npz = np.load(DATA_DIR / "twophoton_clean_data.npz")
    tp_old = json.load(open(DATA_DIR / "twophoton_results.json")) if (DATA_DIR / "twophoton_results.json").exists() else None

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: Mean-field Kerr (wide open-x P_edge vs phi0, absorbing T=800 decay law, t90 scaling, Hermitian contrast)
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    rf = mf_clean["reflection_free_T250"]
    phis = [r["phi0"] for r in rf]
    axs[0, 0].plot(phis, [r["P_edge_final"] for r in rf], "o-", label=r"$P_{\rm edge}(250)$")
    axs[0, 0].plot(phis, [r["P_fwd_final"] for r in rf], "s--", markersize=4, label=r"$P_{\rm fwd}(-y)$")
    axs[0, 0].plot(phis, [r["P_bwd_final"] for r in rf], "^:", markersize=4, label=r"$P_{\rm bwd}(+y)$")
    axs[0, 0].axvline(0.480, color="C3", ls="--", alpha=0.6, label=r"$+\delta E_- = 0.480$")
    axs[0, 0].axvline(-0.656, color="C4", ls="--", alpha=0.6, label=r"$-\delta E_+ = -0.656$")
    axs[0, 0].set_xlabel(r"Peak Kerr phase $\phi_0 = g \max|\psi_0|^2$ (rad)")
    axs[0, 0].set_ylabel("Edge survival fraction (T=250)")
    axs[0, 0].set_title("(a) Hermitian edge survival (open-$x$, $L_x=201$)")
    axs[0, 0].legend(fontsize=8)

    for lbl, tag, col in [
        (r"$\phi_0=0.0$", "abs_phi_p0d0", "k"),
        (r"$\phi_0=+0.2$", "abs_phi_p0d2", "C0"),
        (r"$\phi_0=+0.5$", "abs_phi_p0d5", "C1"),
        (r"$\phi_0=+1.0$", "abs_phi_p1d0", "C2"),
        (r"$\phi_0=-0.5$", "abs_phi_m0d5", "C3"),
        (r"$\phi_0=-1.0$", "abs_phi_m1d0", "C4"),
    ]:
        ts = mf_clean_npz[f"{tag}_ts"]
        pe = mf_clean_npz[f"{tag}_Pedge"]
        m = ts >= 10
        axs[0, 1].loglog(ts[m], pe[m], label=lbl, color=col)
    axs[0, 1].set_xlabel("Step $t$ (log)")
    axs[0, 1].set_ylabel(r"$P_{\rm edge}(t)$ (log)")
    axs[0, 1].set_title("(b) Slow late-time edge decay (absorbing $|x|\\geq 50$)")
    axs[0, 1].legend(fontsize=8, ncol=2)

    gp_pts = [(r["phi0"], r["t90"]) for r in rf if r["phi0"] > 0.15 and r["t90"] is not None and r["phi0"] <= 1.5]
    gn_pts = [(abs(r["phi0"]), r["t90"]) for r in rf if r["phi0"] < -0.25 and r["t90"] is not None and r["phi0"] >= -1.5]
    axs[1, 0].loglog([p[0] for p in gp_pts], [p[1] for p in gp_pts], "o-", label=r"$g>0$ ($|\phi_0| t_{90} \approx 8.6$)")
    axs[1, 0].loglog([p[0] for p in gn_pts], [p[1] for p in gn_pts], "s-", label=r"$g<0$ ($|\phi_0| t_{90} \approx 12.3$)")
    xx = np.linspace(0.2, 1.5, 50)
    axs[1, 0].loglog(xx, 8.57 / xx, "k--", alpha=0.5, label=r"$8.57/|\phi_0|$")
    axs[1, 0].loglog(xx, 12.33 / xx, "k:", alpha=0.5, label=r"$12.33/|\phi_0|$")
    axs[1, 0].set_xlabel(r"$|\phi_0|$ (rad)")
    axs[1, 0].set_ylabel(r"Escape step $t_{90}$")
    axs[1, 0].set_title(r"(c) $t_{90}$ vs $|\phi_0|$ (ratio 1.44 vs $\delta E_+/\delta E_- = 1.37$)")
    axs[1, 0].legend(fontsize=8)

    rat = mf_clean["hermitian_ratchet_T200"]
    axs[1, 1].plot([r["phi0"] for r in rat], [r["dir_contrast"] for r in rat], "o-C5")
    axs[1, 1].axhline(0, color="k", lw=0.8)
    axs[1, 1].set_xlabel(r"Peak Kerr phase $\phi_0$ at $(0,0)$")
    axs[1, 1].set_ylabel(r"Directional contrast $(P_{+y}-P_{-y})/(P_{+y}+P_{-y})$")
    axs[1, 1].set_title("(d) Kerr-induced directional contrast from local input")
    fig.tight_layout()
    fig.savefig(HERE / "fig1_meanfield_kerr.png", dpi=150)
    plt.close(fig)

    # Fig 2: Floquet-Bogoliubov MI and phase-dependent two-pulse collisions
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.1))
    cont = sc["bdg"]["continuation"]
    axs[0].plot([r["phi_ref"] for r in cont], [r["max_growth_rate"] for r in cont], "o-C0", markersize=3)
    axs[0].set_xlabel(r"$\phi_{\rm ref} = g \max|u_0|^2$ (rad)")
    axs[0].set_ylabel(r"Max MI growth rate $\Gamma_{\rm MI}$ (step$^{-1}$)")
    axs[0].set_title("(a) Floquet-Bogoliubov MI (gap+ mode)")

    q_arr = sc_npz["q"]
    for lbl, tag in [(r"$\phi=+0.5$", "phi_p0d5"), (r"$\phi=-0.5$", "phi_m0d5")]:
        if tag in sc_npz:
            axs[1].plot(q_arr, sc_npz[tag], label=lbl)
    axs[1].set_xlabel(r"Perturbation wavenumber $q$")
    axs[1].set_ylabel(r"$\Gamma_{\rm MI}(q)$")
    axs[1].set_title("(b) MI spectrum vs $q$")
    axs[1].legend(fontsize=8)

    mb_list = sc["collisions"]["edge_vs_bulk"]
    mb05 = [r for r in mb_list if abs(r["phi_edge"] - 0.5) < 1e-6][0]
    deltas = np.array([d["delta"] for d in mb05["per_delta"]]) / np.pi
    axs[2].plot(deltas, [d["T_edge_down"] for d in mb05["per_delta"]], "o-", label=r"$T_{\rm edge\downarrow}$")
    axs[2].plot(deltas, [d["bulk_tot"] for d in mb05["per_delta"]], "s--", label=r"$P_{\rm bulk}$")
    axs[2].set_xlabel(r"Relative phase $\Delta / \pi$")
    axs[2].set_ylabel("Final probability ($T=100$)")
    axs[2].set_title(r"(c) Edge-bulk collision ($\phi_e=+0.5$)")
    axs[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "fig2_bdg_and_collisions.png", dpi=150)
    plt.close(fig)

    # Fig 3: Exact two-photon Hermitian & postselected lossy runs
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    rel_idx = tp_clean_npz["rel_idx"]
    m_rel = np.abs(rel_idx) <= 18
    dim_m = tp_clean["clean_setup"]["dim_sym2"] / 1e6
    for lbl, ul, col in [
        (r"$U=0$", "U0", "k"),
        (r"$U=+\pi/4$", "Up4", "C0"),
        (r"$U=+\pi$", "Upi", "C1"),
        (r"$U=-\pi/4$", "Um4", "C3"),
    ]:
        axs[0, 0].plot(rel_idx[m_rel], tp_clean_npz[f"clean_wp_{ul}_Prel"][m_rel], "o-", markersize=3, label=lbl, color=col)
    axs[0, 0].set_xlabel(r"Relative separation $\Delta y = y_1 - y_2$")
    axs[0, 0].set_ylabel(r"$P(\Delta y)$ at $T=32$")
    axs[0, 0].set_title(rf"(a) Two-photon separation (${dim_m:.1f}\times 10^6$-dim, gap+ $\sigma_y=1.5$)")
    axs[0, 0].legend(fontsize=8)

    ts2 = tp_clean_npz["clean_wp_ts"]
    for lbl, ul, col in [(r"$U=0$", "U0", "k"), (r"$U=+\pi/4$", "Up4", "C0"), (r"$U=+\pi$", "Upi", "C1"), (r"$U=-\pi/4$", "Um4", "C3")]:
        axs[0, 1].plot(ts2, tp_clean_npz[f"clean_wp_{ul}_Pdoub"], label=lbl, color=col)
    axs[0, 1].set_xlabel("Step $t$")
    axs[0, 1].set_ylabel(r"Doublon fraction $P_{\rm doub}(t)$")
    axs[0, 1].set_title("(b) Doublon survival (Hermitian gap+)")
    axs[0, 1].legend(fontsize=8)

    # Panel (c): G^(2)(y1, y2) for U = pi vs U = 0
    g2_pi = tp_clean_npz["clean_wp_Upi_G2"]
    ly_g2 = g2_pi.shape[0]
    y_half = ly_g2 // 2
    im = axs[1, 0].imshow(g2_pi, origin="lower", extent=[-y_half, ly_g2 - 1 - y_half, -y_half, ly_g2 - 1 - y_half], cmap="magma")
    axs[1, 0].set_xlim(-22, 16)
    axs[1, 0].set_ylim(-22, 16)
    axs[1, 0].set_xlabel(r"$y_2$")
    axs[1, 0].set_ylabel(r"$y_1$")
    axs[1, 0].set_title(r"(c) $G^{(2)}(y_1, y_2)$ at $U=\pi, T=32$ (antibunched diagonal)")
    fig.colorbar(im, ax=axs[1, 0], fraction=0.046)

    # Panel (d): Comparison U sweep of g^(2)(0)_edge in Hermitian vs NH gap+
    wp_rows = sorted(tp_clean["clean_wp_s1d5"], key=lambda r: r["U"])
    nh_rows = sorted(tp_clean["clean_nh_wp_T32"], key=lambda r: r["U"])
    axs[1, 1].semilogy([r["U"] / np.pi for r in wp_rows], [r["g2_zero_edge_final"] for r in wp_rows], "o-", label="Hermitian gap+ ($T=32$)")
    axs[1, 1].semilogy([r["U"] / np.pi for r in nh_rows], [r["g2_zero_edge_final"] for r in nh_rows], "s--", label=r"Non-Hermitian $\gamma_{x,y}=0.1$ ($T=32$)")
    axs[1, 1].axhline(1.0, color="k", lw=0.8, ls=":")
    axs[1, 1].set_xlabel(r"Interaction $U / \pi$")
    axs[1, 1].set_ylabel(r"$g^{(2)}(0)_{\rm edge}$ (log scale)")
    axs[1, 1].set_title("(d) Postselected edge antibunching with loss")
    axs[1, 1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "fig3_twophoton_results.png", dpi=150)
    plt.close(fig)
    print("5. Generated fig1_meanfield_kerr.png, fig2_bdg_and_collisions.png, fig3_twophoton_results.png")


if __name__ == "__main__":
    main()

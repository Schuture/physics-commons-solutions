#!/usr/bin/env python3
"""Run the 3 full material DFPT2 vs BvK supercell FD benchmarks (Diamond, LiF, Graphite)
plus Graphite sigma convergence, saving each JSON immediately upon completion.
"""
import os, sys, time, json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pw_dfpt2 import wrap_q_sym
from run_all import make_diamond, make_lif, make_graphite, run_suite, save_json, OUT_DIR

def run_suite_tol(name, uc, N, nbnd_cmp, pairs, delta=0.01, d1_tol=1e-10, d2_tol=1e-9, st_tol=1e-10):
    from run_all import fd_monochromatic_d2, err_stats, HA_TO_EV, build_sc_reference
    t0 = time.time()
    nbnd_scf = max(nbnd_cmp, uc.nocc + (8 if uc.sigma > 0 else 4))
    scf = uc.run_scf(nbnd=nbnd_scf, tol=1e-11, eig_tol=1e-11)
    t_scf = time.time() - t0
    gap_ev = (min(ev[uc.nocc] for ev in scf["evals"]) - max(ev[uc.nocc - 1] for ev in scf["evals"])) * HA_TO_EV if uc.sigma == 0.0 else 0.0
    print(f"\n=== {name} {N} (ecut={uc.ecut_ry} Ry, fft={uc.fft_mesh}, npw0={uc.kbasis[0]['npw']}, sigma={uc.sigma} Ha) ===")
    print(f"  SCF: E_tot={scf['e_tot']:.8f} Ha, ef={scf['ef']:.6f} Ha, gap={gap_ev:.4f} eV, t={t_scf:.2f}s")
    d1_cache = {}
    def get_d1(ia, al, q):
        qs = wrap_q_sym(q)
        k = (ia, al, tuple(np.round(qs, 8).tolist()))
        if k not in d1_cache:
            d1_cache[k] = uc.solve_dfpt1(scf, ia, al, qs, tol=d1_tol, st_tol=st_tol, maxiter=120)
        return d1_cache[k]
    sc_ref = build_sc_reference(uc, scf, N, nbnd_cmp)
    sc_cache = {}
    rows = []
    t_dfpt = 0.0
    t_fd = 0.0
    pcg_vs_ex = None
    for idx_p, (ia1, a1, q1, ia2, a2, q2, k_list, label) in enumerate(pairs):
        q1, q2 = np.asarray(q1, float), np.asarray(q2, float)
        ts = time.time()
        d1 = get_d1(ia1, a1, q1)
        d2 = get_d1(ia2, a2, q2)
        d2_res = uc.solve_dfpt2(scf, d1, d2, tol=d2_tol, st_tol=st_tol, maxiter=120)
        dt_d = time.time() - ts
        t_dfpt += dt_d
        if idx_p == 0 and uc.kbasis[0]["npw"] <= 700:
            uc.cache_full_spectrum(scf)
            d1e = uc.solve_dfpt1(scf, ia1, a1, q1, tol=d1_tol, st_tol=st_tol, maxiter=120)
            d2e = uc.solve_dfpt1(scf, ia2, a2, q2, tol=d1_tol, st_tol=st_tol, maxiter=120)
            re = uc.solve_dfpt2(scf, d1e, d2e, tol=d2_tol, st_tol=st_tol, maxiter=120)
            uc.clear_full_spectrum()
            Mp = uc.matrix_element_d2(scf, d2_res, np.asarray(k_list[0], float), nbnd_cmp)
            Me = uc.matrix_element_d2(scf, re, np.asarray(k_list[0], float), nbnd_cmp)
            pcg_vs_ex = float(np.max(np.abs(Mp - Me)))
            print(f"  [PCG vs exact spectral resolvent check on pair 0]: {pcg_vs_ex:.2e} Ha/Bohr^2")
        for kf in k_list:
            kf = np.asarray(kf, float)
            M_df = uc.matrix_element_d2(scf, d2_res, kf, nbnd_cmp)
            tf = time.time()
            M_fd, sc_cache = fd_monochromatic_d2(uc, sc_ref, N, ia1, a1, q1, ia2, a2, q2, kf, nbnd_cmp, delta=delta, sc_cache=sc_cache)
            t_fd += time.time() - tf
            st = err_stats(M_df, M_fd)
            diag_st = err_stats(np.diag(M_df), np.diag(M_fd)) if np.allclose(wrap_q_sym(q1 + q2), 0.0, atol=1e-10) else None
            off_mask = ~np.eye(nbnd_cmp, dtype=bool)
            off_st = err_stats(M_df[off_mask], M_fd[off_mask])
            rows.append({
                "label": label, "ia1": ia1, "a1": a1, "q1": q1.tolist(),
                "ia2": ia2, "a2": a2, "q2": q2.tolist(), "k": kf.tolist(),
                "ef12_Ha": float(d2_res["ef12"]), "t_dfpt2_s": dt_d,
                "all": st, "diag": diag_st, "offdiag_bands": off_st,
            })
            ef_s = f" d2Ef={d2_res['ef12']:+.2e}" if uc.sigma > 0 else ""
            print(f"  [{label:24s}] k={kf} max={st['max_abs_Ha']:.2e} ({st['max_abs_meV']:.3f} meV) ref={st['max_ref_Ha']:.3f} rel={st['rel_max']:.2e} mare={st['mare']:.2e}{ef_s}")
    return {
        "name": name, "kmesh": list(uc.kmesh), "supercell": list(N),
        "ecut_ry": uc.ecut_ry, "fft_mesh": list(uc.fft_mesh), "npw_gamma": int(uc.kbasis[0]["npw"]),
        "sigma_ha": uc.sigma, "e_tot_ha": float(scf["e_tot"]), "ef_ha": float(scf["ef"]),
        "gap_ev": float(gap_ev), "delta_bohr": delta,
        "t_scf_s": t_scf, "t_dfpt_s": t_dfpt, "t_fd_s": t_fd,
        "n_unique_sc_scf": len(sc_cache), "pcg_vs_exact_ha": pcg_vs_ex,
        "comparisons": rows,
    }

def main():
    # 1. Diamond 2x2x2 (30 Ry)
    dia_pairs = [
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [-0.5, 0.0, 0.0], [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0]], "X,-X C0x-C0x diag"),
        (0, 0, [0.5, 0.0, 0.0], 1, 2, [-0.5, 0.0, 0.0], [[0, 0, 0], [0, 0.5, 0.5]], "X,-X C0x-C1z q+q'=0"),
        (0, 0, [0.5, 0.0, 0.0], 1, 1, [0.0, 0.5, 0.0], [[0, 0, 0], [0.5, 0, 0.5]], "X1,X2 C0x-C1y offdiag"),
        (0, 0, [0.5, 0.5, 0.5], 0, 0, [0.5, 0.5, 0.5], [[0, 0, 0]], "L,L Umklapp q+q'=b"),
    ]
    save_json("results_diamond.json", run_suite_tol("diamond_2x2x2", make_diamond((2, 2, 2), 30.0), (2, 2, 2), 8, dia_pairs, delta=0.01, d1_tol=1e-10, d2_tol=1e-9, st_tol=1e-10))

    # 2. LiF 2x2x2 (30 Ry)
    lif_pairs = [
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [-0.5, 0.0, 0.0], [[0, 0, 0], [0.5, 0, 0]], "X,-X Li_x-Li_x diag"),
        (1, 2, [0.5, 0.0, 0.0], 1, 2, [-0.5, 0.0, 0.0], [[0, 0, 0], [0, 0.5, 0.5]], "X,-X F_z-F_z diag"),
        (0, 0, [0.0, 0.0, 0.0], 1, 0, [0.0, 0.0, 0.0], [[0, 0, 0], [0.5, 0.5, 0.5]], "G,G Li_x-F_x polar"),
        (0, 0, [0.5, 0.0, 0.0], 1, 1, [0.0, 0.5, 0.0], [[0, 0, 0]], "X1,X2 Li_x-F_y offdiag"),
    ]
    save_json("results_lif.json", run_suite_tol("lif_2x2x2", make_lif((2, 2, 2), 30.0), (2, 2, 2), 10, lif_pairs, delta=0.01, d1_tol=1e-10, d2_tol=1e-9, st_tol=1e-10))

    # 3. Graphite 2x2x1 (30 Ry, sigma=0.015 Ha)
    gr_pairs = [
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [-0.5, 0.0, 0.0], [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0]], "M,-M C0x-C0x (d2Ef)"),
        (0, 2, [0.5, 0.0, 0.0], 2, 2, [-0.5, 0.0, 0.0], [[0, 0, 0], [0, 0.5, 0]], "M,-M C0z-C2z (d2Ef)"),
        (0, 0, [0.5, 0.0, 0.0], 1, 1, [0.0, 0.5, 0.0], [[0, 0, 0], [0.5, 0.5, 0]], "M1,M2 C0x-C1y offdiag"),
        (0, 0, [0.5, 0.0, 0.0], 0, 0, [0.5, 0.0, 0.0], [[0, 0, 0]], "M,M Umklapp (d2Ef)"),
    ]
    save_json("results_graphite.json", run_suite_tol("graphite_2x2x1", make_graphite((2, 2, 1), 30.0, 0.015), (2, 2, 1), 12, gr_pairs, delta=0.01, d1_tol=1e-9, d2_tol=1e-8, st_tol=1e-10))

    # 4. Graphite sigma convergence (primitive cell only, fast!)
    q1 = np.array([0.5, 0.0, 0.0])
    gr_sig = []
    print("\n=== Graphite sigma convergence (2x2x1, 30 Ry) ===")
    for sg in [0.03, 0.015, 0.0075]:
        u = make_graphite((2, 2, 1), 30.0, sigma_ha=sg)
        ts = time.time()
        s = u.run_scf(nbnd=16, tol=1e-10, eig_tol=1e-11)
        da = u.solve_dfpt1(s, 0, 0, q1, tol=1e-9, st_tol=1e-10, maxiter=120)
        dc = u.solve_dfpt1(s, 0, 0, -q1, tol=1e-9, st_tol=1e-10, maxiter=120)
        rd = u.solve_dfpt2(s, da, dc, tol=1e-8, st_tol=1e-10, maxiter=120)
        Md = u.matrix_element_d2(s, rd, np.zeros(3), 12)
        dt = time.time() - ts
        row = {"sigma_ha": sg, "e_tot_ha": float(s["e_tot"]), "ef_ha": float(s["ef"]), "ef12_ha": float(rd["ef12"]), "Md00": float(np.real(Md[0, 0])), "Md_frob_occ": float(np.linalg.norm(Md[:8, :8])), "time_s": dt}
        gr_sig.append(row)
        print(f"  Graphite sigma={sg:.4f} Ha: E={row['e_tot_ha']:.6f} ef={row['ef_ha']:.6f} d2Ef={row['ef12_ha']:+.4e} Md00={row['Md00']:.6f} t={dt:.1f}s")
    save_json("results_graphite_sigma.json", {"graphite_sigma_conv": gr_sig})
    print("\nALL MATERIALS COMPLETE!")

if __name__ == "__main__":
    main()

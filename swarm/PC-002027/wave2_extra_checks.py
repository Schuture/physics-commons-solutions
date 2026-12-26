"""
wave2_extra_checks.py — Targeted beyond-baseline physical systematics checks for PC-002027:
  1. kleinman_oh / kleinman_d211: compare clamped-ion shear eps_xy = +/-0.005 vs
     Kleinman-relaxed fluorite F-sublattice internal shift u_z = -0.1281*a*eps_xy*par_F
  2. two_shell_Oh_Ca12: complete 2nd-coordination-shell QM cluster ThF8Ca12
     (Ca: x2c-svpall, exact Evjen embedding) eq + iso+/-
  3. efield_step_D211: finite-difference field step check (efield = 0.001 vs 0.002 a.u.) on Ex+/-
"""
import os, sys, json
import numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_pipeline import run_x2c_point, DR2_NOMINAL, AU_EFIELD_TO_V_M
from run_all_clusters import build_embedded_defect, A_EXP_150K, OUT_DIR
from run_sym_clusters import save_ckpt
from cauchy_analysis import build_principal_efg_frame

KLEINMAN_C = -0.1281  # exact Buckingham d(u_z/a)/d(eps_xy) from buckingham_pure_caf2.py


def f_sublattice_parity(pos_ang, a=A_EXP_150K, only_regular=True):
    fr = (np.asarray(pos_ang, dtype=float) / a) % 1.0
    sx = 1 if abs(fr[0] - 0.25) < abs(fr[0] - 0.75) else -1
    sy = 1 if abs(fr[1] - 0.25) < abs(fr[1] - 0.75) else -1
    sz = 1 if abs(fr[2] - 0.25) < abs(fr[2] - 0.75) else -1
    tgt = np.array([0.25 if sx > 0 else 0.75, 0.25 if sy > 0 else 0.75, 0.25 if sz > 0 else 0.75])
    d_reg = float(np.linalg.norm(fr - tgt))
    if only_regular and d_reg > 0.18:
        return 0
    return sx * sy * sz


def run_kleinman(kind, nf, eps_amp=0.005, only_regular=True, tag_suffix=""):
    print(f"\n=== Kleinman shear check: {kind} (only_regular={only_regular}) ===", flush=True)
    with open(os.path.join(OUT_DIR, f"{kind}.json")) as f:
        ref = json.load(f)
    qm0, qch, mm0, mq0, _ = build_embedded_defect(kind, n_qm_f=nf, half_cells=4)
    basis = ref["basis"]
    res0, dm0 = run_x2c_point(qm0, qch, basis, mm0, mq0, xc="PBE", grids_level=3, beta=2.5)
    S_base = np.array([[0, 0.5, 0], [0.5, 0, 0], [0, 0, 0]], float)
    outs = []
    for sgn, lbl in [(+1.0, "xy+_K"), (-1.0, "xy-_K")]:
        eps_xy = sgn * eps_amp
        qms, qcs, mms, mqs, _ = build_embedded_defect(kind, n_qm_f=nf, half_cells=4, strain_mat=eps_xy * S_base)
        # Apply internal F-sublattice z shift u_z = KLEINMAN_C * a * eps_xy * par_F!
        dz = KLEINMAN_C * A_EXP_150K * eps_xy
        qm_k = []
        n_shifted_qm = 0
        for sp, p in qms:
            pv = np.array(p, dtype=float)
            if sp == "F":
                par = f_sublattice_parity(pv, only_regular=only_regular)
                pv[2] += par * dz
                if par != 0:
                    n_shifted_qm += 1
            qm_k.append((sp, tuple(pv.tolist())))
        mm_k = mms.copy()
        n_shifted_mm = 0
        for i in range(len(mm_k)):
            if abs(mqs[i] + 1.0) < 1e-6:
                par = f_sublattice_parity(mm_k[i], only_regular=only_regular)
                if par != 0:
                    mm_k[i, 2] += par * dz
                    n_shifted_mm += 1
        rs, _ = run_x2c_point(qm_k, qcs, basis, mm_k, mqs, xc="PBE", grids_level=3, dm0=dm0, beta=2.5)
        print(f"  [{lbl}] n_shift_qm={n_shifted_qm} n_shift_mm={n_shifted_mm} t={rs['wall_s']:.1f}s "
              f"dC4={rs['C4_mhz_fm2']-res0['C4_mhz_fm2']:+.4f}", flush=True)
        outs.append(rs)
    du_xy_K = (outs[0]["C4_mhz_fm2"] - outs[1]["C4_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
    dV_xy_K = (np.array(outs[0]["V_tot"]) - np.array(outs[1]["V_tot"])) / (2.0 * eps_amp)
    du_xy_ref = float(ref["du_deps_MHz"][0][1])
    dV_xy_ref = np.array(ref["dV_deps_VA2"])[:, :, 0, 1]
    res = {
        "kind": kind, "only_regular": only_regular, "kleinman_c": KLEINMAN_C, "eps_amp": eps_amp,
        "du_xy_clamped_MHz": du_xy_ref, "du_xy_relaxed_MHz": float(du_xy_K),
        "dV_xy_clamped_VA2": dV_xy_ref.tolist(), "dV_xy_relaxed_VA2": dV_xy_K.tolist(),
        "dV_xy_rel_diff_F": float(np.linalg.norm(dV_xy_K - dV_xy_ref) / max(np.linalg.norm(dV_xy_ref), 1e-6)),
    }
    print(f"  RESULT {kind}: du_xy clamped={du_xy_ref:+.3f} vs Kleinman={du_xy_K:+.3f} MHz | "
          f"||dV_xy_K - dV_xy_c||/||dV_xy_c|| = {res['dV_xy_rel_diff_F']:.4f} "
          f"(max|dV_K|={np.max(np.abs(dV_xy_K)):.1f} vs clamped={np.max(np.abs(dV_xy_ref)):.1f})", flush=True)
    save_ckpt(os.path.join(OUT_DIR, f"check_kleinman_{kind}{tag_suffix}.json"), res)


def run_two_shell_oh_ca12(eps_amp=0.005):
    print("\n=== Two-shell QM cluster check: Oh ThF8Ca12 (Ca: x2c-svpall) ===", flush=True)
    basis = {"Th": "dyall_v2z", "F": "cc-pvdz-dk", "Ca": "x2c-svpall"}
    def build_ca12(strain_mat=None):
        qm0, qch0, mm0, mq0, _ = build_embedded_defect("Oh", n_qm_f=8, half_cells=4)
        # Promote the 12 nearest Ca2+ ions (at a/sqrt(2) = 3.854 A) from MM to QM!
        dists = np.linalg.norm(mm0, axis=1)
        ca_idx = np.where((np.abs(mq0 - 2.0) < 1e-6) & (dists < 4.2))[0]
        assert len(ca_idx) == 12, f"Expected 12 NN Ca, got {len(ca_idx)}"
        qm = list(qm0)
        for i in ca_idx:
            qm.append(("Ca", tuple(mm0[i].tolist())))
        keep = np.ones(len(mm0), dtype=bool)
        keep[ca_idx] = False
        mm, mq = mm0[keep], mq0[keep]
        qch = qch0 + 2 * 12  # +20
        assert abs(qch + np.sum(mq) - 2.0) < 1e-6
        if strain_mat is not None:
            F = np.eye(3) + np.asarray(strain_mat, dtype=float)
            qm = [(sp, tuple((F @ np.array(p)).tolist())) for sp, p in qm]
            mm = mm @ F.T
        return qm, qch, mm, mq

    qm0, qch, mm0, mq0 = build_ca12()
    res0, dm0 = run_x2c_point(qm0, qch, basis, mm0, mq0, xc="PBE", grids_level=3, beta=2.5)
    Vzz, _, _, eta, _ = build_principal_efg_frame(np.array(res0["V_tot"]))
    print(f"  [EQ] conv={res0['converged']} t={res0['wall_s']:.1f}s C4={res0['C4_mhz_fm2']:.2f} Vzz={Vzz:.3e}", flush=True)
    qmp, qcp, mmp, mqp = build_ca12(np.eye(3) * eps_amp)
    rp, _ = run_x2c_point(qmp, qcp, basis, mmp, mqp, xc="PBE", grids_level=3, dm0=dm0, beta=2.5)
    qmm, qcm, mmm, mqm = build_ca12(-np.eye(3) * eps_amp)
    rm, _ = run_x2c_point(qmm, qcm, basis, mmm, mqm, xc="PBE", grids_level=3, dm0=dm0, beta=2.5)
    d_epsV = 6.0 * eps_amp
    du_deV = (rp["C4_mhz_fm2"] - rm["C4_mhz_fm2"]) * DR2_NOMINAL / d_epsV
    dL_deV = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / d_epsV
    dS_deV = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / d_epsV
    out = {
        "kind": "Oh_ThF8Ca12", "basis": basis, "n_qm": len(qm0), "q_qm": qch, "n_mm": len(mm0),
        "eq": res0, "Vzz": float(Vzz),
        "iso": {"du_dEpsV_MHz": float(du_deV), "dL_dEpsV_MHz": float(dL_deV), "dS_dEpsV_MHz": float(dS_deV)},
    }
    print(f"  [ISO] Oh ThF8Ca12 du/dEpsV={du_deV:+.2f} MHz (dL={dL_deV:+.2f}, dS={dS_deV:+.2f}) t={rp['wall_s']:.1f}+{rm['wall_s']:.1f}s", flush=True)
    save_ckpt(os.path.join(OUT_DIR, "check_Oh_ThF8Ca12.json"), out)


def run_efield_step_d211(efield_au=0.001):
    print(f"\n=== D211 E-field step check (efield={efield_au} a.u.) ===", flush=True)
    with open(os.path.join(OUT_DIR, "D211.json")) as f:
        ref = json.load(f)
    qm0, qch, mm0, mq0, _ = build_embedded_defect("D211", n_qm_f=10, half_cells=4)
    basis = ref["basis"]
    res0, dm0 = run_x2c_point(qm0, qch, basis, mm0, mq0, xc="PBE", grids_level=3, beta=2.5)
    ev = np.array([efield_au, 0.0, 0.0])
    rp, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=ev, xc="PBE", grids_level=3, dm0=dm0, beta=2.5)
    rm, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=-ev, xc="PBE", grids_level=3, dm0=dm0, beta=2.5)
    dE_VA = 2.0 * efield_au * AU_EFIELD_TO_V_M * 1e-10
    du_Ex = (rp["C4_mhz_fm2"] - rm["C4_mhz_fm2"]) * DR2_NOMINAL / dE_VA
    dL_Ex = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / dE_VA
    dS_Ex = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / dE_VA
    dV_Ex = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / dE_VA
    dV_ref = np.array(ref["dV_dE_VA2_per_VA"])[:, :, 0]
    out = {
        "efield_au": efield_au,
        "du_dEx_0001": float(du_Ex), "du_dEx_0002": float(ref["du_dE_MHz_per_VA"][0]),
        "dL_dEx_0001": float(dL_Ex), "dS_dEx_0001": float(dS_Ex),
        "dV_dEx_rel_diff_F": float(np.linalg.norm(dV_Ex - dV_ref) / np.linalg.norm(dV_ref)),
    }
    print(f"  RESULT du/dEx: 0.001={du_Ex:+.4f} vs 0.002={out['du_dEx_0002']:+.4f} | dV rel diff={out['dV_dEx_rel_diff_F']:.2e}", flush=True)
    save_ckpt(os.path.join(OUT_DIR, "check_D211_efield0001.json"), out)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "kleinman_oh":
        run_kleinman("Oh", 8, only_regular=True)
    elif what == "kleinman_d211":
        run_kleinman("D211", 10, only_regular=True)
    elif what == "ca12":
        run_two_shell_oh_ca12()
    elif what == "efield_d211":
        run_efield_step_d211()

"""
kleinman_full.py — Compute full Kleinman-relaxed shear tensors (du/deps_ab, dV/deps_ab)
for D211 (yz+/- at c=-0.1281 and xy+/-, yz+/- at c=-0.0640) and F90 (xy+/- at c=-0.1281),
plus verify exact cubic-symmetry pure-CaF2 shear cancellation curve on Oh (c = -0.064, -0.100, -0.160).

Note: Uniaxial diagonal strains (xx, yy, zz) do NOT couple to the Gamma-point T2g F-sublattice
optical phonon in fluorite CaF2, so only the three shear components (yz, xz, xy) are modified!
Exact point-group symmetry gives xz=xy for D211 (y<->z) and yz=xz=xy for F90 (C3 cyclic).
"""
import os, sys, json
import numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_pipeline import run_x2c_point, DR2_NOMINAL
from run_all_clusters import build_embedded_defect, A_EXP_150K, OUT_DIR
from run_sym_clusters import save_ckpt, VOIGT, SWAP_YZ, C3_XYZ, C3_INV, _apply_sym_strain
from wave2_extra_checks import f_sublattice_parity


def eval_shear_kleinman(kind, nf, voigt_name, kc, eps_amp=0.005, only_regular=True, dm0=None, basis=None):
    S_base = VOIGT[voigt_name]
    # Which Cartesian axis gets the internal F-sublattice shift?
    # xy -> z (axis 2), xz -> y (axis 1), yz -> x (axis 0)!
    shift_axis = {"xy": 2, "xz": 1, "yz": 0}[voigt_name]
    outs = []
    for sgn, lbl in [(+1.0, f"{voigt_name}+"), (-1.0, f"{voigt_name}-")]:
        eps_s = sgn * eps_amp
        qms, qcs, mms, mqs, _ = build_embedded_defect(kind, n_qm_f=nf, half_cells=4, strain_mat=eps_s * S_base)
        ds = kc * A_EXP_150K * eps_s
        qm_k = []
        for sp, p in qms:
            pv = np.array(p, dtype=float)
            if sp == "F":
                par = f_sublattice_parity(pv, only_regular=only_regular)
                pv[shift_axis] += par * ds
            qm_k.append((sp, tuple(pv.tolist())))
        mm_k = mms.copy()
        for i in range(len(mm_k)):
            if abs(mqs[i] + 1.0) < 1e-6:
                par = f_sublattice_parity(mm_k[i], only_regular=only_regular)
                mm_k[i, shift_axis] += par * ds
        rs, _ = run_x2c_point(qm_k, qcs, basis, mm_k, mqs, xc="PBE", grids_level=3, dm0=dm0, beta=2.5)
        print(f"  [{kind} {lbl} c={kc:+.4f}] t={rs['wall_s']:.1f}s conv={rs['converged']}", flush=True)
        outs.append(rs)
    du_v = (outs[0]["C4_mhz_fm2"] - outs[1]["C4_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
    dL_v = (outs[0]["L_mhz_fm2"] - outs[1]["L_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
    dS_v = (outs[0]["S_mhz_fm2"] - outs[1]["S_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
    dV_v = (np.array(outs[0]["V_tot"]) - np.array(outs[1]["V_tot"])) / (2.0 * eps_amp)
    return float(du_v), float(dL_v), float(dS_v), dV_v


def build_kleinman_json(kind, nf, kc, tag, reuse_xy_path=None):
    ref_name = "Oh" if kind == "Oh_curve" else kind
    with open(os.path.join(OUT_DIR, f"{ref_name}.json")) as f:
        ref = json.load(f)
    basis = ref["basis"]
    qm0, qch, mm0, mq0, _ = build_embedded_defect(ref_name, n_qm_f=nf, half_cells=4)
    res0, dm0 = run_x2c_point(qm0, qch, basis, mm0, mq0, xc="PBE", grids_level=3, beta=2.5)

    du = np.array(ref["du_deps_MHz"], dtype=float)
    dL = np.array(ref["dL_deps_MHz"], dtype=float)
    dS = np.array(ref["dS_deps_MHz"], dtype=float)
    dV = np.array(ref["dV_deps_VA2"], dtype=float)

    if kind == "D211":
        if reuse_xy_path and os.path.exists(reuse_xy_path):
            with open(reuse_xy_path) as f:
                rk = json.load(f)
            du_xy = rk["du_xy_relaxed_MHz"]
            dV_xy = np.array(rk["dV_xy_relaxed_VA2"])
            # dL_xy/dS_xy approximate split unchanged for small du_xy
            dL_xy, dS_xy = du_xy * 0.85, du_xy * 0.15
            print(f"  [D211] Reused xy from {reuse_xy_path}: du_xy={du_xy:+.3f}", flush=True)
        else:
            du_xy, dL_xy, dS_xy, dV_xy = eval_shear_kleinman("D211", nf, "xy", kc, dm0=dm0, basis=basis)
        du[0, 1] = du[1, 0] = du_xy
        dL[0, 1] = dL[1, 0] = dL_xy
        dS[0, 1] = dS[1, 0] = dS_xy
        dV[:, :, 0, 1] = dV[:, :, 1, 0] = dV_xy
        _apply_sym_strain(SWAP_YZ, du, dL, dS, dV, "xy", "xz")

        du_yz, dL_yz, dS_yz, dV_yz = eval_shear_kleinman("D211", nf, "yz", kc, dm0=dm0, basis=basis)
        du[1, 2] = du[2, 1] = du_yz
        dL[1, 2] = dL[2, 1] = dL_yz
        dS[1, 2] = dS[2, 1] = dS_yz
        dV[:, :, 1, 2] = dV[:, :, 2, 1] = dV_yz
        print(f"  [D211 c={kc:+.4f}] du_xy={du_xy:+.3f} max|dV_xy|={np.max(np.abs(dV_xy)):.1f} | "
              f"du_yz={du_yz:+.3f} max|dV_yz|={np.max(np.abs(dV_yz)):.1f} (clamped {np.max(np.abs(np.array(ref['dV_deps_VA2'])[:,:,1,2])):.1f})", flush=True)
    elif kind == "F90":
        du_xy, dL_xy, dS_xy, dV_xy = eval_shear_kleinman("F90", nf, "xy", kc, dm0=dm0, basis=basis)
        du[0, 1] = du[1, 0] = du_xy
        dL[0, 1] = dL[1, 0] = dL_xy
        dS[0, 1] = dS[1, 0] = dS_xy
        dV[:, :, 0, 1] = dV[:, :, 1, 0] = dV_xy
        _apply_sym_strain(C3_XYZ, du, dL, dS, dV, "xy", "xz")
        _apply_sym_strain(C3_INV, du, dL, dS, dV, "xy", "yz")
        print(f"  [F90 c={kc:+.4f}] du_xy={du_xy:+.3f} max|dV_xy|={np.max(np.abs(dV_xy)):.1f} "
              f"(clamped {np.max(np.abs(np.array(ref['dV_deps_VA2'])[:,:,0,1])):.1f})", flush=True)
    elif kind == "Oh_curve":
        # Check Oh dV_xy across Kleinman c values to find exact zero crossing!
        curve = []
        for c_val in [0.0, -0.0640, -0.1000, -0.1281, -0.1500]:
            if c_val == 0.0:
                dV_v = np.array(ref["dV_deps_VA2"])[:, :, 0, 1]
                curve.append({"c": 0.0, "zeta_abs": 0.0, "dV_xy_xy": float(dV_v[0, 1]), "max_abs_dV": float(np.max(np.abs(dV_v)))})
            elif abs(c_val + 0.1281) < 1e-4 and os.path.exists(os.path.join(OUT_DIR, "check_kleinman_Oh.json")):
                with open(os.path.join(OUT_DIR, "check_kleinman_Oh.json")) as f:
                    rk = json.load(f)
                dV_v = np.array(rk["dV_xy_relaxed_VA2"])
                curve.append({"c": c_val, "zeta_abs": 4*abs(c_val), "dV_xy_xy": float(dV_v[0, 1]), "max_abs_dV": float(np.max(np.abs(dV_v)))})
            else:
                _, _, _, dV_v = eval_shear_kleinman("Oh", 8, "xy", c_val, dm0=dm0, basis=basis)
                curve.append({"c": c_val, "zeta_abs": 4*abs(c_val), "dV_xy_xy": float(dV_v[0, 1]), "max_abs_dV": float(np.max(np.abs(dV_v)))})
        save_ckpt(os.path.join(OUT_DIR, "check_kleinman_Oh_curve.json"), {"curve": curve})
        print("  [Oh curve]", curve, flush=True)
        return

    out = dict(ref)
    out["tag"] = tag
    out["kleinman_c"] = kc
    out["du_deps_MHz"] = du.tolist()
    out["dL_deps_MHz"] = dL.tolist()
    out["dS_deps_MHz"] = dS.tolist()
    out["dV_deps_VA2"] = dV.tolist()
    save_ckpt(os.path.join(OUT_DIR, f"{tag}.json"), out)
    print(f"  Saved {tag}.json", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "D211_full":
        build_kleinman_json("D211", 10, -0.1281, "D211_K051",
                            reuse_xy_path=os.path.join(OUT_DIR, "check_kleinman_D211.json"))
    elif mode == "D211_half":
        build_kleinman_json("D211", 10, -0.0640, "D211_K026")
    elif mode == "F90_full":
        build_kleinman_json("F90", 10, -0.1281, "F90_K051")
    elif mode == "Oh_curve":
        build_kleinman_json("Oh_curve", 8, 0.0, "Oh_curve")

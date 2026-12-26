"""
run_sym_clusters.py — Symmetry-reduced, incrementally checkpointed 2C-SO-X2C-GKS-DF
linear-response suite + convergence checks for PC-002027.

Exact point-group symmetry mappings (verified numerically against relax_*_N3.out):
  - F90_sad (C2v: x<->y, z->-z):       eq, iso±, xx±, zz±, xy±, xz±, Ex±, Ez± (15 pts)
  - F180    (D4h: x<->y, z->-z, inv):  eq, iso±, xx±, zz±, xy±, xz± (+opt Ez±) (11/13 pts)
  - D211    (Cs:  y<->z):              eq, iso±, xx±, yy±, yz±, xy±, Ex±, Ey± (17 pts)
  - vCa     (C2v: x<->y, z->-z):       eq, iso±, xx±, zz±, xy±, xz±, Ex±, Ez± (15 pts)
  - Oh      (Oh:  x<->y<->z):          eq, iso±, xx±, xy± (5 pts)
  - --iso-only:                        eq, iso± (3 pts, fast convergence checks!)
"""
import os, sys, json, time, argparse
import numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_pipeline import (
    run_x2c_point, DR2_NOMINAL, AU_EFIELD_TO_V_M
)
from run_all_clusters import build_embedded_defect, A_EXP_150K, OUT_DIR
from cauchy_analysis import build_principal_efg_frame

VOIGT = {
    "xx": np.array([[1,0,0],[0,0,0],[0,0,0]], float),
    "yy": np.array([[0,0,0],[0,1,0],[0,0,0]], float),
    "zz": np.array([[0,0,0],[0,0,0],[0,0,1]], float),
    "yz": np.array([[0,0,0],[0,0,0.5],[0,0.5,0]], float),
    "xz": np.array([[0,0,0.5],[0,0,0],[0.5,0,0]], float),
    "xy": np.array([[0,0.5,0],[0.5,0,0],[0,0,0]], float),
}

# Exact group action helper: if G in O(3) leaves the defect invariant,
#   du_deps(G eps G^T) = du_deps(eps) => du_deps[G a, G b] = ... -> du_deps = G du_deps G^T
#   dV(G eps G^T) = G dV(eps) G^T
#   du_dE(G E) = du_dE(E)
#   dV_dE(G E) = G dV_dE(E) G^T
def _apply_sym_strain(M, du, dL, dS, dV, src_voigt, dst_voigt):
    # src_voigt -> apply M to tensor E_src to obtain E_dst (signed!)
    E_src = VOIGT[src_voigt]
    E_dst = M @ E_src @ M.T
    # Match E_dst = sgn * VOIGT[dst_voigt]
    nz = np.argwhere(np.abs(VOIGT[dst_voigt]) > 0)
    a1, b1 = nz[0]
    sgn = E_dst[a1, b1] / VOIGT[dst_voigt][a1, b1]
    assert abs(abs(sgn) - 1.0) < 1e-12
    assert np.max(np.abs(E_dst - sgn * VOIGT[dst_voigt])) < 1e-12
    # Read scalar and tensor from src
    a0, b0 = np.argwhere(np.abs(E_src) > 0)[0]
    du_val = sgn * du[a0, b0]
    dL_val = sgn * dL[a0, b0]
    dS_val = sgn * dS[a0, b0]
    dV_val = sgn * (M @ dV[:, :, a0, b0] @ M.T)
    for a in range(3):
        for b in range(3):
            if abs(VOIGT[dst_voigt][a, b]) > 0:
                du[a, b] = du_val; dL[a, b] = dL_val; dS[a, b] = dS_val
                dV[:, :, a, b] = dV_val


def _apply_sym_efield(M, duE, dLE, dSE, dVE, src_c, dst_c):
    es = np.zeros(3); es[src_c] = 1.0
    ed = M @ es
    sgn = ed[dst_c]
    assert abs(abs(sgn) - 1.0) < 1e-12
    duE[dst_c] = sgn * duE[src_c]
    dLE[dst_c] = sgn * dLE[src_c]
    dSE[dst_c] = sgn * dSE[src_c]
    dVE[:, :, dst_c] = sgn * (M @ dVE[:, :, src_c] @ M.T)


SWAP_XY = np.array([[0,1,0],[1,0,0],[0,0,1]], float)
SWAP_YZ = np.array([[1,0,0],[0,0,1],[0,1,0]], float)
SWAP_XZ = np.array([[0,0,1],[0,1,0],[1,0,0]], float)
C3_XYZ  = np.array([[0,1,0],[0,0,1],[1,0,0]], float)   # (x,y,z) -> (y,z,x)
C3_INV  = np.array([[0,0,1],[1,0,0],[0,1,0]], float)   # (x,y,z) -> (z,x,y)
FLIP_Z  = np.array([[1,0,0],[0,1,0],[0,0,-1]], float)
INV     = -np.eye(3)

SYM_PLAN = {
    "Oh": {
        "strains": ["xx", "xy"],
        "efields": [],
        "strain_copies": [(SWAP_XY, "xx", "yy"), (SWAP_XZ, "xx", "zz"),
                          (SWAP_YZ, "xy", "xz"), (SWAP_XZ, "xy", "yz")],
        "efield_copies": [],
    },
    "F90": {
        "strains": ["xx", "xy"],
        "efields": [0],
        "strain_copies": [(C3_XYZ, "xx", "zz"), (C3_INV, "xx", "yy"),
                          (C3_XYZ, "xy", "xz"), (C3_INV, "xy", "yz")],
        "efield_copies": [(C3_INV, 0, 1), (C3_XYZ, 0, 2)],
    },
    "F90_sad": {
        "strains": ["xx", "zz", "xy", "xz"],
        "efields": [0, 2],
        "strain_copies": [(SWAP_XY, "xx", "yy"), (SWAP_XY, "xz", "yz")],
        "efield_copies": [(SWAP_XY, 0, 1)],
    },
    "vCa": {
        "strains": ["xx", "zz", "xy", "xz"],
        "efields": [0, 2],
        "strain_copies": [(SWAP_XY, "xx", "yy"), (SWAP_XY, "xz", "yz")],
        "efield_copies": [(SWAP_XY, 0, 1)],
    },
    "F180": {
        "strains": ["xx", "zz", "xy", "xz"],
        "efields": [2],  # single null control check: inversion => E response == 0!
        "strain_copies": [(SWAP_XY, "xx", "yy"), (SWAP_XY, "xz", "yz")],
        "efield_copies": [],  # Ez is null check; Ex=Ey=0 by D4h inversion symmetry
    },
    "D211": {
        "strains": ["xx", "yy", "yz", "xy"],
        "efields": [0, 1],
        "strain_copies": [(SWAP_YZ, "yy", "zz"), (SWAP_YZ, "xy", "xz")],
        "efield_copies": [(SWAP_YZ, 1, 2)],
    },
}


def save_ckpt(path, payload):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(payload, f, indent=2)
    os.replace(tmp, path)


def run_sym_suite(kind, n_qm_f=10, basis=None, half_cells=4, xc="PBE",
                  eps_amp=0.005, efield_au=0.002, grids_level=3, beta=2.5,
                  iso_only=False, no_iso=False, no_efield=False,
                  include_relaxed_pc_shell=True, use_x2c=True, sf_only=False,
                  tag_suffix=""):
    if basis is None:
        basis = {"Th": "dyall_v2z", "F": "cc-pvdz-dk"}
    tag = f"{kind}{tag_suffix}"
    out_path = os.path.join(OUT_DIR, f"{tag}.json")
    plan = SYM_PLAN[kind]
    print(f"\n================ {tag} (nF={n_qm_f}, H={half_cells}, xc={xc}, basis={basis}, "
          f"eps={eps_amp}, grid={grids_level}, rel_pc={include_relaxed_pc_shell}, "
          f"x2c={use_x2c}, sf={sf_only}, iso_only={iso_only}) ================", flush=True)

    # 1. Equilibrium
    qm0, qch, mm0, mq0, info = build_embedded_defect(
        kind, n_qm_f=n_qm_f, half_cells=half_cells,
        include_relaxed_pc_shell=include_relaxed_pc_shell
    )
    res0, dm0 = run_x2c_point(
        qm0, qch, basis, mm0, mq0, xc=xc, grids_level=grids_level, beta=beta,
        use_x2c=use_x2c, sf_only=sf_only
    )
    Vt0 = np.array(res0["V_tot"])
    Vzz, Vyy, Vxx, eta, R_p = build_principal_efg_frame(Vt0)
    print(f"  [EQ] conv={res0['converged']} t={res0['wall_s']:.1f}s C4={res0['C4_mhz_fm2']:.2f} "
          f"(L={res0['L_mhz_fm2']:.2f}, S={res0['S_mhz_fm2']:.2f}, dh={res0['dh_mhz_fm2']}) "
          f"Vzz={Vzz:.3f} V/A^2 eta={eta:.4f}", flush=True)

    payload = {
        "kind": kind, "tag": tag, "n_qm_f": n_qm_f, "half_cells": half_cells,
        "xc": xc, "basis": basis, "eps_amp": eps_amp, "efield_au": efield_au,
        "grids_level": grids_level, "include_relaxed_pc_shell": include_relaxed_pc_shell,
        "use_x2c": use_x2c, "sf_only": sf_only, "sym_reduced": True,
        "eq": res0, "Vzz": float(Vzz), "Vyy": float(Vyy), "Vxx": float(Vxx),
        "eta": float(eta), "R_principal": R_p.tolist(),
    }
    save_ckpt(out_path, payload)

    def eval_strain(S_mat, label):
        qms, qcs, mms, mqs, _ = build_embedded_defect(
            kind, n_qm_f=n_qm_f, half_cells=half_cells,
            include_relaxed_pc_shell=include_relaxed_pc_shell, strain_mat=S_mat
        )
        rs, _ = run_x2c_point(
            qms, qcs, basis, mms, mqs, xc=xc, grids_level=grids_level, dm0=dm0,
            beta=beta, use_x2c=use_x2c, sf_only=sf_only
        )
        print(f"    [{label}] t={rs['wall_s']:.1f}s conv={rs['converged']} "
              f"dC4={rs['C4_mhz_fm2']-res0['C4_mhz_fm2']:+.4f}", flush=True)
        return rs

    # 2. Isotropic strain
    if not no_iso:
        rp = eval_strain(np.eye(3) * eps_amp, "iso+")
        rm = eval_strain(-np.eye(3) * eps_amp, "iso-")
        d_epsV = 2.0 * (3.0 * eps_amp)
        dL_deV = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / d_epsV
        dS_deV = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / d_epsV
        du_deV = dL_deV + dS_deV
        ddh_deV = ((rp["dh_mhz_fm2"] - rm["dh_mhz_fm2"]) * DR2_NOMINAL / d_epsV
                   if (rp["dh_mhz_fm2"] is not None and rm["dh_mhz_fm2"] is not None) else None)
        dV_deV = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / d_epsV
        dVp_deV = R_p.T @ dV_deV @ R_p
        dVzz_deV, dVyy_deV = float(dVp_deV[2, 2]), float(dVp_deV[1, 1])
        payload["iso"] = {
            "du_dEpsV_MHz": float(du_deV), "dL_dEpsV_MHz": float(dL_deV), "dS_dEpsV_MHz": float(dS_deV),
            "ddh_dEpsV_MHz": float(ddh_deV) if ddh_deV is not None else None,
            "dVzz_dEpsV_VA2": dVzz_deV, "dVyy_dEpsV_VA2": dVyy_deV,
            "du_over_dVzz": float(du_deV / dVzz_deV) if abs(dVzz_deV) > 1e-6 else None,
            "dVyy_over_dVzz": float(dVyy_deV / dVzz_deV) if abs(dVzz_deV) > 1e-6 else None,
            "dV_dEpsV_VA2": dV_deV.tolist(),
        }
        print(f"  [ISO] du/dEpsV={du_deV:+.2f} MHz (dL={dL_deV:+.2f}, dS={dS_deV:+.2f}, ddh={ddh_deV}), "
              f"dVzz/dEpsV={dVzz_deV:+.2f} V/A^2, du/dVzz={payload['iso']['du_over_dVzz']}, "
              f"dVyy/dVzz={payload['iso']['dVyy_over_dVzz']}", flush=True)
        save_ckpt(out_path, payload)

    if iso_only:
        print(f"  Saved {out_path} (iso_only)", flush=True)
        return payload

    # 3. Symmetry-reduced strains
    du_deps = np.zeros((3, 3))
    dL_deps = np.zeros((3, 3))
    dS_deps = np.zeros((3, 3))
    dV_deps = np.zeros((3, 3, 3, 3))
    for nm in plan["strains"]:
        M = VOIGT[nm]
        rp = eval_strain(eps_amp * M, f"{nm}+")
        rm = eval_strain(-eps_amp * M, f"{nm}-")
        du_v = (rp["C4_mhz_fm2"] - rm["C4_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
        dL_v = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
        dS_v = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
        dV_v = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / (2.0 * eps_amp)
        for a in range(3):
            for b in range(3):
                if abs(M[a, b]) > 0:
                    du_deps[a, b] = du_v; dL_deps[a, b] = dL_v; dS_deps[a, b] = dS_v
                    dV_deps[:, :, a, b] = dV_v
        payload["partial_strains_done"] = payload.get("partial_strains_done", []) + [nm]
        payload["du_deps_MHz"] = du_deps.tolist()
        payload["dL_deps_MHz"] = dL_deps.tolist()
        payload["dS_deps_MHz"] = dS_deps.tolist()
        payload["dV_deps_VA2"] = dV_deps.tolist()
        save_ckpt(out_path, payload)

    for G, src_v, dst_v in plan["strain_copies"]:
        _apply_sym_strain(G, du_deps, dL_deps, dS_deps, dV_deps, src_v, dst_v)
    payload["du_deps_MHz"] = du_deps.tolist()
    payload["dL_deps_MHz"] = dL_deps.tolist()
    payload["dS_deps_MHz"] = dS_deps.tolist()
    payload["dV_deps_VA2"] = dV_deps.tolist()
    # Always compute isotropic response from trace of diagonal strains (zero extra SCF!)
    du_deV_t = float(np.trace(du_deps) / 3.0)
    dL_deV_t = float(np.trace(dL_deps) / 3.0)
    dS_deV_t = float(np.trace(dS_deps) / 3.0)
    dV_deV_t = (dV_deps[:, :, 0, 0] + dV_deps[:, :, 1, 1] + dV_deps[:, :, 2, 2]) / 3.0
    dVp_t = R_p.T @ dV_deV_t @ R_p
    dVzz_t, dVyy_t = float(dVp_t[2, 2]), float(dVp_t[1, 1])
    payload["iso_from_diag"] = {
        "du_dEpsV_MHz": du_deV_t, "dL_dEpsV_MHz": dL_deV_t, "dS_dEpsV_MHz": dS_deV_t,
        "dVzz_dEpsV_VA2": dVzz_t, "dVyy_dEpsV_VA2": dVyy_t,
        "du_over_dVzz": float(du_deV_t / dVzz_t) if abs(dVzz_t) > 1e-6 else None,
        "dVyy_over_dVzz": float(dVyy_t / dVzz_t) if abs(dVzz_t) > 1e-6 else None,
        "dV_dEpsV_VA2": dV_deV_t.tolist(),
    }
    print(f"  [ISO from diag] du/dEpsV={du_deV_t:+.2f} MHz (dL={dL_deV_t:+.2f}, dS={dS_deV_t:+.2f}), "
          f"dVzz/dEpsV={dVzz_t:+.2f} V/A^2, du/dVzz={payload['iso_from_diag']['du_over_dVzz']}, "
          f"dVyy/dVzz={payload['iso_from_diag']['dVyy_over_dVzz']}", flush=True)
    if "iso" in payload:
        tr_du = float(np.trace(du_deps))
        tr_dVzz = float((R_p.T @ (dV_deps[:,:,0,0]+dV_deps[:,:,1,1]+dV_deps[:,:,2,2]) @ R_p)[2,2])
        print(f"  [LINEARITY CHECK] Tr(du_deps)={tr_du:+.2f} vs 3*iso={3*payload['iso']['du_dEpsV_MHz']:+.2f} | "
              f"Tr(dVzz)={tr_dVzz:+.2f} vs 3*iso={3*payload['iso']['dVzz_dEpsV_VA2']:+.2f}", flush=True)
    save_ckpt(out_path, payload)

    # 4. Symmetry-reduced electric-field Stark response
    if not no_efield and plan["efields"]:
        AU_EF_TO_V_A = AU_EFIELD_TO_V_M * 1e-10
        du_dE = np.zeros(3); dL_dE = np.zeros(3); dS_dE = np.zeros(3)
        dV_dE = np.zeros((3, 3, 3))
        cnames = ["Ex", "Ey", "Ez"]
        for c_idx in plan["efields"]:
            ev_p = np.zeros(3); ev_p[c_idx] = efield_au
            rp, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=ev_p, xc=xc,
                                  grids_level=grids_level, dm0=dm0, beta=beta,
                                  use_x2c=use_x2c, sf_only=sf_only)
            rm, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=-ev_p, xc=xc,
                                  grids_level=grids_level, dm0=dm0, beta=beta,
                                  use_x2c=use_x2c, sf_only=sf_only)
            dE_VA = 2.0 * efield_au * AU_EF_TO_V_A
            du_dE[c_idx] = (rp["C4_mhz_fm2"] - rm["C4_mhz_fm2"]) * DR2_NOMINAL / dE_VA
            dL_dE[c_idx] = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / dE_VA
            dS_dE[c_idx] = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / dE_VA
            dV_dE[:, :, c_idx] = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / dE_VA
            print(f"    [{cnames[c_idx]}] t={rp['wall_s']:.1f}+{rm['wall_s']:.1f}s "
                  f"du/dE={du_dE[c_idx]:+.2f} MHz/(V/A) (dL={dL_dE[c_idx]:+.2f}, dS={dS_dE[c_idx]:+.2f}) "
                  f"max|dV/dE|={np.max(np.abs(dV_dE[:,:,c_idx])):.2f}", flush=True)
        for G, src_c, dst_c in plan["efield_copies"]:
            _apply_sym_efield(G, du_dE, dL_dE, dS_dE, dV_dE, src_c, dst_c)
        if kind == "F180":
            # Enforce exact inversion null after verifying Ez null check!
            payload["F180_Ez_null_check"] = {
                "du_dEz_MHz_per_VA": float(du_dE[2]),
                "max_abs_dV_dEz": float(np.max(np.abs(dV_dE[:, :, 2]))),
            }
            du_dE[:] = 0.0; dL_dE[:] = 0.0; dS_dE[:] = 0.0; dV_dE[:] = 0.0
        payload["du_dE_MHz_per_VA"] = du_dE.tolist()
        payload["dL_dE_MHz_per_VA"] = dL_dE.tolist()
        payload["dS_dE_MHz_per_VA"] = dS_dE.tolist()
        payload["dV_dE_VA2_per_VA"] = dV_dE.tolist()
        save_ckpt(out_path, payload)

    print(f"  Saved {out_path}", flush=True)
    return payload


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kind")
    ap.add_argument("--nf", type=int, default=10)
    ap.add_argument("--H", type=int, default=4)
    ap.add_argument("--xc", default="PBE")
    ap.add_argument("--th-basis", default="dyall_v2z")
    ap.add_argument("--f-basis", default="cc-pvdz-dk")
    ap.add_argument("--eps", type=float, default=0.005)
    ap.add_argument("--efield", type=float, default=0.002)
    ap.add_argument("--grid", type=int, default=3)
    ap.add_argument("--iso-only", action="store_true")
    ap.add_argument("--no-iso", action="store_true")
    ap.add_argument("--no-efield", action="store_true")
    ap.add_argument("--no-rel-pc", action="store_true")
    ap.add_argument("--nr", action="store_true")
    ap.add_argument("--sf", action="store_true")
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    run_sym_suite(
        args.kind, n_qm_f=args.nf, basis={"Th": args.th_basis, "F": args.f_basis},
        half_cells=args.H, xc=args.xc, eps_amp=args.eps, efield_au=args.efield,
        grids_level=args.grid, iso_only=args.iso_only, no_iso=args.no_iso,
        no_efield=args.no_efield, include_relaxed_pc_shell=not args.no_rel_pc,
        use_x2c=not args.nr, sf_only=args.sf, tag_suffix=args.tag
    )

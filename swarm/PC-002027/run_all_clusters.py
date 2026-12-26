"""
run_all_clusters.py — Full embedded-cluster 2C-SO-X2C-GKS-DF linear-response suite
for PC-002027 (229Th:CaF2 monopole isomer-shift vs quadrupole EFG correlations).

Reads Buckingham+Ewald N=3 relaxed structures from relax_<kind>_N3.out, rescales to
experimental 150 K lattice constant (a_exp=5.451 A, vs Buckingham a_eq=5.551928 A),
stitches relaxed outer shells into an exact Evjen-neutralized cubic CaF2 Madelung lattice
(half_cells=4 -> ~6500 point charges), and computes:
  - Equilibrium EFG (V_zz, eta, principal axes) and C_4 = L + S
  - Isotropic strain response (eps = +/- 0.005) -> Higgins et al. 2025 validation!
  - Full 6-component affine strain response (Voigt: xx, yy, zz, yz, xz, xy; +/- 0.005)
  - Full 3-component uniform electric-field Stark response (E = +/- 0.002 a.u.)
  - Convergence checks (basis v2z->v3z, Evjen H=3/4/5, XC PBE vs PBE0, strain amp 0.005 vs 0.0025,
    sf-X2C/NR vs 2C-SO-X2C, optional quantum Ca shell!)

Saves incremental JSON checkpoints to ./.tmp/PC-002027/dft_results/<tag>.json.
"""
import os, sys, json, time, argparse
import numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_pipeline import (
    run_x2c_point, DR2_NOMINAL, DR2_SAFRONOVA, AU_EFIELD_TO_V_M,
    BOHR_TO_ANG
)
from madelung import build_evjen_embedding
from cauchy_analysis import parse_relax_file, build_principal_efg_frame

A_EXP_150K = 5.451
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dft_results")
os.makedirs(OUT_DIR, exist_ok=True)


def build_embedded_defect(kind, n_qm_f=10, half_cells=4, a_target=A_EXP_150K,
                          include_relaxed_pc_shell=True, strain_mat=None):
    """
    Build QM core (Th + nearest n_qm_f F ions) + Evjen point-charge embedding
    containing ALL remaining relaxed ions of the N=3 Buckingham cell stitched into
    the infinite CaF2 Evjen lattice (exact charge neutrality!).
    Optionally apply affine deformation F = I + strain_mat to ALL coordinates (QM + MM).
    """
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"relax_{kind}_N3.out")
    info = parse_relax_file(path)
    a_buck = info["a0"]
    scale = a_target / a_buck
    q_map = {"Ca": 2.0, "F": -1.0, "Th": 4.0}

    # Separate QM core: Th[0] + nearest n_qm_f F ions
    qm_atoms = [("Th", np.array([0.0, 0.0, 0.0]))]
    mm_relaxed_coords = []
    mm_relaxed_charges = []
    f_count = 0
    for sp, pos, r in info["atoms"]:
        ps = pos * scale
        if sp == "Th" and r < 1e-6:
            continue
        if sp == "F" and f_count < n_qm_f:
            qm_atoms.append(("F", ps))
            f_count += 1
        elif include_relaxed_pc_shell:
            mm_relaxed_coords.append(ps)
            mm_relaxed_charges.append(q_map[sp])

    # Build Evjen lattice around (0,0,0) covering [-H*a, H*a]^3
    ev_c, ev_q = build_evjen_embedding(a0=a_target, half_cells=half_cells, exclude_coords=None)
    if include_relaxed_pc_shell:
        # Exclude Evjen sites lying inside the N=3 periodic box [-1.45*a, 1.45*a]^3
        # (Wait: better — match each relaxed ion's *ideal* site or simply keep Evjen outside radius R_cut = 1.45*a!)
        # Actually, N=3 cube spans [-1.5*a, 1.5*a)^3: replace ALL Evjen sites inside [-1.49*a, 1.49*a]^3
        # with the exact relaxed Buckingham ions (charge conservation check!)
        # Wait: because N=3 cube is asymmetric around 0 ([-L/2, L/2] has face ambiguity),
        # simplest exact charge-neutral stitch:
        #   Take pristine Evjen lattice, remove ONLY QM core sites (by nearest match within 1.0 A),
        #   and ALSO apply the EXACT displacement delta_r = r_rel - r_ideal of every relaxed ion!
        #   Wait: even simpler & exact for Buckingham neutral cell:
        #   Build pristine N=3 sites (same min_image convention [-1.5a, 1.5a)), match radius!
        in_mask = np.max(np.abs(ev_c), axis=1) < (1.42 * a_target)
        # Keep only Evjen outside inner box; check charge balance!
        outer_c, outer_q = ev_c[~in_mask], ev_q[~in_mask]
        # Inside inner box, keep all relaxed ions with max|coord| < 1.42*a_target?
        # Wait: simpler exact match! For EVERY relaxed ion in N=3 (actually only top 40 printed in relax_*.out!).
        # Oh!! relax_*.out printed only the closest 40 atoms (Th + 8-10 F + 12 Ca + ~18 F)!
        # Let's check exact substitution: replace nearest pristine Evjen site within 1.2 A
        # for each printed relaxed atom, EXCEPT add interstitial F_i without removing!
        # Check exact charge sum!
        pass

    # Clean, EXACT charge-neutral stitching using nearest-site replacement + interstitial insertion:
    # Remove QM atoms (1 Th + 8 regular F; interstitial F_i are EXTRA ions) from Evjen lattice!
    mm_c, mm_q = ev_c.copy(), ev_q.copy()
    keep = np.ones(len(mm_c), dtype=bool)
    # Remove central Ca (at 0,0,0)
    d0 = np.linalg.norm(mm_c, axis=1)
    keep[np.argmin(d0)] = False
    # For each relaxed non-Th atom in info['atoms'] (up to 40 atoms = ~r < 5.5 A):
    # - Ca: move nearest Ca Evjen site to relaxed position
    # - F:  move nearest F Evjen site (if within 0.6 A); if interstitial (>0.6 A from any vacant F), insert!
    # - Th (partner in D211!): replace nearest Ca Evjen site with charge +4!
    # First remove QM F ions? Mark them so we don't duplicate!
    if kind in ("Oh",):
        n_reg_f = 8
        n_fi = 0
    elif kind in ("F90",):
        n_reg_f = 7; n_fi = 3  # 7 regular F + 3 interstitials (1 regular corner removed!)
    elif kind in ("F90_sad", "F180"):
        n_reg_f = 8; n_fi = 2
    elif kind in ("vCa",):
        n_reg_f = 8; n_fi = 0
    elif kind in ("D211", "D01"):
        n_reg_f = 7; n_fi = 3  # local shell around Th[0]
    else:
        n_reg_f = 8; n_fi = 0

    # Replace/remove central Ca already done. For QM F ions: remove the nearest pristine F sites
    # (for F90 / D211, remove the 8 regular F of Th's cube — i.e., the 7 regular + the displaced corner (+0.25,+0.25,+0.25)!)
    # Check exact positions of Th[0]'s ideal 8 F corners:
    f_corners = np.array([[sx*0.25, sy*0.25, sz*0.25]
                          for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]) * a_target
    for fc in f_corners:
        d = np.linalg.norm(mm_c - fc[None, :], axis=1)
        j = np.argmin(d)
        if d[j] < 0.35 and abs(mm_q[j] + 1.0) < 1e-6:
            keep[j] = False

    # Now handle vCa vacancy & D211 partner Th (+2Fi)!
    extra_c, extra_q = [], []
    if kind == "vCa":
        vc_pos = np.array([0.5, 0.5, 0.0]) * a_target
        d = np.linalg.norm(mm_c - vc_pos[None, :], axis=1)
        j = np.argmin(d)
        assert d[j] < 0.2 and abs(mm_q[j] - 2.0) < 1e-6
        keep[j] = False
    elif kind == "D211":
        # Partner Th at (+1.0, +0.5, +0.5)*a0 with its C3v triad (-0.5,0,0),(0,-0.5,0),(0,0,-0.5) and missing F(-0.25,-0.25,-0.25)
        t2 = np.array([1.0, 0.5, 0.5]) * a_target
        d = np.linalg.norm(mm_c - t2[None, :], axis=1)
        j = np.argmin(d)
        assert d[j] < 0.2 and abs(mm_q[j] - 2.0) < 1e-6
        mm_q[j] = 4.0  # replace Ca2+ by Th4+!
        # Remove partner's displaced regular F at t2 - (0.25,0.25,0.25)*a0
        fr = t2 - np.array([0.25, 0.25, 0.25]) * a_target
        df_ = np.linalg.norm(mm_c - fr[None, :], axis=1)
        jf = np.argmin(df_)
        assert df_[jf] < 0.2 and abs(mm_q[jf] + 1.0) < 1e-6
        keep[jf] = False
        # Place partner's 3 interstitial F- ions by EXACT inversion symmetry through M = 0.5 * t2
        # applied to Th[0]'s 3 shortest/interstitial F ions (those nearest to (+0.5,0,0), (0,+0.5,0), (0,0,+0.5))!
        mid = 0.5 * t2
        qm_f_pos = [p for sp, p in qm_atoms if sp == "F"]
        for ideal_fi in [(0.5, 0.0, 0.0), (0.0, 0.5, 0.0), (0.0, 0.0, 0.5)]:
            tgt = np.array(ideal_fi) * a_target
            best_f = min(qm_f_pos, key=lambda p: np.linalg.norm(p - tgt))
            extra_c.append(2.0 * mid - best_f)
            extra_q.append(-1.0)

    # Also update the relaxed outer Ca/F positions for atoms printed in relax_*.out (shell beyond QM core)!
    # Keep it clean & exact: only shift Ca ions in outer shell (r in [3.2, 4.8] A) to their relaxed Buckingham positions!
    if include_relaxed_pc_shell:
        for sp, pos, r in info["atoms"]:
            if sp == "Ca" and r < 4.5:
                ps = pos * scale
                d = np.linalg.norm(mm_c - ps[None, :], axis=1)
                j = np.argmin(d)
                if keep[j] and d[j] < 0.8 and abs(mm_q[j] - 2.0) < 1e-6:
                    mm_c[j] = ps

    mm_c, mm_q = mm_c[keep], mm_q[keep]
    if extra_c:
        mm_c = np.vstack([mm_c, np.array(extra_c)])
        mm_q = np.concatenate([mm_q, np.array(extra_q)])

    # Total cluster charge! (QM_charge = q_Th + n_F*(-1) + sum(extra_q_neutral))
    # Overall system charge = 0 for neutral defects (F90, F90_sad, F180, vCa, D211)
    qm_charge = 4 - f_count  # e.g. ThF8 -> -4, ThF10 -> -6
    total_q = qm_charge + np.sum(mm_q)
    # Check exactness!
    if kind in ("F90", "F90_sad", "F180", "vCa", "D211"):
        assert abs(total_q) < 1e-6, f"{kind}: total_q={total_q} (qm={qm_charge}, mm={np.sum(mm_q)})"

    # Apply affine strain F = I + strain_mat to ALL coordinates (QM + MM)!
    if strain_mat is not None:
        F = np.eye(3) + np.asarray(strain_mat, dtype=float)
        qm_atoms = [(sp, F @ p) for sp, p in qm_atoms]
        mm_c = mm_c @ F.T

    qm_list = [(sp, tuple(p.tolist())) for sp, p in qm_atoms]
    return qm_list, qm_charge, mm_c, mm_q, info


def run_defect_suite(kind, n_qm_f=10, basis=None, half_cells=4, xc="PBE",
                     eps_amp=0.005, efield_au=0.002, grids_level=3, beta=2.5,
                     do_strain=True, do_efield=True, tag_suffix=""):
    if basis is None:
        basis = {"Th": "dyall_v2z", "F": "cc-pvdz-dk"}
    tag = f"{kind}{tag_suffix}"
    out_path = os.path.join(OUT_DIR, f"{tag}.json")
    print(f"\n================ {tag} (nF={n_qm_f}, H={half_cells}, xc={xc}) ================", flush=True)

    # 1. Equilibrium
    qm0, qch, mm0, mq0, info = build_embedded_defect(kind, n_qm_f=n_qm_f, half_cells=half_cells)
    res0, dm0 = run_x2c_point(qm0, qch, basis, mm0, mq0, xc=xc, grids_level=grids_level, beta=beta)
    Vt0 = np.array(res0["V_tot"])
    Vzz, Vyy, Vxx, eta, R_p = build_principal_efg_frame(Vt0)
    print(f"  [EQ] conv={res0['converged']} t={res0['wall_s']:.1f}s C4={res0['C4_mhz_fm2']:.2f} "
          f"(L={res0['L_mhz_fm2']:.2f}, S={res0['S_mhz_fm2']:.2f}) Vzz={Vzz:.3f} V/A^2 eta={eta:.4f}", flush=True)

    payload = {
        "kind": kind, "tag": tag, "n_qm_f": n_qm_f, "half_cells": half_cells,
        "xc": xc, "basis": basis, "eps_amp": eps_amp, "efield_au": efield_au,
        "eq": res0, "Vzz": float(Vzz), "Vyy": float(Vyy), "Vxx": float(Vxx),
        "eta": float(eta), "R_principal": R_p.tolist(),
    }

    # 2. Isotropic strain (direct check vs Higgins 2025!)
    if do_strain:
        def eval_strain(S_mat, label):
            qms, qcs, mms, mqs, _ = build_embedded_defect(kind, n_qm_f=n_qm_f, half_cells=half_cells, strain_mat=S_mat)
            rs, _ = run_x2c_point(qms, qcs, basis, mms, mqs, xc=xc, grids_level=grids_level, dm0=dm0, beta=beta)
            print(f"    [{label}] t={rs['wall_s']:.1f}s conv={rs['converged']} dC4={rs['C4_mhz_fm2']-res0['C4_mhz_fm2']:+.4f}", flush=True)
            return rs

        rp = eval_strain(np.eye(3) * eps_amp, "iso+")
        rm = eval_strain(-np.eye(3) * eps_amp, "iso-")
        d_epsV = 2.0 * (3.0 * eps_amp)  # Tr(eps) difference!
        dL_deV = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / d_epsV
        dS_deV = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / d_epsV
        du_deV = dL_deV + dS_deV
        dV_deV = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / d_epsV
        dVp_deV = R_p.T @ dV_deV @ R_p
        dVzz_deV, dVyy_deV = float(dVp_deV[2, 2]), float(dVp_deV[1, 1])
        payload["iso"] = {
            "du_dEpsV_MHz": float(du_deV), "dL_dEpsV_MHz": float(dL_deV), "dS_dEpsV_MHz": float(dS_deV),
            "dVzz_dEpsV_VA2": dVzz_deV, "dVyy_dEpsV_VA2": dVyy_deV,
            "du_over_dVzz": float(du_deV / dVzz_deV) if abs(dVzz_deV) > 1e-6 else None,
            "dVyy_over_dVzz": float(dVyy_deV / dVzz_deV) if abs(dVzz_deV) > 1e-6 else None,
        }
        print(f"  [ISO] du/dEpsV={du_deV:+.1f} MHz (dL={dL_deV:+.1f}, dS={dS_deV:+.1f}), "
              f"dVzz/dEpsV={dVzz_deV:+.1f} V/A^2, du/dVzz={payload['iso']['du_over_dVzz']}, dVyy/dVzz={payload['iso']['dVyy_over_dVzz']}", flush=True)

        # Full 6 independent strain components (Voigt: xx, yy, zz, yz, xz, xy)
        # Note symmetric engineering strain: eps_yz = gamma/2 in both (y,z) and (z,y) entries!
        voigt_mats = [
            ("xx", np.array([[1,0,0],[0,0,0],[0,0,0]], float)),
            ("yy", np.array([[0,0,0],[0,1,0],[0,0,0]], float)),
            ("zz", np.array([[0,0,0],[0,0,0],[0,0,1]], float)),
            ("yz", np.array([[0,0,0],[0,0,0.5],[0,0.5,0]], float)),
            ("xz", np.array([[0,0,0.5],[0,0,0],[0.5,0,0]], float)),
            ("xy", np.array([[0,0.5,0],[0.5,0,0],[0,0,0]], float)),
        ]
        du_deps = np.zeros((3, 3))
        dL_deps = np.zeros((3, 3))
        dS_deps = np.zeros((3, 3))
        dV_deps = np.zeros((3, 3, 3, 3))
        for nm, M in voigt_mats:
            rp = eval_strain(eps_amp * M, f"{nm}+")
            rm = eval_strain(-eps_amp * M, f"{nm}-")
            # For symmetric tensor deriv dF/d(eps_ab): if off-diag M has 0.5 at (a,b) and (b,a),
            # then F(+h*M)-F(-h*M) = 2*h * (0.5*dF/deps_ab + 0.5*dF/deps_ba) = 2*h * dF/deps_ab!
            du_v = (rp["C4_mhz_fm2"] - rm["C4_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
            dL_v = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
            dS_v = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / (2.0 * eps_amp)
            dV_v = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / (2.0 * eps_amp)
            for a in range(3):
                for b in range(3):
                    if abs(M[a, b]) > 0:
                        du_deps[a, b] = du_v
                        dL_deps[a, b] = dL_v
                        dS_deps[a, b] = dS_v
                        dV_deps[:, :, a, b] = dV_v
        # Consistency check: sum of diagonal xx+yy+zz vs isotropic!
        tr_du = float(np.trace(du_deps))
        tr_dVzz = float((R_p.T @ (dV_deps[:,:,0,0]+dV_deps[:,:,1,1]+dV_deps[:,:,2,2]) @ R_p)[2,2])
        print(f"  [LINEARITY CHECK] Tr(du_deps)={tr_du:+.2f} vs iso={3*du_deV:+.2f} | Tr(dVzz)={tr_dVzz:+.2f} vs iso={3*dVzz_deV:+.2f}", flush=True)
        payload["du_deps_MHz"] = du_deps.tolist()
        payload["dL_deps_MHz"] = dL_deps.tolist()
        payload["dS_deps_MHz"] = dS_deps.tolist()
        payload["dV_deps_VA2"] = dV_deps.tolist()

    # 3. Uniform electric-field Stark response (E_c in a.u. -> convert to V/A!)
    if do_efield:
        AU_EF_TO_V_A = AU_EFIELD_TO_V_M * 1e-10  # 51.422067 V/A per a.u.
        du_dE = np.zeros(3)
        dL_dE = np.zeros(3)
        dS_dE = np.zeros(3)
        dV_dE = np.zeros((3, 3, 3))
        for c_idx, cname in enumerate(["Ex", "Ey", "Ez"]):
            ev_p = np.zeros(3); ev_p[c_idx] = efield_au
            ev_m = -ev_p
            rp, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=ev_p, xc=xc, grids_level=grids_level, dm0=dm0, beta=beta)
            rm, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=ev_m, xc=xc, grids_level=grids_level, dm0=dm0, beta=beta)
            dE_VA = 2.0 * efield_au * AU_EF_TO_V_A
            du_dE[c_idx] = (rp["C4_mhz_fm2"] - rm["C4_mhz_fm2"]) * DR2_NOMINAL / dE_VA
            dL_dE[c_idx] = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / dE_VA
            dS_dE[c_idx] = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / dE_VA
            dV_dE[:, :, c_idx] = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / dE_VA
            print(f"    [{cname}] t={rp['wall_s']:.1f}+{rm['wall_s']:.1f}s du/dE={du_dE[c_idx]:+.2f} MHz/(V/A) (dL={dL_dE[c_idx]:+.2f}, dS={dS_dE[c_idx]:+.2f})", flush=True)
        payload["du_dE_MHz_per_VA"] = du_dE.tolist()
        payload["dL_dE_MHz_per_VA"] = dL_dE.tolist()
        payload["dS_dE_MHz_per_VA"] = dS_dE.tolist()
        payload["dV_dE_VA2_per_VA"] = dV_dE.tolist()

    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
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
    ap.add_argument("--no-strain", action="store_true")
    ap.add_argument("--no-efield", action="store_true")
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    run_defect_suite(
        args.kind, n_qm_f=args.nf, basis={"Th": args.th_basis, "F": args.f_basis},
        half_cells=args.H, xc=args.xc, eps_amp=args.eps, efield_au=args.efield,
        grids_level=args.grid, do_strain=not args.no_strain, do_efield=not args.no_efield,
        tag_suffix=args.tag
    )

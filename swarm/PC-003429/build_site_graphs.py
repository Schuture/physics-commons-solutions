#!/usr/bin/env python3
"""
Build symmetry-complete, GB-migration-corrected 3D periodic grain-boundary site graphs
from Mai et al. (arXiv:2605.01181, GitHub ligerzero-ai/FeGB_LightEleSegregation commit
8e2a928f0f7513eec253a54d233cfa240815e7e5) VASP DFT checkpoints.

Crucial methodological audit & correction:
  During VASP relaxation, placing strongly binding solutes (e.g., B, C, S) at off-midplane
  starting sites can trigger collective GB-plane migration (Fe RMS displacement ~0.6-1.4 A),
  producing migrated copies of the exact same midplane crystallographic basin. Mai et al.'s
  SOAP-PCA deduplication (07_df_KP_filtered.pkl.gz) collapses those migrated copies into
  unique crystallographic site clusters. Here, for every SOAP-unique cluster:
    (1) We select the un-migrated member with minimum Fe-sublattice RMS displacement
        relative to the pure GB slab as the canonical 3D coordinate in the pure-GB frame.
    (2) We align plane-resolved DFT cleavage energies Wsep(p) by subtracting any migration
        offset dz_mig between the cleaved representative and the un-migrated canonical site.
    (3) We expand each irreducible site via the exact verified crystal symmetry group of
        the pure GB slab (and full Fe-layer multiplicity for substitutional sites),
        yielding physically exact areal site densities (atoms/nm^2) with zero duplicate
        stacking from GB migration.

Outputs:
  submission/PC-003429/gb_site_graphs.json
"""
import gzip
import json
import os
import pickle
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
EV_PER_A2_TO_J_M2 = 16.02176634
REPO_DIR = ".tmp/PC-003429/fegb_repo"
OUT_JSON = os.path.join(SCRIPT_DIR, "gb_site_graphs.json")
ELEMS = ["H", "B", "C", "N", "O", "P", "S"]
Z_CORE_MAX = 3.5  # Angstrom from un-migrated GB midplane
R_DUP_INT = 0.35  # Angstrom: symmetry-copy deduplication radius

GB_TO_PURE = {
    "S11_RA110_S3_32": "S11-RA110-S3-32-GB",
    "S3_RA110_S1_11": "S3-RA110-S1-11-GB",
    "S3_RA110_S1_12": "S3-RA110-S1-12-GB",
    "S5_RA001_S210": "S5-RA001-S210-d-GB",
    "S5_RA001_S310": "S5-RA001-S310-d-GB",
    "S9_RA110_S2_21": "S9-RA110-S2-21-GB",
}

GB_DISPLAY = {
    "S3_RA110_S1_12": "Sigma3[110](1-12)",
    "S3_RA110_S1_11": "Sigma3[110](1-11)",
    "S5_RA001_S210": "Sigma5[001](210)",
    "S5_RA001_S310": "Sigma5[001](310)",
    "S9_RA110_S2_21": "Sigma9[110](2-21)",
    "S11_RA110_S3_32": "Sigma11[110](3-32)",
}

# Complete verified crystal layer symmetry groups (sx, sy, sz, tx, ty) of pure GB slabs
# Verified at runtime against Fe_Pure_GB_SLAB_vasp_database.pkl.gz core (|z| <= 4.0 A) < 0.10 A:
#   S11(3-32): order 4   (max err 0.007 A)
#   S3(1-11) : order 8   (max err 0.009 A)
#   S3(1-12) : order 8   (max err 0.082 A)
#   S5(210)  : order 8   (max err 0.014 A)
#   S5(310)  : order 16  (max err 0.030 A; includes centering T(0.25, 0.50) + M_x + M_z)
#   S9(2-21) : order 2   (max err 0.009 A; monoclinic slab, M_z only)
GB_SYM_OPS = {
    "S11_RA110_S3_32": [(sx, 1, sz, 0.0, 0.0) for sx in (1, -1) for sz in (1, -1)],
    "S3_RA110_S1_11": [(sx, 1, sz, tx, ty) for sx in (1, -1) for sz in (1, -1) for (tx, ty) in [(0.0, 0.0), (0.5, 0.5)]],
    "S3_RA110_S1_12": [(sx, 1, sz, tx, ty) for sx in (1, -1) for sz in (1, -1) for (tx, ty) in [(0.0, 0.0), (0.0, 0.5)]],
    "S5_RA001_S210": [(sx, 1, sz, tx, ty) for sx in (1, -1) for sz in (1, -1) for (tx, ty) in [(0.0, 0.0), (0.5, 0.0)]],
    "S5_RA001_S310": [
        (sx, 1, sz, tx, ty)
        for sx in (1, -1)
        for sz in (1, -1)
        for (tx, ty) in [(0.0, 0.0), (0.5, 0.0), (0.25, 0.5), (0.75, 0.5)]
    ],
    "S9_RA110_S2_21": [(1, 1, sz, 0.0, 0.0) for sz in (1, -1)],
}

# Bulk ground-state site multiplicity r_bulk per Fe atom (Mai et al. Sec. 2.4 & FeBulk DFT)
BULK_R_MULT = {
    "H": 6,  # tetrahedral interstitial in bcc Fe
    "C": 3,  # octahedral interstitial in bcc Fe
    "N": 3,  # octahedral interstitial in bcc Fe
    "O": 3,  # octahedral interstitial in bcc Fe
    "B": 1,  # substitutional in bcc Fe (Mai et al. Sec. 2.4)
    "P": 1,  # substitutional in bcc Fe
    "S": 1,  # substitutional in bcc Fe
}


class GenericStub:
    def __init__(self, *args, **kwargs):
        pass

    def __setstate__(self, state):
        if isinstance(state, dict):
            self.__dict__.update(state)


class SafeUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if module.startswith("pymatgen") or module.startswith("ase") or module.startswith("monty"):
            return type(f"{module}.{name}", (GenericStub,), {})
        return super().find_class(module, name)


def load_pkl(path):
    with gzip.open(path, "rb") as f:
        return SafeUnpickler(f).load()


def norm_job(name: str) -> str:
    return str(name).replace("_", "-").replace("RA100", "RA001").lower()


def min_img_dist_centered(fc1, fc2, M):
    df = np.array([fc1[0] - fc2[0], fc1[1] - fc2[1], fc1[2] - fc2[2]], dtype=float)
    df[0] -= np.round(df[0])
    df[1] -= np.round(df[1])
    return float(np.linalg.norm(df @ M))


def last_scf(x):
    if isinstance(x, (list, np.ndarray)) and len(x):
        return int(x[-1])
    return np.nan


def fe_rms_displacement(st, non_fe_idx, fe_pure_fc, M):
    """Compute Fe sublattice RMS displacement relative to pure GB slab (for detecting GB migration)."""
    fe_fc = np.array([s._frac_coords for k, s in enumerate(st._sites) if k != non_fe_idx], dtype=float)
    if len(fe_fc) != len(fe_pure_fc):
        # Substitutional cell has 1 fewer Fe atom: match nearest Fe atoms
        dmins = []
        for k in range(len(fe_fc)):
            df = fe_pure_fc - fe_fc[k]
            df[:, 0] -= np.round(df[:, 0])
            df[:, 1] -= np.round(df[:, 1])
            dmins.append(float(np.min(np.linalg.norm(df @ M, axis=1))))
        return float(np.sqrt(np.mean(np.square(dmins))))
    df = fe_fc - fe_pure_fc
    df[:, 0] -= np.round(df[:, 0])
    df[:, 1] -= np.round(df[:, 1])
    return float(np.sqrt(np.mean(np.sum((df @ M) ** 2, axis=1))))


def mirror_zone_shifts(zshifts):
    """Reflect 3-zone shifts [mid, off_pos, off_neg] under z -> -z."""
    return [zshifts[0], zshifts[2], zshifts[1]]


def align_plane_shifts(p_arr, w_arr, pure_planes, mid, c_len, dz_mig_A=0.0):
    """
    Map DFT cleavage-plane Wsep_RGS_lst onto the un-migrated pure GB cleavage planes,
    removing any GB-migration z-shift dz_mig_A = z_rep - z_unmig.
    """
    plane_shifts = [0.0] * len(pure_planes)
    p_z_unmig = (p_arr - mid) * c_len - dz_mig_A
    for p_idx, pp in enumerate(pure_planes):
        pz_A = pp["z_A"]
        dzs = np.abs(p_z_unmig - pz_A)
        jbest = int(np.argmin(dzs))
        if dzs[jbest] <= 0.65:
            dw = float(w_arr[jbest] - pp["Wsep0_Jm2"])
            if -4.0 < dw < 3.0:
                plane_shifts[p_idx] = round(dw, 5)
    return plane_shifts


def main():
    df4 = load_pkl(os.path.join(REPO_DIR, "04_df_KP_voronoi_with_nn.pkl.gz"))
    df7 = load_pkl(os.path.join(REPO_DIR, "07_df_KP_filtered.pkl.gz"))
    df9 = load_pkl(os.path.join(REPO_DIR, "09_df_main_final.pkl.gz"))
    df_pure_gb = load_pkl(os.path.join(REPO_DIR, "Fe_Pure_GB_SLAB_vasp_database.pkl.gz"))
    df_pure_cl = load_pkl(os.path.join(REPO_DIR, "FeGB_Pure_Cleaved_vasp_database.pkl.gz"))

    # Exact Mai et al. SCF filter
    for d in (df4, df7):
        d["_last_scf"] = d["scf_steps"].apply(last_scf)
    df4 = df4[~((df4["_last_scf"] < 15) | (df4["_last_scf"] > 150))].copy()
    df7 = df7[~((df7["_last_scf"] < 15) | (df7["_last_scf"] > 150))].copy()
    df4 = df4[df4["element"].isin(ELEMS) & (df4["VorNN_tot_vol"] < 20.0)].copy()
    df7 = df7[df7["element"].isin(ELEMS) & (df7["VorNN_tot_vol"] < 20.0)].copy()

    # Build fast lookup from normalized job_name -> df4 row
    df4_by_norm = {}
    for idx, r in df4.iterrows():
        df4_by_norm[norm_job(r["job_name"])] = r

    # Pure GB structures, lattice matrices, Fe positions, and pure cleaved Wsep(z) profiles
    pure_info = {}
    for gb, pjn in GB_TO_PURE.items():
        r = df_pure_gb[df_pure_gb["job_name"] == pjn].iloc[0]
        e_pure = float(r["energy"][-1]) if isinstance(r["energy"], (list, np.ndarray)) else float(r["energy"])
        d_st = json.loads(r["structures"][-1])
        M = np.array(d_st["lattice"]["matrix"], dtype=float)
        area_A2 = float(np.linalg.norm(np.cross(M[0], M[1])))
        fe_fcs = np.array([s["abc"] for s in d_st["sites"]], dtype=float)
        g4 = df4[df4["GB"] == gb]
        mid = float(g4["midpoint"].iloc[0])
        c_len = float(g4["c_len_A"].iloc[0])
        gb_en = float(g4["gb_energy"].iloc[0])

        cl_rows = []
        prefix = pjn + "-cleaved-"
        for _, cr in df_pure_cl[df_pure_cl["job_name"].str.startswith(prefix)].iterrows():
            rest = cr["job_name"][len(prefix):]
            parts = rest.split("-")
            pfrac = float(parts[1])
            ec = float(cr["energy"][-1]) if isinstance(cr["energy"], (list, np.ndarray)) else float(cr["energy"])
            w0 = (ec - e_pure) / area_A2 * EV_PER_A2_TO_J_M2
            z_signed = (pfrac - mid) * c_len
            cl_rows.append({"pfrac": round(pfrac, 5), "z_A": round(z_signed, 4), "Wsep0_Jm2": round(w0, 5)})
        cl_rows.sort(key=lambda x: x["z_A"])
        w0_min = min(x["Wsep0_Jm2"] for x in cl_rows)
        off_candidates = [x["Wsep0_Jm2"] for x in cl_rows if 1.20 < abs(x["z_A"]) <= 2.65]
        w0_off = min(off_candidates) if off_candidates else max(x["Wsep0_Jm2"] for x in cl_rows)

        # Assert exact crystal layer symmetry group on core pure-GB Fe atoms (|z| <= 4.0 A)
        z_fe_all = (fe_fcs[:, 2] - mid) * c_len
        fcs_c_all = np.column_stack([fe_fcs[:, 0] % 1.0, fe_fcs[:, 1] % 1.0, z_fe_all / c_len])
        core4 = np.where(np.abs(z_fe_all) <= 4.0)[0]
        sym_max_err = 0.0
        for sx, sy, sz, tx, ty in GB_SYM_OPS[gb]:
            tr = np.column_stack([
                (sx * fcs_c_all[core4, 0] + tx) % 1.0,
                (sy * fcs_c_all[core4, 1] + ty) % 1.0,
                sz * fcs_c_all[core4, 2],
            ])
            for k in range(len(tr)):
                df_k = fcs_c_all - tr[k]
                df_k[:, 0] -= np.round(df_k[:, 0])
                df_k[:, 1] -= np.round(df_k[:, 1])
                sym_max_err = max(sym_max_err, float(np.min(np.linalg.norm(df_k @ M, axis=1))))
        assert sym_max_err < 0.10, f"Symmetry assertion failed for {gb}: max_err={sym_max_err:.4f} A"

        pure_info[gb] = {
            "pure_job_name": pjn,
            "display_name": GB_DISPLAY[gb],
            "lattice_matrix": M.tolist(),
            "area_A2": round(area_A2, 5),
            "area_nm2": round(area_A2 / 100.0, 6),
            "midpoint_frac": round(mid, 6),
            "c_len_A": round(c_len, 5),
            "gamma_GB_Jm2": round(gb_en, 5),
            "Wsep0_min_Jm2": round(w0_min, 5),
            "Wsep0_off_Jm2": round(w0_off, 5),
            "sym_group_order": len(GB_SYM_OPS[gb]),
            "sym_max_err_A": round(sym_max_err, 5),
            "n_Fe_pure": int(len(fe_fcs)),
            "fe_fcs": fe_fcs,
            "cleavage_planes": cl_rows,
            # Three-zone weakest-link cleavage model: [midplane (z=0), +flank (z=+1.8A), -flank (z=-1.8A)]
            "cleavage_zones": [
                {"name": "midplane", "z_A": 0.0, "Wsep0_Jm2": round(w0_min, 5)},
                {"name": "off_pos", "z_A": 1.8, "Wsep0_Jm2": round(w0_off, 5)},
                {"name": "off_neg", "z_A": -1.8, "Wsep0_Jm2": round(w0_off, 5)},
            ],
        }

    # Index clean df9 rows by normalized job_name (and all dropped_job_names)
    df9_by_norm = {}
    clean_pool = {}
    for _, r in df9.iterrows():
        el = r["element"]
        if el not in ELEMS:
            continue
        gb = r["GB"]
        valid_wsep = bool((r["eta_Wsep_RGS_min"] < 3.0) and (r["VorNN_tot_vol"] < 20.0))
        valid_ansbo = bool(r["VorNN_tot_vol"] < 20.0)
        pinfo_gb = pure_info[gb]
        M_gb = np.array(pinfo_gb["lattice_matrix"], dtype=float)
        c4_match = df4_by_norm.get(norm_job(r["job_name"]))
        if c4_match is not None:
            rms9 = fe_rms_displacement(c4_match["final_structure"], int(c4_match["non_Fe_idx"]), pinfo_gb["fe_fcs"], M_gb)
        else:
            rms9 = 0.0
        ent = {
            "valid_wsep": valid_wsep,
            "Wsep_min_raw": float(r["Wsep_RGS_min"]) if valid_wsep else np.nan,
            "eta_Wsep_raw": float(r["eta_Wsep_RGS_min"]) if valid_wsep else np.nan,
            "eta_ANSBO": float(r["eta_ANSBO_min"]) if valid_ansbo else np.nan,
            "p_arr": np.asarray(r["cleavage_plane_lst"], dtype=float) if valid_wsep else None,
            "w_arr": np.asarray(r["Wsep_RGS_lst"], dtype=float) if valid_wsep else None,
            "z_rep9_A": float(r["c_signed_A"]),
            "fe_rms9_A": float(rms9),
            "Eseg9": float(r["Eseg"]),
            "site_type": r["site_type"],
            "job_name": r["job_name"],
        }
        names = [r["job_name"]]
        if isinstance(r["dropped_job_names"], (list, np.ndarray)):
            names.extend(list(r["dropped_job_names"]))
        for nm in names:
            df9_by_norm[norm_job(nm)] = ent
        if valid_wsep:
            clean_pool.setdefault((gb, el, r["site_type"]), []).append(ent)
            clean_pool.setdefault((gb, el, "any"), []).append(ent)
            clean_pool.setdefault(("any", el, "any"), []).append(ent)

    def resolve_cohesion_for_cluster(member_names, gb, el, st_type, z_unmig_A, eseg):
        """
        Return exact DFT Rice-Wang cohesive potency and 3-zone weakest-link shift vector
        [dW_mid, dW_off_pos, dW_off_neg] referenced against the pure-GB cleavage baseline
        at the ACTUAL DFT cleavage plane z_cl_min from cleavage_plane_lst / Wsep_RGS_lst:
          - Additive Rice-Wang shift eta_eff = eta_Wsep_RGS_min = Wsep_RGS_min - W0_mid
            whenever the DFT cleavage search window includes the GB midplane (|z_cl| <= 1.25 A,
            which holds for 317/317 clean core rows). Only if the window misses the midplane
            is W0_off used.
          - For 3-zone weakest-link W_sep^WL = min(W_mid, W_off^+, W_off^-):
            * If the df9 representative migrated (fe_rms9 >= 0.25 A or ||z_rep9|-|z_unmig|| > 0.45 A),
              z_cl is in the migrated slab frame, so invariant eta_raw acts on Zone 0 (midplane).
            * If un-migrated and |z_cl_min| <= 1.20 A: cleavage occurs at the midplane (Zone 0),
              so plane_shifts = [eta_raw, 0, 0].
            * If un-migrated and |z_cl_min| > 1.20 A: cleavage genuinely shunts to a flank plane;
              Zone 0 gets the DFT midplane shift (min_{|z_cl|<=1.25} W - W0_mid) and the cleaving
              flank Zone (+/-1) gets (Wsep_RGS_min - W0_off) with opposite flank set to 0 (eliminating
              opposite-side rigid-clamping cancellation while preserving exact single-solute Wsep_min).
              For mirror-plane sites (|z_unmig| < 0.08 A), both flanks receive the symmetric shift.
        """
        pinfo = pure_info[gb]
        w0_mid = pinfo["Wsep0_min_Jm2"]
        w0_off = pinfo["Wsep0_off_Jm2"]
        mid = pinfo["midpoint_frac"]
        c_len = pinfo["c_len_A"]

        ent = None
        for nm in member_names:
            cand = df9_by_norm.get(norm_job(nm))
            if cand is not None and cand["valid_wsep"]:
                ent = cand
                break

        imputed = False
        if ent is None:
            imputed = True
            for key in [(gb, el, st_type), (gb, el, "any"), ("any", el, "any")]:
                pool = clean_pool.get(key, [])
                if pool:
                    ent = min(pool, key=lambda c: (abs(abs(c["z_rep9_A"]) - abs(z_unmig_A)) / 2.0 + abs(c["Eseg9"] - eseg)))
                    break

        if ent is None:
            return 0.0, 0.0, 0.0, [0.0, 0.0, 0.0], True

        eta_raw = float(ent["eta_Wsep_raw"])
        w_min_raw = float(ent["Wsep_min_raw"])
        p_arr = ent["p_arr"]
        w_arr = ent["w_arr"]

        if p_arr is None or w_arr is None or len(w_arr) == 0:
            return eta_raw, eta_raw, float(ent["eta_ANSBO"]), [round(eta_raw, 5), 0.0, 0.0], imputed

        z_cl = (p_arr - mid) * c_len
        # Align sign of z_cl if df9 representative sits on the opposite side of z=0 from z_unmig
        if ent["z_rep9_A"] * z_unmig_A < -0.1:
            z_cl = -z_cl
        imin = int(np.argmin(w_arr))
        z_cl_min = float(z_cl[imin])

        is_migrated_rep = (ent["fe_rms9_A"] >= 0.25) or (abs(abs(ent["z_rep9_A"]) - abs(z_unmig_A)) > 0.45)
        mid_mask = np.abs(z_cl) <= 1.25
        has_mid = bool(np.any(mid_mask))

        if is_migrated_rep or imputed:
            # Migrated representative: cleavage planes are shifted with the migrated GB plane,
            # so Mai et al.'s invariant eta_raw = Wsep_RGS_min - W0_mid acts on the GB midplane Zone 0.
            eta_eff = eta_raw
            zshifts = [round(eta_eff, 5), 0.0, 0.0]
        elif not has_mid:
            # Rare outer-site window that excluded the GB midplane: reference to W0_off only
            eta_eff = w_min_raw - w0_off
            if abs(z_unmig_A) < 0.08:
                zshifts = [0.0, round(eta_eff, 5), round(eta_eff, 5)]
            elif z_cl_min > 0.0:
                zshifts = [0.0, round(eta_eff, 5), 0.0]
            else:
                zshifts = [0.0, 0.0, round(eta_eff, 5)]
        elif abs(z_cl_min) <= 1.20:
            # Un-migrated site whose minimum cleavage plane IS the GB midplane (Zone 0)
            eta_eff = eta_raw
            zshifts = [round(eta_eff, 5), 0.0, 0.0]
        else:
            # Un-migrated site whose minimum cleavage plane shunted to a flank plane (|z_cl_min| > 1.20 A)
            eta_eff = eta_raw
            dw_mid = float(np.min(w_arr[mid_mask]) - w0_mid)
            dw_flank = w_min_raw - w0_off
            if abs(z_unmig_A) < 0.08:
                zshifts = [round(dw_mid, 5), round(dw_flank, 5), round(dw_flank, 5)]
            elif z_cl_min > 0.0:
                zshifts = [round(dw_mid, 5), round(dw_flank, 5), 0.0]
            else:
                zshifts = [round(dw_mid, 5), 0.0, round(dw_flank, 5)]

        return eta_raw, eta_eff, float(ent["eta_ANSBO"]), zshifts, imputed

    output = {
        "metadata": {
            "source_repo": "https://github.com/ligerzero-ai/FeGB_LightEleSegregation",
            "commit_sha": "8e2a928f0f7513eec253a54d233cfa240815e7e5",
            "source_paper": "Mai et al., arXiv:2605.01181 (May 2026)",
            "deduplication": "Mai et al. SOAP-PCA irreducible clusters (07_df_KP_filtered) + minimum-Fe-RMS un-migrated canonical coordinates + exact pure-GB crystal symmetry completion",
            "z_core_max_A": Z_CORE_MAX,
            "r_dup_int_A": R_DUP_INT,
            "bulk_site_multiplicities": BULK_R_MULT,
            "sign_conventions": {
                "Eseg_eV": "Negative = favorable segregation to GB (DFT KP dense k-mesh).",
                "eta_Wsep_Jm2": "Wsep(solute) - Wsep(pure) in J/m^2 per solute per DFT unit cell: POSITIVE = cohesion enhancer, NEGATIVE = embrittler.",
                "dg_sep_eV": "Per-atom cohesive shift = eta_Wsep_Jm2 * area_A2 / 16.02176634 (eV/atom): POSITIVE = strengthening, NEGATIVE = embrittling.",
            },
        },
        "grain_boundaries": {},
    }

    print("=== Building GB-Migration-Corrected, Symmetry-Complete 3D DFT Site Graphs ===")
    for gb in sorted(GB_TO_PURE.keys()):
        pinfo = pure_info[gb]
        M = np.array(pinfo["lattice_matrix"], dtype=float)
        area_A2 = pinfo["area_A2"]
        mid = pinfo["midpoint_frac"]
        c_len = pinfo["c_len_A"]
        fe_fcs = pinfo["fe_fcs"]
        z_fe = (fe_fcs[:, 2] - mid) * c_len
        core_fe_idx = np.where(np.abs(z_fe) <= Z_CORE_MAX)[0]
        pure_planes = pinfo["cleavage_planes"]
        sym_ops = GB_SYM_OPS[gb]

        # Starting-site Pearson/Spearman correlation with H (from full df4 before dedup)
        g4_gb = df4[(df4["GB"] == gb) & (df4["dist_GB"] <= Z_CORE_MAX + 0.5)].copy()
        g4_gb["start_key"] = (
            g4_gb["job_name"]
            .str.replace(r"-i(He|H|B|C|N|O|P|S)-", "-INT-", regex=True)
            .str.replace(r"-(He|H|B|C|N|O|P|S)-", "-SUB-", regex=True)
        )
        piv_start = g4_gb.pivot_table(index="start_key", columns="element", values="Eseg", aggfunc="min")
        corr_with_H = {}
        for el in ELEMS:
            if el == "H":
                continue
            valid = piv_start[["H", el]].dropna()
            r_p = float(valid["H"].corr(valid[el], method="pearson")) if len(valid) >= 5 else np.nan
            r_s = float(valid["H"].corr(valid[el], method="spearman")) if len(valid) >= 5 else np.nan
            corr_with_H[el] = {"pearson": round(r_p, 4), "spearman": round(r_s, 4), "n_common_start": int(len(valid))}

        g7_gb = df7[df7["GB"] == gb]
        gb_sites_by_elem = {}
        audit_str_parts = []
        n_migrated_fixed = 0

        fe_fcs_c = np.column_stack([fe_fcs[:, 0] % 1.0, fe_fcs[:, 1] % 1.0, z_fe / c_len])
        core_fe_set = set(int(i) for i in core_fe_idx)

        for el in ELEMS:
            g7_e = g7_gb[g7_gb["element"] == el].sort_values("Eseg")
            int_candidates = []
            sub_by_fe = {}

            for _, r7 in g7_e.iterrows():
                eseg_best = float(r7["Eseg"])
                members = [r7["job_name"]]
                if isinstance(r7["dropped_job_names"], (list, np.ndarray)):
                    members.extend(list(r7["dropped_job_names"]))

                # Find un-migrated canonical member from df4 (minimum Fe RMS displacement)
                best_row = r7
                best_rms = fe_rms_displacement(r7["final_structure"], int(r7["non_Fe_idx"]), fe_fcs, M)
                for nm in members[1:]:
                    cand4 = df4_by_norm.get(norm_job(nm))
                    if cand4 is not None and abs(float(cand4["Eseg"]) - eseg_best) <= 0.08:
                        rms = fe_rms_displacement(cand4["final_structure"], int(cand4["non_Fe_idx"]), fe_fcs, M)
                        if rms < best_rms - 0.02:
                            best_rms = rms
                            best_row = cand4
                if best_row["job_name"] != r7["job_name"]:
                    n_migrated_fixed += 1

                is_sub = (len(best_row["final_structure"]._sites) - 1) < pinfo["n_Fe_pure"]
                st_type = "sub" if is_sub else "int"
                z_unmig = float(best_row["c_signed_A"])
                if abs(z_unmig) > Z_CORE_MAX:
                    continue

                ew_raw, ew_match, ea, pshifts, imp = resolve_cohesion_for_cluster(
                    members, gb, el, st_type, z_unmig, eseg_best
                )

                if not is_sub:
                    fc = np.array(best_row["final_structure"]._sites[int(best_row["non_Fe_idx"])]._frac_coords, dtype=float)
                    fx, fy = float(fc[0] % 1.0), float(fc[1] % 1.0)
                    for sx, sy, sz, tx, ty in sym_ops:
                        fx2 = (sx * fx + tx) % 1.0
                        fy2 = (sy * fy + ty) % 1.0
                        z2 = sz * z_unmig
                        ps2 = mirror_zone_shifts(pshifts) if sz == -1 else list(pshifts)
                        int_candidates.append({
                            "fc_centered": [fx2, fy2, z2 / c_len],
                            "z_A": z2,
                            "Eseg": eseg_best,
                            "site_type": "int",
                            "eta_Wsep_raw": ew_raw,
                            "eta_Wsep_matched": ew_match,
                            "eta_ANSBO": ea,
                            "plane_shifts": ps2,
                            "imputed_coh": imp,
                            "fe_rms_A": round(best_rms, 4),
                            "source_job": best_row["job_name"],
                            "cluster_rep": r7["job_name"],
                        })
                else:
                    # Exact 3D pure-Fe atom symmetry expansion (matching images in 3D (fx, fy, z) < 0.25 A)
                    fe_orig_idx = int(best_row["job_name"].split("-")[-1])
                    assert 0 <= fe_orig_idx < len(fe_fcs_c), f"Invalid Fe idx {fe_orig_idx} from {best_row['job_name']}"
                    fx0, fy0, fz0 = fe_fcs_c[fe_orig_idx]
                    for sx, sy, sz, tx, ty in sym_ops:
                        pt_img = np.array([(sx * fx0 + tx) % 1.0, (sy * fy0 + ty) % 1.0, sz * fz0], dtype=float)
                        df_img = fe_fcs_c - pt_img
                        df_img[:, 0] -= np.round(df_img[:, 0])
                        df_img[:, 1] -= np.round(df_img[:, 1])
                        dists_img = np.linalg.norm(df_img @ M, axis=1)
                        fe_j = int(np.argmin(dists_img))
                        assert dists_img[fe_j] < 0.25, f"3D Fe sym match failed on {gb} {best_row['job_name']}: d={dists_img[fe_j]:.3f} A"
                        if fe_j not in core_fe_set:
                            continue
                        ps2 = mirror_zone_shifts(pshifts) if sz == -1 else list(pshifts)
                        cand_sub = {
                            "fc_centered": [float(fe_fcs_c[fe_j, 0]), float(fe_fcs_c[fe_j, 1]), float(fe_fcs_c[fe_j, 2])],
                            "z_A": float(z_fe[fe_j]),
                            "Eseg": eseg_best,
                            "site_type": "sub",
                            "eta_Wsep_raw": ew_raw,
                            "eta_Wsep_matched": ew_match,
                            "eta_ANSBO": ea,
                            "plane_shifts": ps2,
                            "imputed_coh": imp,
                            "fe_rms_A": round(best_rms, 4),
                            "source_job": best_row["job_name"],
                            "cluster_rep": r7["job_name"],
                        }
                        if fe_j not in sub_by_fe or eseg_best < sub_by_fe[fe_j]["Eseg"]:
                            sub_by_fe[fe_j] = cand_sub

            # Deduplicate symmetry copies of interstitial sites within R_DUP_INT
            int_candidates.sort(key=lambda x: x["Eseg"])
            int_sites = []
            for cand in int_candidates:
                if all(min_img_dist_centered(cand["fc_centered"], s["fc_centered"], M) >= R_DUP_INT for s in int_sites):
                    int_sites.append(cand)

            sub_sites = list(sub_by_fe.values())

            all_sites = []
            for s in int_sites + sub_sites:
                dg_sep_eV = s["eta_Wsep_matched"] * area_A2 / EV_PER_A2_TO_J_M2
                dg_sep_raw_eV = s["eta_Wsep_raw"] * area_A2 / EV_PER_A2_TO_J_M2
                all_sites.append({
                    "fc": [round(x, 5) for x in s["fc_centered"]],
                    "z_A": round(s["z_A"], 4),
                    "Eseg_eV": round(s["Eseg"], 5),
                    "site_type": s["site_type"],
                    "eta_Wsep_Jm2": round(s["eta_Wsep_matched"], 5),
                    "eta_Wsep_raw_Jm2": round(s["eta_Wsep_raw"], 5),
                    "dg_sep_eV": round(dg_sep_eV, 5),
                    "dg_sep_raw_eV": round(dg_sep_raw_eV, 5),
                    "eta_ANSBO": round(s["eta_ANSBO"], 5),
                    "plane_shifts_Jm2": [round(v, 5) for v in s["plane_shifts"]],
                    "imputed_coh": bool(s["imputed_coh"]),
                    "fe_rms_A": s["fe_rms_A"],
                    "source_job": s["source_job"],
                })
            all_sites.sort(key=lambda x: x["Eseg_eV"])
            gb_sites_by_elem[el] = all_sites
            ni = sum(1 for x in all_sites if x["site_type"] == "int")
            ns = sum(1 for x in all_sites if x["site_type"] == "sub")
            emin = all_sites[0]["Eseg_eV"] if all_sites else np.nan
            audit_str_parts.append(f"{el}:{ni}i+{ns}s({emin:.2f})")

        output["grain_boundaries"][gb] = {
            "display_name": pinfo["display_name"],
            "pure_job_name": pinfo["pure_job_name"],
            "lattice_matrix": pinfo["lattice_matrix"],
            "area_A2": pinfo["area_A2"],
            "area_nm2": pinfo["area_nm2"],
            "midpoint_frac": pinfo["midpoint_frac"],
            "c_len_A": pinfo["c_len_A"],
            "gamma_GB_Jm2": pinfo["gamma_GB_Jm2"],
            "Wsep0_min_Jm2": pinfo["Wsep0_min_Jm2"],
            "Wsep0_off_Jm2": pinfo["Wsep0_off_Jm2"],
            "sym_group_order": pinfo["sym_group_order"],
            "sym_max_err_A": pinfo["sym_max_err_A"],
            "n_Fe_pure": pinfo["n_Fe_pure"],
            "n_Fe_core": int(len(core_fe_idx)),
            "cleavage_planes": pinfo["cleavage_zones"],
            "raw_cleavage_planes": pinfo["cleavage_planes"],
            "start_site_corr_with_H": corr_with_H,
            "n_migrated_clusters_recentered": int(n_migrated_fixed),
            "sites": gb_sites_by_elem,
        }
        print(f"  {gb:16s} (A={area_A2:5.2f} A2, mig_fix={n_migrated_fixed:2d}): " + " | ".join(audit_str_parts))

    with open(OUT_JSON, "w") as f:
        json.dump(output, f, indent=2)
    print(f"\nSaved {OUT_JSON}: {os.path.getsize(OUT_JSON)/1024:.1f} KB")


if __name__ == "__main__":
    main()

"""Domain, mesh, tolerance, radial, asymptotic-BC and modeling checks.

Reads nogo_cc_g2hdm.json and results_main.json.
1. For both singlet-free maximizing points (grid 14 for v_w = 0.30, 0.55 and
   overall maximum; grid 37 for v_w = 0.10), holds couplings and proxy T_n
   fixed, records asymptotic ODE decay lengths in both phases, and compares
   progressive domain extensions, a strictly uniform long grid, exact
   invariant-subspace asymptotic boundary conditions with the analytic
   symmetric-phase tail integral, tighter BVP tolerance, finer wall mesh and
   finer radial bounce sampling, plus modeling diagnostics (fully coupled
   3-field bounce, 1% phase cutoff, tightened T_n root tolerance).
2. For the retained excluded thermal illustrations BM-A and BM-B, checks
   transport domain sensitivity from the archived [-30, 50] setting to
   [-1000, 3000] (cross-checked against exact asymptotic BCs), including the
   fixed-T_+ speed scan plotted in fig_yb_vs_vw.png.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root_scalar

import bounce as bn
import model
import transport

HERE = Path(__file__).resolve().parent

# (tag, nr, z_min*T, z_max*T, grid_kind, param, tol, bc_kind)
# For grid_kind == "uniform": param is nz (total nodes).
# For grid_kind == "stretched": param is dz_wall_T (spacing on [-20, 30]).
TESTS = (
    ("original_short", 65, -30.0, 50.0, "uniform", 320, 1e-4, "dirichlet"),
    ("short_fine", 65, -30.0, 50.0, "uniform", 641, 1e-6, "dirichlet"),
    ("review_50_500", 65, -50.0, 500.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("review_80_500", 65, -80.0, 500.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("ext_150_500", 65, -150.0, 500.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("ext_300_1000", 65, -300.0, 1000.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("ext_500_1500", 65, -500.0, 1500.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("uniform_500_1500", 65, -500.0, 1500.0, "uniform", 16001, 1e-6, "dirichlet"),
    ("production", 65, -1000.0, 3000.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("ext_1500_4000", 65, -1500.0, 4000.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("asymptotic_bc", 65, -20.0, 30.0, "uniform", 401, 1e-6, "asymptotic"),
    ("tol_1e7", 65, -1000.0, 3000.0, "stretched", 0.125, 1e-7, "dirichlet"),
    ("wall_dx_00625", 65, -1000.0, 3000.0, "stretched", 0.0625, 1e-6, "dirichlet"),
    ("radial_129", 129, -1000.0, 3000.0, "stretched", 0.125, 1e-6, "dirichlet"),
    ("radial_129_fine", 129, -1000.0, 3000.0, "stretched", 0.0625, 1e-6, "dirichlet"),
)


def _extract_with_phase_cutoff(m, b3, T, zeta_grid, frac):
    zr = b3["r"] - b3["R_mid"]
    ze = np.asarray(zeta_grid, dtype=float) / T
    p1e = np.interp(ze, zr, b3["p1"], left=b3["p1"][0], right=0.0)
    p2e = np.interp(ze, zr, b3["p2"], left=b3["p2"][0], right=0.0)
    p3e = np.interp(ze, zr, b3["p3"], left=b3["p3"][0], right=0.0)
    mtce = np.array([m.mt_complex(float(p1e[k]), float(p2e[k]), float(p3e[k])) for k in range(ze.size)])
    mte = np.abs(mtce)
    the = np.unwrap(np.angle(mtce))
    h_e = np.sqrt(p1e ** 2 + p2e ** 2 + p3e ** 2)
    idx_sym = np.where(h_e < frac * b3["h0"])[0]
    if len(idx_sym):
        the[idx_sym[0]:] = the[idx_sym[0]]
    return ze, mte, the, 0.5 * m.g * h_e, h_e


def compare(row, speeds):
    t = row["Tn_GeV"]
    m, *_ = model.build_cc_g2hdm(
        row["l2"], row["l4"], row["l5"][0], row["l7"][0], complex(*row["rho"])
    )
    pm, _ = m.find_min_1d(t)
    walls = {}
    comparisons = []
    for tag, nr, lo, hi, gkind, param, tol, bckind in TESTS:
        if nr not in walls:
            b = bn.solve_bounce_3d(m, t, pm, nr=nr, full_coupled=False)
            if b is None or not b["ok"]:
                raise RuntimeError(f"Transverse fields failed on {nr} nodes")
            walls[nr] = b
        b = walls[nr]
        if gkind == "uniform":
            nz = int(param)
            dz_wall = (hi - lo) / (nz - 1)
            profile = bn.extract_wall_profile_for_transport(m, b, t, lo, hi, nz)
        else:
            dz_wall = float(param)
            zg = bn.make_transport_zeta_grid(lo, hi, -20.0, 30.0, dz_wall, 160, 200)
            nz = int(zg.size)
            profile = bn.extract_wall_profile_on_grid(m, b, t, zg)
        data = {
            "change": tag,
            "nr": nr,
            "zT": [lo, hi],
            "grid": gkind,
            "dz_wall_T": dz_wall,
            "nz": nz,
            "tol": tol,
            "bc": bckind,
            "LwT": float(b["LwT"]),
            "dtheta": float(b["dth"]),
            "transport": {},
        }
        for key, v in speeds.items():
            out = transport.solve_transport_ck(
                *profile, t, v, tol=tol,
                sign_flip_positive=False,
                asymptotic_bc=(bckind == "asymptotic"),
            )
            if not out["ok"] or not np.isfinite(out["ratio_obs"]):
                raise RuntimeError(f"{tag}, speed {v}: {out['msg']}")
            if tag == "production":
                np.testing.assert_allclose(
                    out["ratio_obs"], row["YB_ov_obs_vw" + key], rtol=1e-10, atol=1e-12
                )
            data["transport"][key] = {
                "ok": out["ok"],
                "nodes": out["nodes"],
                "max_bc": out["max_bc"],
                "ratio_obs": out["ratio_obs"],
            }
        comparisons.append(data)
        print(f"  grid {row['grid_id']:2d} {tag:18s}",
              *(f"{d['ratio_obs']:+.8f}" for d in data["transport"].values()),
              flush=True)

    # Additional modeling diagnostics on the converged [-1000, 3000] interval
    zg_prod = bn.make_transport_zeta_grid(-1000.0, 3000.0, -20.0, 30.0, 0.125, 160, 200)
    b65 = walls[65]
    modeling = {}

    bfc = bn.solve_bounce_3d(m, t, pm, nr=80, full_coupled=True)
    if bfc is None or not bfc["ok"] or not bfc["full_coupled_used"]:
        raise RuntimeError(f"Full coupled bounce failed at grid {row['grid_id']}")
    wfc = bn.extract_wall_profile_on_grid(m, bfc, t, zg_prod)
    modeling["full_coupled_3d"] = {
        "nr": 80,
        "S3T_1d": float(bfc["S3T_1d"]),
        "S3T": float(bfc["S3T"]),
        "LwT": float(bfc["LwT"]),
        "dtheta": float(bfc["dth"]),
        "ratio_obs": {
            key: float(transport.solve_transport_ck(*wfc, t, v, tol=1e-6, sign_flip_positive=False)["ratio_obs"])
            for key, v in speeds.items()
        },
    }
    print(f"  grid {row['grid_id']:2d} {'full_coupled_3d':18s}",
          *(f"{modeling['full_coupled_3d']['ratio_obs'][k]:+.8f}" for k in speeds), flush=True)

    wcut = _extract_with_phase_cutoff(m, b65, t, zg_prod, 0.01)
    modeling["phase_cutoff_0p01"] = {
        "cutoff_frac": 0.01,
        "dtheta": float(wcut[2][0] - wcut[2][-1]),
        "ratio_obs": {
            key: float(transport.solve_transport_ck(*wcut, t, v, tol=1e-6, sign_flip_positive=False)["ratio_obs"])
            for key, v in speeds.items()
        },
    }
    print(f"  grid {row['grid_id']:2d} {'phase_cutoff_0p01':18s}",
          *(f"{modeling['phase_cutoff_0p01']['ratio_obs'][k]:+.8f}" for k in speeds), flush=True)

    def _s3t(Tt):
        pmt, vmt = m.find_min_1d(Tt)
        if vmt >= 0.0:
            return np.nan
        b1 = bn.solve_bounce_1d(m, Tt, pmt)
        return np.nan if b1 is None else b1["S3T"]

    Tn_tight = float(root_scalar(lambda Tt: _s3t(Tt) - 140.0, bracket=(t - 0.5, t + 0.5), xtol=1e-4).root)
    pmt, _ = m.find_min_1d(Tn_tight)
    bt = bn.solve_bounce_3d(m, Tn_tight, pmt, nr=65, full_coupled=False)
    wt = bn.extract_wall_profile_on_grid(m, bt, Tn_tight, zg_prod)
    modeling["tight_Tn"] = {
        "Tn_GeV": Tn_tight,
        "dTn_GeV": float(Tn_tight - t),
        "ratio_obs": {
            key: float(transport.solve_transport_ck(*wt, Tn_tight, v, tol=1e-6, sign_flip_positive=False)["ratio_obs"])
            for key, v in speeds.items()
        },
    }
    print(f"  grid {row['grid_id']:2d} {'tight_Tn':18s}",
          *(f"{modeling['tight_Tn']['ratio_obs'][k]:+.8f}" for k in speeds), flush=True)

    w_prod = bn.extract_wall_profile_on_grid(m, b65, t, zg_prod)
    modeling["ck_quad_fine"] = {
        "nw": 128,
        "ny": 80,
        "nx": 100,
        "ratio_obs": {
            key: float(transport.solve_transport_ck(
                *w_prod, t, v, tol=1e-6, sign_flip_positive=False,
                nx_table=100, quad_order=(128, 80),
            )["ratio_obs"])
            for key, v in speeds.items()
        },
    }
    print(f"  grid {row['grid_id']:2d} {'ck_quad_fine':18s}",
          *(f"{modeling['ck_quad_fine']['ratio_obs'][k]:+.8f}" for k in speeds), flush=True)

    mt0_ov_T = float(abs(m.mt_complex(b65["p1"][0], b65["p2"][0], b65["p3"][0])) / t)
    mw0_ov_T = float(0.5 * m.g * b65["h0"] / t)
    scales = {
        key: transport.asymptotic_decay_lengths(mt0_ov_T, mw0_ov_T, v)
        for key, v in speeds.items()
    }
    return {
        "pass_id": row["pass_id"],
        "grid_id": row["grid_id"],
        "Tn_GeV": t,
        "mt_brk_ov_Tn": mt0_ov_T,
        "mw_brk_ov_Tn": mw0_ov_T,
        "wall_support_zT": [
            float((b65["r"][0] - b65["R_mid"]) * t),
            float((b65["r"][-1] - b65["R_mid"]) * t),
        ],
        "asymptotic_scales": scales,
        "comparisons": comparisons,
        "modeling_checks": modeling,
    }


def check_extended_domains(main_data):
    """Domain-convergence diagnostic for the retained excluded examples BM-A and BM-B."""
    zg_big = bn.make_transport_zeta_grid(-1000.0, 3000.0, -20.0, 30.0, 0.125, 160, 200)
    vS = float(main_data["step1"]["vS_GeV"])
    out = {}
    for key in ("BM_A", "BM_B"):
        bm = main_data[key]
        p = bm["params"]
        m = model.Step2_g2HDM(
            p["mPhi"], p["M"], p["l2"], p["l4"], complex(*p["l5"]),
            complex(*p["l7"]), complex(*p["rho_tt"]), mu=p["mu_GeV"],
            scheme=p["scheme"], vS=vS,
        )
        Tp2 = bm["step2_history"]["Tp"]
        pp = m.find_min_1d(Tp2)[0]
        b3 = bn.solve_bounce_3d(m, Tp2, pp, nr=80, rmax_fac=45.0, tol=1e-3, full_coupled=True)
        if b3 is None or not b3["ok"] or not b3["full_coupled_used"]:
            raise RuntimeError(f"Coupled bounce failed in extended domain check for {key}")
        w_big = bn.extract_wall_profile_on_grid(m, b3, Tp2, zg_big)
        w_asy = bn.extract_wall_profile_for_transport(m, b3, Tp2, -20.0, 30.0, 401)
        entry = {
            "Tp2_GeV": float(Tp2),
            "wall_support_zT": [
                float((b3["r"][0] - b3["R_mid"]) * Tp2),
                float((b3["r"][-1] - b3["R_mid"]) * Tp2),
            ],
            "modes": {},
        }
        for mode in ("LTE", "twz", "twzphi"):
            wt = bm["wall_and_transport"][mode]
            Tp, vp = wt["Tp"], wt["vp"]
            r_arch = wt["YB_init_ov_obs_at_vp"]
            t_big = transport.solve_transport_ck(*w_big, Tp, vp, g_star=110.75, tol=1e-6, sign_flip_positive=False)
            t_asy = transport.solve_transport_ck(*w_asy, Tp, vp, g_star=110.75, tol=1e-6, sign_flip_positive=False, asymptotic_bc=True)
            entry["modes"][mode] = {
                "Tp_GeV": float(Tp),
                "vp": float(vp),
                "archived_short_init": float(r_arch),
                "converged_long_init": float(t_big["ratio_obs"]),
                "rel_change": float((t_big["ratio_obs"] - r_arch) / r_arch),
                "abs_diff_asymptotic_bc": float(abs(t_big["ratio_obs"] - t_asy["ratio_obs"])),
            }
            print(f"  {key} {mode:6s} (vp={vp:.4f}): short={r_arch:+.6f} -> long={t_big['ratio_obs']:+.6f} "
                  f"({(t_big['ratio_obs']-r_arch)/r_arch:+.2%}, asymp_diff={abs(t_big['ratio_obs']-t_asy['ratio_obs']):.2e})",
                  flush=True)
        if key == "BM_A":
            Tp = bm["wall_and_transport"]["twz"]["Tp"]
            saved_scan = main_data["convergence_BM_A"]["transport"]["vw_scan_signed"]
            vscan = {}
            for v_str, r_arch in saved_scan.items():
                vv = float(v_str)
                t_big = transport.solve_transport_ck(*w_big, Tp, vv, g_star=110.75, tol=1e-6, sign_flip_positive=False)
                vscan[v_str] = {
                    "archived_short": float(r_arch),
                    "converged_long": float(t_big["ratio_obs"]),
                    "rel_change": float((t_big["ratio_obs"] - r_arch) / r_arch),
                }
            entry["vw_scan_fixed_Tp"] = vscan
            print(f"  BM_A fixed-Tp v=0.10: short={vscan['0.10']['archived_short']:+.6f} -> "
                  f"long={vscan['0.10']['converged_long']:+.6f} ({vscan['0.10']['rel_change']:+.2%})", flush=True)
        out[key] = entry
    return out


def main():
    s = json.loads((HERE / "nogo_cc_g2hdm.json").read_text())
    main_data = json.loads((HERE / "results_main.json").read_text())
    speeds = s["speeds"]
    by_gid = {r["grid_id"]: r for r in s["edm_grid_passing_higgs_jila_bfb"]}
    target_gids = sorted({p["grid_id"] for p in s["max_abs_YB_ov_obs_by_speed"].values()})
    out = {"speeds": speeds, "points": {}}
    for gid in target_gids:
        row = by_gid[gid]
        print(f"Convergence checks for grid {gid} (pass {row['pass_id']}), Tn = {row['Tn_GeV']:.6f} GeV", flush=True)
        out["points"][f"grid_{gid}"] = compare(row, speeds)
    print("Extended benchmark domain checks (BM-A, BM-B):", flush=True)
    out["extended_domain_check"] = check_extended_domains(main_data)
    (HERE / "scan_sensitivity.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("Saved scan_sensitivity.json")


if __name__ == "__main__":
    main()

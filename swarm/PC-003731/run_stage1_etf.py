"""Stage 1 driver:
  1. Nuclear matter properties for 7 Skyrme functionals (+ BSk21 check).
  2. Fast exact bulk phase coexistence (Keller et al. 2024 PRL 132, 232701).
  3. BSk24 ETF benchmark vs Pearson, Chamel & Potekhin (2020) Table 1 (arXiv:2001.03876),
     including StrD vs cosWS profile check and W0 sensitivity check.
  4. Full 6-geometry variational 2nd-order ETF scan (sphere, rod, slab, tube, bubble, uniform)
     in cold charge-neutral beta equilibrium for all 7 functionals.
"""

import json, os, sys, time
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import (
    get_forces, nuclear_matter_properties, skyrme_bulk_thermo,
    electron_thermo, beta_eq_uniform, M_N, M_P, M_E, HBARC, SkyrmeForce
)
from etf_pasta import GEOMS, optimize_etf_geom, eval_etf_cell

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(DATA_DIR, exist_ok=True)


def fast_bulk_coexistence(f: SkyrmeForce):
    """Exact Keller et al. (2024) bulk phase coexistence in beta equilibrium,
    accelerated with vectorized grid search + brentq polishing (<0.3 s/force).
    """
    dm = M_N - M_P
    # Pre-scan PNM mu_n(nn) for fast bracketing
    nn_grid = np.linspace(1e-4, 0.22, 400)
    _, mun_pnm, mup_pnm, P_pnm = skyrme_bulk_thermo(f, nn_grid, np.zeros_like(nn_grid))

    def pnm_at_mun(mun):
        idx = np.searchsorted(mun_pnm, mun)
        lo = nn_grid[max(0, idx - 2)]
        hi = nn_grid[min(len(nn_grid) - 1, idx + 2)]
        nn = brentq(lambda x: float(skyrme_bulk_thermo(f, x, 0.0)[1]) - mun, lo, hi, xtol=1e-12)
        _, _, mup, P = skyrme_bulk_thermo(f, nn, 0.0)
        return nn, float(mup), float(P)

    # Scan neutron-drip coexistence to find proton-drip onset (mup1 == mup2)
    def ndrip_at_mun(mun):
        nn1, mup1, P1 = pnm_at_mun(mun)
        # Vectorized high-density grid search for mu_n(n2, x2)=mun, P2=P1
        x2_g = np.linspace(0.05, 0.48, 87)
        n2_g = np.linspace(max(nn1 + 0.02, 0.05), 0.22, 170)
        X2, N2 = np.meshgrid(x2_g, n2_g, indexing="ij")
        _, mun2, mup2, P2 = skyrme_bulk_thermo(f, (1 - X2) * N2, X2 * N2)
        # For each x2, find crossing of mun2 == mun on high-density side (dmup/dn > 0)
        best = None
        res_P = []
        for ix, x2 in enumerate(x2_g):
            col = mun2[ix] - mun
            # Look from top down for crossing where col goes + -> - (stable high-density branch)
            s = np.where((col[:-1] <= 0) & (col[1:] >= 0))[0]
            if len(s) == 0:
                res_P.append(np.nan)
                continue
            j = s[-1]
            n2 = brentq(lambda n: float(skyrme_bulk_thermo(f, (1 - x2) * n, x2 * n)[1]) - mun,
                        n2_g[j], n2_g[j + 1], xtol=1e-11)
            P2v = float(skyrme_bulk_thermo(f, (1 - x2) * n2, x2 * n2)[3])
            res_P.append(P2v - P1)
        res_P = np.array(res_P)
        for ix in range(len(x2_g) - 1, 0, -1):
            if np.isfinite(res_P[ix]) and np.isfinite(res_P[ix - 1]) and res_P[ix] * res_P[ix - 1] <= 0:
                def fP(x2):
                    col_n = n2_g
                    _, m2c, _, _ = skyrme_bulk_thermo(f, (1 - x2) * col_n, x2 * col_n)
                    s = np.where((m2c[:-1] - mun <= 0) & (m2c[1:] - mun >= 0))[0]
                    if len(s) == 0:
                        return np.nan
                    j = s[-1]
                    n2 = brentq(lambda n: float(skyrme_bulk_thermo(f, (1 - x2) * n, x2 * n)[1]) - mun,
                                col_n[j], col_n[j + 1], xtol=1e-12)
                    return float(skyrme_bulk_thermo(f, (1 - x2) * n2, x2 * n2)[3]) - P1
                x2 = brentq(fP, x2_g[ix - 1], x2_g[ix], xtol=1e-10)
                _, m2c, _, _ = skyrme_bulk_thermo(f, (1 - x2) * n2_g, x2 * n2_g)
                j = np.where((m2c[:-1] - mun <= 0) & (m2c[1:] - mun >= 0))[0][-1]
                n2 = brentq(lambda n: float(skyrme_bulk_thermo(f, (1 - x2) * n, x2 * n)[1]) - mun,
                            n2_g[j], n2_g[j + 1], xtol=1e-12)
                nn2, np2 = (1 - x2) * n2, x2 * n2
                _, _, mup2v, _ = skyrme_bulk_thermo(f, nn2, np2)
                mue = mun - float(mup2v) + dm
                if mue <= M_E:
                    return None
                ne = ((mue**2 - M_E**2) ** 1.5) / (3.0 * np.pi**2 * HBARC**3)
                u = ne / np2
                n_bar = (1 - u) * nn1 + u * n2
                return dict(mun=mun, nn1=nn1, nn2=nn2, np2=np2, mup1=mup1, mup2=float(mup2v),
                            dmup=mup1 - float(mup2v), P=P1, u=u, n_bar=n_bar, ne=ne,
                            P_tot=P1 + float(electron_thermo(ne)[1]))
        return None

    # Directly scan fixed-mu_n Maxwell coexistence (handles BOTH neutron drip & proton drip cleanly!)
    def maxwell_at_mun(mun):
        nps = np.linspace(0.0, 0.06, 151)
        nns = np.linspace(0.015, 0.20, 186)
        NP, NN = np.meshgrid(nps, nns, indexing="ij")
        _, MU_N, MU_P, PR = skyrme_bulk_thermo(f, NN, NP)
        diff = MU_N - mun
        mup_c = np.full(len(nps), np.nan)
        P_c = np.full(len(nps), np.nan)
        nn_c = np.full(len(nps), np.nan)
        for i in range(len(nps)):
            s = np.where((diff[i, :-1] <= 0) & (diff[i, 1:] >= 0))[0]
            if len(s) == 0:
                continue
            j = s[-1]
            nn_v = brentq(lambda x: float(skyrme_bulk_thermo(f, x, nps[i])[1]) - mun,
                          nns[j], nns[j + 1], xtol=1e-10)
            _, _, mp_v, p_v = skyrme_bulk_thermo(f, nn_v, nps[i])
            nn_c[i], mup_c[i], P_c[i] = nn_v, float(mp_v), float(p_v)
        ok = np.isfinite(mup_c)
        nps, mup_c, P_c, nn_c = nps[ok], mup_c[ok], P_c[ok], nn_c[ok]
        if len(nps) < 15:
            return None
        dmu = np.diff(mup_c)
        imax = next((i + 1 for i in range(len(dmu) - 1) if dmu[i] > 0 and dmu[i + 1] <= 0), None)
        if imax is None:
            return None
        imin = next((i + 1 for i in range(imax, len(dmu) - 1) if dmu[i] < 0 and dmu[i + 1] >= 0), None)
        if imin is None:
            return None
        # Check neutron drip first: P(np2) == P(0) with mup(np2) < mup(0)
        P0 = P_c[0]
        mup0 = mup_c[0]
        idx_p2 = np.where((P_c[imin:-1] <= P0) & (P_c[imin + 1:] >= P0))[0]
        if len(idx_p2) > 0:
            j2 = imin + idx_p2[0]
            t = (P0 - P_c[j2]) / (P_c[j2 + 1] - P_c[j2])
            np2 = nps[j2] + t * (nps[j2 + 1] - nps[j2])
            nn2 = nn_c[j2] + t * (nn_c[j2 + 1] - nn_c[j2])
            mup2 = mup_c[j2] + t * (mup_c[j2 + 1] - mup_c[j2])
            if mup0 >= mup2:
                mue = mun - mup2 + dm
                if mue > M_E:
                    ne = ((mue**2 - M_E**2) ** 1.5) / (3.0 * np.pi**2 * HBARC**3)
                    u = ne / np2
                    if 0.0 <= u <= 1.0:
                        return dict(regime="nd", mun=float(mun), mup1=float(mup0), mup2=float(mup2),
                                    P=float(P0), P_tot=float(P0 + electron_thermo(ne)[1]),
                                    nn1=float(nn_c[0]), np1=0.0, nn2=float(nn2), np2=float(np2),
                                    ne=float(ne), u=float(u), n_bar=float((1 - u) * nn_c[0] + u * (nn2 + np2)))
        # Otherwise proton drip: equal mup AND equal P with np1 > 0
        lo_mu = max(mup_c[imin], mup0) + 1e-6
        hi_mu = min(mup_c[imax], mup_c[-1]) - 1e-6
        if lo_mu >= hi_mu:
            return None

        def branch_eval(mu_star, i_a, i_b):
            seg = mup_c[i_a:i_b + 1]
            idx = np.where((seg[:-1] <= mu_star) & (seg[1:] >= mu_star))[0]
            if len(idx) == 0:
                return None
            j = i_a + idx[0]
            t = (mu_star - mup_c[j]) / (mup_c[j + 1] - mup_c[j])
            return (nn_c[j] + t * (nn_c[j + 1] - nn_c[j]),
                    nps[j] + t * (nps[j + 1] - nps[j]),
                    P_c[j] + t * (P_c[j + 1] - P_c[j]))

        def dP_fn(ms):
            b1 = branch_eval(ms, 0, imax)
            b2 = branch_eval(ms, imin, len(nps) - 1)
            return np.nan if (b1 is None or b2 is None) else (b2[2] - b1[2])

        ms_g = np.linspace(lo_mu, hi_mu, 40)
        dPs = np.array([dP_fn(m) for m in ms_g])
        for k in range(len(ms_g) - 1):
            if np.isfinite(dPs[k]) and np.isfinite(dPs[k + 1]) and dPs[k] * dPs[k + 1] <= 0:
                mu_star = brentq(dP_fn, ms_g[k], ms_g[k + 1], xtol=1e-8)
                b1 = branch_eval(mu_star, 0, imax)
                b2 = branch_eval(mu_star, imin, len(nps) - 1)
                mue = mun - mu_star + dm
                if mue <= M_E:
                    return None
                ne = ((mue**2 - M_E**2) ** 1.5) / (3.0 * np.pi**2 * HBARC**3)
                u = (ne - b1[1]) / (b2[1] - b1[1])
                if 0.0 <= u <= 1.0:
                    return dict(regime="pd", mun=float(mun), mup1=float(mu_star), mup2=float(mu_star),
                                P=float(b1[2]), P_tot=float(b1[2] + electron_thermo(ne)[1]),
                                nn1=float(b1[0]), np1=float(b1[1]), nn2=float(b2[0]), np2=float(b2[1]),
                                ne=float(ne), u=float(u), n_bar=float((1 - u) * (b1[0] + b1[1]) + u * (b2[0] + b2[1])))
        return None

    m_grid = np.linspace(6.0, 18.0, 61)
    pd_list = []
    for m in m_grid:
        r = maxwell_at_mun(m)
        if r is not None and r["regime"] == "pd":
            pd_list.append(r)

    if not pd_list:
        return dict(force=f.name, has_bulk_pd=False)

    # Refine start and end by bisection
    lo_m, hi_m = pd_list[0]["mun"] - 0.2, pd_list[0]["mun"]
    pd_start = pd_list[0]
    for _ in range(10):
        mid = 0.5 * (lo_m + hi_m)
        r = maxwell_at_mun(mid)
        if r is not None and r["regime"] == "pd":
            pd_start = r; hi_m = mid
        else:
            lo_m = mid
    lo_m, hi_m = pd_list[-1]["mun"], pd_list[-1]["mun"] + 0.2
    pd_end = pd_list[-1]
    for _ in range(10):
        mid = 0.5 * (lo_m + hi_m)
        r = maxwell_at_mun(mid)
        if r is not None and r["regime"] == "pd":
            pd_end = r; lo_m = mid
        else:
            hi_m = mid

    # Keller+2024 analytical parameter nu fitted right at proton-drip onset (small np in [0.001, 0.012])
    nn0 = pd_start["nn1"]
    B_p0 = f.hb2_2mp + 0.25 * f.t1 * (1 + 0.5 * f.x1) * nn0 + 0.25 * f.c2_plus * nn0
    if f.t4 != 0.0:
        B_p0 += 0.25 * f.t4 * nn0**(f.beta + 1.0) * (1 + 0.5 * f.x4)
    if f.t5 != 0.0:
        B_p0 += 0.25 * f.t5 * nn0**(f.gamma + 1.0) * (1 + 0.5 * f.x5)
    A = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0) * B_p0
    nps_f = np.linspace(0.001, max(0.012, min(0.025, 0.8 * pd_start["np2"])), 8)
    P0_nn = float(skyrme_bulk_thermo(f, nn0, 0.0)[3])
    dPs_f = []
    for np_ in nps_f:
        nn_ = brentq(lambda x: float(skyrme_bulk_thermo(f, x, np_)[1]) - pd_start["mun"], 0.015, 0.22, xtol=1e-11)
        dPs_f.append(float(skyrme_bulk_thermo(f, nn_, np_)[3]) - P0_nn)
    y_f = np.array(dPs_f) - (2.0 / 3.0) * A * nps_f**(5.0 / 3.0)
    X = np.column_stack([0.5 * nps_f**2, 2.0 * nps_f**3])
    B, C = np.linalg.lstsq(X, y_f, rcond=None)[0]
    nu_pd = float(-(3.0**0.75) * B / (8.0 * A**0.75 * C**0.25)) if (C > 0 and B < 0) else None

    return dict(
        force=f.name, has_bulk_pd=True,
        n_pd_start=float(pd_start["n_bar"]),
        n_pd_end=float(pd_end["n_bar"]),
        P_pd_start=float(pd_start["P_tot"]),
        P_pd_end=float(pd_end["P_tot"]),
        mun_pd_start=float(pd_start["mun"]),
        mun_pd_end=float(pd_end["mun"]),
        np1_max=float(pd_end["np1"]),
        u_pd_start=float(pd_start["u"]),
        u_cc=float(pd_end["u"]),
        nu_at_pd=nu_pd,
    )


def strip_arrays(d):
    """Keep compact scalar/summary fields + parameter vector for JSON serialization."""
    keep = {}
    for k, v in d.items():
        if isinstance(v, np.ndarray):
            continue
        keep[k] = v
    return keep


def main():
    t_start = time.time()
    forces = get_forces()
    run_names = ["RATP", "BSk26", "SkMs", "SLy4", "BSk24", "NRAPR", "SV-sym34"]
    out_path = os.path.join(DATA_DIR, "stage1_etf.json")
    if os.path.exists(out_path):
        with open(out_path) as fp:
            out = json.load(fp)
    else:
        out = {"nm_props": {}, "bulk_coex": {}, "bsk24_benchmark": [], "etf_scans": {}, "w0_sensitivity": []}

    def save_ckpt():
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)

    print("=== 1. Nuclear Matter Properties & Bulk Coexistence (Keller+2024) ===")
    for name in run_names + ["BSk21"]:
        if name in out["nm_props"] and name in out["bulk_coex"]:
            nm, bc = out["nm_props"][name], out["bulk_coex"][name]
            print(f"{name:9s} [cached] L={nm['L']:5.1f} J={nm['J']:5.2f} m*={nm['ms_star']:.3f} | "
                  f"bulk PD={bc['has_bulk_pd']}")
            continue
        f = forces[name]
        nm = nuclear_matter_properties(f)
        out["nm_props"][name] = nm
        bc = fast_bulk_coexistence(f)
        out["bulk_coex"][name] = bc
        if bc["has_bulk_pd"]:
            print(f"{name:9s} L={nm['L']:5.1f} J={nm['J']:5.2f} m*={nm['ms_star']:.3f} | "
                  f"bulk PD n=[{bc['n_pd_start']:.4f}, {bc['n_pd_end']:.4f}] "
                  f"P=[{bc['P_pd_start']:.4f}, {bc['P_pd_end']:.4f}] "
                  f"np1_max={bc['np1_max']:.5f} u=[{bc['u_pd_start']:.3f}, {bc['u_cc']:.3f}] nu={bc['nu_at_pd']}")
        else:
            print(f"{name:9s} NO BULK PD")
    save_ckpt()

    print("\n=== 2. BSk24 Benchmark vs Pearson, Chamel & Potekhin (2020) Table 1 ===")
    ref_2001 = {
        0.0500000: {"sphere": 7.05964, "rod": 7.05963, "slab": None},
        0.0600000: {"sphere": 7.56081, "rod": 7.55907, "slab": None},
        0.0650000: {"sphere": 7.79226, "rod": 7.79007, "slab": None},
        0.0709307: {"sphere": 8.05592, "rod": 8.05371, "slab": 8.05474},
        0.0732278: {"sphere": 8.15551, "rod": 8.15350, "slab": 8.15342},
        0.0762042: {"sphere": None,    "rod": 8.28107, "slab": 8.28022},
        0.0777000: {"sphere": None,    "rod": 8.34435, "slab": 8.34349},
    }
    f_b24 = forces["BSk24"]
    if not out["bsk24_benchmark"]:
        for nb, refs in ref_2001.items():
            row = {"n_bar": nb, "ref_2001": refs, "strd": {}, "cosws": {}}
            for kind in ("strd", "cosws"):
                for g in ("sphere", "rod", "slab"):
                    d = optimize_etf_geom(f_b24, g, nb, kind=kind, n_pts=80, final_n_pts=140)
                    row[kind][g] = dict(e=d["e"], de_u_keV=d["de_from_uniform"] * 1e3,
                                        R=d.get("R"), Z=d.get("Z"), Yp=d.get("Yp"),
                                        u=d.get("u_fill"), np_dil=d.get("np_dil"),
                                        gap=d.get("classical_drip_gap"))
            out["bsk24_benchmark"].append(row)
            print(f"n={nb:.5f} | strd s/c/p = {row['strd']['sphere']['e']:.5f}/{row['strd']['rod']['e']:.5f}/{row['strd']['slab']['e']:.5f} "
                  f"| ref = {refs['sphere']}/{refs['rod']}/{refs['slab']} "
                  f"| cosws s/c/p = {row['cosws']['sphere']['e']:.5f}/{row['cosws']['rod']['e']:.5f}/{row['cosws']['slab']['e']:.5f}")
        save_ckpt()
    else:
        print(f"  [cached {len(out['bsk24_benchmark'])} BSk24 benchmark rows]")

    print("\n=== 2b. BSk24 W0 Sensitivity Check at n=0.0732278 ===")
    if not out["w0_sensitivity"]:
        for W0_val in [0.0, 95.0, 109.622, 125.0]:
            f_w = SkyrmeForce(**{**f_b24.__dict__, "b4": 0.5 * W0_val, "b4p": 0.5 * W0_val})
            ds = optimize_etf_geom(f_w, "sphere", 0.0732278, kind="cosws", n_pts=80, final_n_pts=140)
            dc = optimize_etf_geom(f_w, "rod",    0.0732278, kind="cosws", n_pts=80, final_n_pts=140)
            dp = optimize_etf_geom(f_w, "slab",   0.0732278, kind="cosws", n_pts=80, final_n_pts=140)
            rec = dict(W0=W0_val, e_s=ds["e"], e_c=dc["e"], e_p=dp["e"],
                       gap_s=ds.get("classical_drip_gap"), gap_c=dc.get("classical_drip_gap"), gap_p=dp.get("classical_drip_gap"),
                       np_dil_p=dp.get("np_dil"))
            out["w0_sensitivity"].append(rec)
            print(f"W0={W0_val:7.3f}: e_s={ds['e']:.5f} e_c={dc['e']:.5f} e_p={dp['e']:.5f} | gap_p={dp.get('classical_drip_gap'):+.3f} np_dil_p={dp.get('np_dil'):.5f}")
        save_ckpt()

    print("\n=== 3. Full 6-Geometry Variational ETF Scan (7 Functionals) ===")
    # Tailored density range spanning sphere -> pasta -> uniform for each functional
    # (coarse step 0.004 at low n, fine step 0.002 around pasta & crust-core!)
    n_ranges = {
        "RATP":     np.array([0.050, 0.058, 0.064, 0.068, 0.072, 0.076, 0.080, 0.084, 0.088, 0.090, 0.092, 0.094, 0.096, 0.098, 0.100, 0.104]),
        "BSk26":    np.array([0.048, 0.056, 0.062, 0.066, 0.070, 0.074, 0.076, 0.078, 0.080, 0.082, 0.084, 0.086, 0.088, 0.090, 0.092, 0.096]),
        "SkMs":     np.array([0.046, 0.052, 0.058, 0.062, 0.066, 0.068, 0.070, 0.072, 0.074, 0.076, 0.078, 0.080, 0.082, 0.086]),
        "SLy4":     np.array([0.046, 0.052, 0.058, 0.062, 0.066, 0.068, 0.070, 0.072, 0.074, 0.076, 0.078, 0.080, 0.082, 0.086]),
        "BSk24":    np.array([0.046, 0.050, 0.054, 0.058, 0.062, 0.066, 0.070, 0.072, 0.074, 0.076, 0.078, 0.080, 0.082, 0.084, 0.086, 0.090]),
        "NRAPR":    np.array([0.044, 0.050, 0.054, 0.058, 0.062, 0.064, 0.066, 0.068, 0.070, 0.072, 0.074, 0.076, 0.080]),
        "SV-sym34": np.array([0.036, 0.042, 0.046, 0.050, 0.052, 0.054, 0.056, 0.058, 0.060, 0.062, 0.064, 0.068]),
    }

    for name in run_names:
        if name in out["etf_scans"] and len(out["etf_scans"][name]) == len(n_ranges[name]):
            print(f"\n--- {name} [cached {len(out['etf_scans'][name])} pts] ---")
            continue
        f = forces[name]
        t0 = time.time()
        rows = []
        prev = {g: None for g in GEOMS}
        print(f"\n--- {name} (L={out['nm_props'][name]['L']:.1f} MeV, m*={out['nm_props'][name]['ms_star']:.3f}) ---")
        for nb in n_ranges[name]:
            u_ref = beta_eq_uniform(f, float(nb))
            best_g, best_e = "uniform", u_ref["e"]
            gdict = {}
            for g in GEOMS:
                det = optimize_etf_geom(f, g, float(nb), init_params=prev[g],
                                        n_pts=60, final_n_pts=140, kind="cosws", include_so=True)
                if det.get("converged") and det.get("is_inhom") and det["e"] < u_ref["e"] + 0.03:
                    prev[g] = det["params"]
                gdict[g] = strip_arrays(det)
                if det.get("converged") and det.get("is_inhom") and det["e"] < best_e:
                    best_e = det["e"]
                    best_g = g
            # Print compact summary line
            w_d = gdict[best_g] if best_g != "uniform" else None
            if w_d:
                print(f"  n={nb:.3f} win={best_g:7s} de={w_d['de_from_uniform']*1e3:+7.2f}keV "
                      f"R={w_d['R']:5.2f} Yp={w_d['Yp']:.4f} u={w_d['u_fill']:.3f} "
                      f"np_dil={w_d['np_dil']:.5f} gap={w_d['classical_drip_gap']:+6.2f}MeV")
            else:
                print(f"  n={nb:.3f} win=uniform e={u_ref['e']:.5f} Yp={u_ref['Yp']:.4f} P={u_ref['P']:.4f}")
            rows.append({"n_bar": float(nb), "uniform": u_ref, "winner": best_g,
                         "e_winner": float(best_e), "geoms": gdict})
        out["etf_scans"][name] = rows
        save_ckpt()
        print(f"  [{name} done in {time.time() - t0:.1f}s]")

    save_ckpt()
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t_start:.1f}s")


if __name__ == "__main__":
    main()

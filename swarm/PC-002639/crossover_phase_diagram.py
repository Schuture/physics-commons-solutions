"""Produce PC-002639 finite-grain ramp tables for the revised wall law.

Numerical functions are re-exported here for comparison with the original
submission. Default ramp quadrature is split at the grain cap. Set n_grid
explicitly to test the posted uniform rule. No MD velocity fit is used in
the main calculation.
"""

import csv
from copy import copy
from dataclasses import replace
import json
import math

import numpy as np
from scipy.optimize import brentq

if __package__:
    from .wall_kinetics import HERE, DIGITIZED, GAMMA_REF, KB_EV, dw_velocity, wall_law
    from .ramp_solver import (
        COS_111,
        N_SITE_M2,
        NU0,
        Ramp,
        Fresh,
        dU_nuc_fresh,
        nuc_rate_m2s,
        solve_ramp_switching,
    )
    from .table_io import write_results
else:
    from wall_kinetics import HERE, DIGITIZED, GAMMA_REF, KB_EV, dw_velocity, wall_law
    from ramp_solver import (
        COS_111,
        N_SITE_M2,
        NU0,
        Ramp,
        Fresh,
        dU_nuc_fresh,
        nuc_rate_m2s,
        solve_ramp_switching,
    )
    from table_io import write_results

__all__ = [
    "dw_velocity",
    "wall_law",
    "Ramp",
    "Fresh",
    "solve_ramp_switching",
    "dU_nuc_fresh",
    "nuc_rate_m2s",
    "phase_tables",
    "frequency_sweep",
    "uncertainty",
]

OFFSETS = {
    "PRX6e_0p14": 0.14,
    "PRX5b_0p26": 0.26,
    "SCAN_0p80": 0.8,
    "PBE_2p20": 2.2,
    "PBEsol_3p50": 3.5,
}
DEFAULT_NUC = {"kg_sigma_meVA2": 18.8, "ls_m": 2.0e-12}


# ---------- Sine-Gordon step line energy check (Pbcn vs Pbca) ----------
def sine_gordon_kink_table():
    """
    Exact Bogomolny sine-Gordon kink energy per unit length for
      H = (kappa/2) * (y')^2 + V_P * sin^2(pi*y/p):
      gamma_i = (2 * p / pi) * sqrt(2 * kappa_i * V_P)
    where p is hop distance (b/2 for Pbcn two-hop, b for Pbca),
    V_P = E_barrier / (a*c) is Peierls potential per wall area,
    kappa_x = sigma_180 (or sigma_(100)), kappa_z = sigma_CDW.
    """
    ac_A2 = 5.266 * 5.077
    rows = []
    cases = [
        ("Pbcn_2hop_PRX_1wall", 5.047 / 2, 0.035 / ac_A2, 0.0188, 0.02434),
        ("Pbcn_2hop_PRX_2wall", 5.047 / 2, 0.0175 / ac_A2, 0.0188, 0.02434),
        ("Pbcn_1hop_PRX", 5.047, 0.125 / ac_A2, 0.0188, 0.02434),
        ("Pbca_crossing_Wu23", 5.047, 0.51 / ac_A2, 0.0184, 0.09175),
        ("Pbca_noncross_Wu23", 5.047, 1.04 / ac_A2, 0.0184, 0.09175),
        ("Pbca_noncross_Lee20", 5.047, 1.30 / ac_A2, 0.0184, 0.09175),
    ]
    for name, p_A, VP, kx, kz in cases:
        gx = (2.0 * p_A / math.pi) * math.sqrt(2.0 * kx * VP)  # eV / A
        gz = (2.0 * p_A / math.pi) * math.sqrt(2.0 * kz * VP)  # eV / A
        gbar = math.sqrt(gx * gz)
        rows.append(
            {
                "wall_case": name,
                "hop_A": round(p_A, 3),
                "VP_meVA2": round(VP * 1e3, 3),
                "gamma_x_meVA": round(gx * 1e3, 2),
                "gamma_z_meVA": round(gz * 1e3, 2),
                "gamma_bar_meVA": round(gbar * 1e3, 2),
                "ratio_to_PRX_7p53": round(gbar * 1e3 / (GAMMA_REF * 1.0e3), 2),
                "squared_gamma_ratio": round((gbar * 1e3 / (GAMMA_REF * 1.0e3)) ** 2, 1),
            }
        )
    return rows


def thickness_tables():
    """As in the posted thickness comparison, L=30 nm, 300 K and 1 kHz."""

    def kg(d, sig=18.8, ls_pm=2.0):
        return solve_ramp_switching(
            d, 30.0, 0.0, nuc_kwargs=dict(kg_sigma_meVA2=sig, ls_m=ls_pm * 1.0e-12)
        )["Ec_001"]

    def wet(d, phi):
        return solve_ramp_switching(d, 30.0, 0.0, nuc_mode="het_3D", nuc_kwargs=dict(phi_het=phi))[
            "Ec_001"
        ]

    target = 1.679
    phi = brentq(lambda x: wet(10.0, x) - target, 0.001, 0.05)
    sig_cal = brentq(lambda x: kg(10.0, x) - target, 5.0, 40.0)
    data = json.loads(DIGITIZED.read_text())
    exp = []
    for key in [
        "sd_lgd_d_HZO_this_work",
        "sd_lgd_d_La_HfO2_red_sq",
        "sd_lgd_d_HZO_YSZ_Si_orange",
        "sd_lgd_d_La_HZO_STO_green",
        "superlattice_hfo2_zro2_3uc",
    ]:
        exp.extend(data[key])

    def rmse(sig, ls):
        return math.sqrt(np.mean([(kg(d, sig, ls) / COS_111 - y) ** 2 for d, y in exp]))

    matrix = {}
    for key, sig in [("PBE", 18.8), ("SCAN", 22.5), ("PBEsol", 27.6), ("LDA", 32.1)]:
        matrix[key] = {"sigma_meVA2": sig, **{f"ls_{ls}pm": rmse(sig, ls) for ls in (0, 2, 5)}}
    cal = dict(
        phi_het_3D=phi,
        kg_um_sigma_cal_meVA2=sig_cal,
        kg_um_sigma_dft_pbe_meVA2=18.8,
        n_expt=len(exp),
        target_E001_d10=target,
        xc_ls_rmse_matrix=matrix,
        rmse_21_expt_pts_cal_ls2_MVcm=rmse(sig_cal, 2),
    )
    ds = [4.5, 5.0, 6.0, 7.0, 9.0, 10.0, 12.0, 15.0, 18.0, 20.0, 60.0]
    preds, audit = [], []
    for d in ds:
        e = kg(d)
        prx = solve_ramp_switching(d, 30.0, 1.0e8, dw_kwargs={"mode": "prx_mu2"})
        wc = solve_ramp_switching(d, 30.0, 1.0e8)
        preds.append(
            dict(
                d_nm=d,
                KG_UM_DFT18p8_ls2pm_Ec111=e / COS_111,
                KG_UM_DFT18p8_ls0pm_Ec111=kg(d, 18.8, 0.0) / COS_111,
                KG_UM_cal_Ec111=kg(d, sig_cal) / COS_111,
                het3D_Ec111=wet(d, phi) / COS_111,
                KAI_rho1e8_PRXmu2_Ec001=prx["Ec_001"],
                KAI_rho1e8_corrected_Ec001=wc["Ec_001"],
                KAI_rho1e8_corrected_Ec111=wc["Ec_111"],
            )
        )
        if d in (4.5, 10.0, 20.0, 60.0):
            saddles = Fresh(d).saddles(e)
            audit.append(
                dict(
                    d_nm=d,
                    Ec_001_MVcm=e,
                    Ec_111_MVcm=e / COS_111,
                    U_L_kBT=saddles["U_L_eV"] / (KB_EV * 300.0),
                    **saddles,
                )
            )
    return dict(calibration=cal, kg_saddle_audit=audit, thickness_predictions=preds)


def phase_tables():
    rows, fast = [], []
    for d in (5.0, 7.0, 10.0, 15.0, 20.0, 40.0, 60.0, 100.0):
        row = dict(d_nm=d)
        equal_fields = {}
        for key, off in OFFSETS.items():
            r = Ramp(d, 50.0, dw_kwargs={"ds_eVA2": off * 0.001})
            eq, rho = r.boundary()
            row[key] = rho
            equal_fields[key] = eq
        rn = Ramp(d, 50.0).solve(0.0)
        row.update(
            Ec_N_001_MVcm=rn["Ec_001"], Ec_N_111_MVcm=rn["Ec_111"], equal_fields_001=equal_fields
        )
        rows.append(row)
    for f in (1.0e3, 1.0e6, 1.0e7, 1.0e8, 1.0e9, 1.0e10):
        r = Ramp(10.0, 50.0, f_Hz=f)
        eq, rho = r.boundary()
        rn = r.solve(0.0)
        fast.append(
            dict(
                f_Hz=f,
                quarter_period_ns=0.25e9 / f,
                Ec_N_001=rn["Ec_001"],
                equal_field_001=eq,
                rho_c_m1=rho,
                spacing_c_nm=1.0e9 / rho,
            )
        )
    return dict(phase_boundary_d_vs_rho=rows, phase_boundary_pulsed_f=fast)


def frequency_sweep():
    rows = []
    for f in (1.0, 10.0, 1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7):
        row = dict(f_Hz=f)
        cases = [
            ("PRX_mu2", dict(mode="prx_mu2")),
            ("PRX6e", dict(ds_eVA2=0.00014)),
            ("PRX5b", dict(ds_eVA2=0.00026)),
            ("SCAN", dict(ds_eVA2=0.00080)),
            ("PBE", dict(ds_eVA2=0.00220)),
        ]
        for name, kw in cases:
            r = solve_ramp_switching(60.0, 50.0, 1.0e8, 300.0, f, dw_kwargs=kw)
            row[name + "_001"] = r["Ec_001"]
            row[name + "_G_001"] = r["Ec_G_001"]
            row[name + "_N_001"] = r["Ec_N_001"]
            row["fG_" + name] = r["f_G"]
            row["reg_" + name] = r["regime"]
        rows.append(row)
    return rows


def scaling(phi):
    """Log finite differences about 300 K, L=30 nm, relative to each named case."""
    rows = []
    configs = [
        ("NLS_KG_UM_d10", 10.0, 0.0, 1.0e3, {}, False),
        ("NLS_KG_UM_d60", 60.0, 0.0, 1.0e3, {}, False),
        ("NLS_het3D_d10", 10.0, 0.0, 1.0e3, {}, True),
        ("KAI_half_d10_r1e8", 10.0, 1.0e8, 1.0e6, {}, False),
        ("KAI_half_d60_r1e8", 60.0, 1.0e8, 1.0e2, {}, False),
        ("KAI_full_d60_SCAN", 60.0, 1.0e8, 1.0e3, dict(ds_eVA2=0.0008), False),
        ("KAI_PRXmu2_d60_r1e8", 60.0, 1.0e8, 1.0e3, dict(mode="prx_mu2"), False),
    ]
    for name, d, rho, f, dw, is_het in configs:

        def solver(d=d, f=f, T=300.0):
            return solve_ramp_switching(
                d,
                30.0,
                rho,
                T,
                f,
                dw_kwargs=dw,
                nuc_mode="het_3D" if is_het else "het_KG_UM",
                nuc_kwargs={"phi_het": phi} if is_het else DEFAULT_NUC,
            )

        def logE(**kw):
            return math.log(solver(**kw)["Ec_001"])

        r = solver()
        rows.append(
            dict(
                name=name,
                d_nm=d,
                rho_m1=rho,
                f_Hz=f,
                regime=r["regime"],
                Ec_001=r["Ec_001"],
                Ec_111=r["Ec_111"],
                alpha_d=-(logE(d=d * 1.1) - logE(d=d * 0.9)) / math.log(1.1 / 0.9),
                beta_f=(logE(f=1.5 * f) - logE(f=f / 1.5)) / (2.0 * math.log(1.5)),
                gamma_T_pct_per_100K=-(logE(T=320.0) - logE(T=280.0)) * 1.0e4 / 40.0,
            )
        )
    return rows


def quantiles(a):
    q = np.percentile(np.asarray(a), [5, 25, 50, 75, 95])
    return {
        f"{label}_{axis}_MVcm": float(x / c)
        for axis, c in [("001", 1.0), ("111", COS_111)]
        for label, x in zip(["p05", "p25", "median", "p75", "p95"], q)
    }


def uncertainty(n=400, seed=2026):
    """Original RNG, draw order and ranges. Pair wall-only and competing roots."""
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        ps = rng.uniform(0.50, 0.70)
        ds = 10.0 ** rng.uniform(math.log10(0.00014), math.log10(0.00350))
        gamma = rng.uniform(0.006, 0.009)
        m = rng.uniform(1.0, 3.0)
        ramp = Ramp(
            60.0,
            50.0,
            dw_kwargs=dict(Ps0=ps, ds_eVA2=ds, gamma300_eVA=gamma, m_Av=m),
            nuc_kwargs=dict(Ps0=ps),
        )
        r = ramp.solve(1.0e8)
        # Also use the posted 300-node mesh on exactly the same draws.
        grid = ramp.solve(1.0e8, 2.0, 300)

        # Keep the old discretization for these two paired controls.
        # Modifications apply to existing and newly created walls alike.
        def compare_grid(**params):
            alt = copy(ramp)
            alt.wall = replace(ramp.wall, **params)
            alt.expansion = alt.wall
            return alt.solve(1.0e8, 2.0, 300)["Ec_001"]

        # Historical control. No-penalty slope and capped 0.0306 eV
        # scaling with no lambda mapping.
        before = compare_grid(
            A=ramp.wall.B / 2.0, C=min(0.2, 0.0306 * ds / 0.00014), lambda_half=1.0
        )
        # Isolate only the decision about extrapolating C beyond the
        # nominal offset. Keep the new red calibration and mapping.
        scaled = compare_grid(C=min(0.2, ramp.wall.C * ds / 0.00014))
        rows.append(
            dict(
                index=i,
                Ps0_C_m2=ps,
                ds_meV_A2=ds * 1.0e3,
                gamma_meV_A=gamma * 1.0e3,
                m_Av=m,
                Ec_001=r["Ec_001"],
                Ec_G_001=r["Ec_G_001"],
                Ec_N_001=r["Ec_N_001"],
                f_G=r["f_G"],
                regime=r["regime"],
                Ec_001_grid300=grid["Ec_001"],
                posted_Ec_001_grid300=before,
                scaled_C_Ec_001_grid300=scaled,
            )
        )
    with (HERE / "uncertainty_samples.csv").open("w", newline="") as out:
        csv_out = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        csv_out.writeheader()
        csv_out.writerows(rows)

    def summary(key):
        return quantiles([r[key] for r in rows])

    counts = {
        k: sum(r["regime"] == k for r in rows) for k in sorted(set(r["regime"] for r in rows))
    }
    return dict(
        n_samples=n,
        seed=seed,
        **summary("Ec_001"),
        wall_only=summary("Ec_G_001"),
        grid300_combined=summary("Ec_001_grid300"),
        posted_grid300_combined=summary("posted_Ec_001_grid300"),
        scaled_C_grid300_combined=summary("scaled_C_Ec_001_grid300"),
        regime_counts=counts,
        note="Main quantiles are combined fields. Independent uniform Ps0 [0.50,0.70], "
        "log-uniform offset [0.14,3.50] meV/A^2, uniform gamma [6,9] meV/A and m_Av [1,3]. "
        "The scaled_C control uses min(0.20, C_red*offset/0.14) eV on the original mesh. "
        "Sample percentiles measure parameter sensitivity.",
    )


def limits():
    return {
        "rho_mob_0": solve_ramp_switching(10.0, 30.0, 0.0),
        "ds_0_merz": solve_ramp_switching(60.0, 50.0, 1.0e8, dw_kwargs=dict(ds_eVA2=0.0)),
        "pbca_walls_simple_nuc": solve_ramp_switching(
            60.0, 50.0, 1.0e8, dw_kwargs=dict(mode="pbca_cross")
        ),
        "pbca_locked": solve_ramp_switching(
            60.0,
            50.0,
            1.0e8,
            E_max_MVcm=4.0,
            dw_kwargs=dict(mode="pbca_cross"),
            nuc_expand_mode="pbca_cross",
        ),
    }


def convergence():
    # 10 nm mixed case, growth dominated and large-offset cases at 60 nm,
    # and a fast ramp that does not assume instantaneous saturation.
    mixed = Ramp(10.0, 100.0)
    fast = Ramp(10.0, 50.0, f_Hz=1.0e9)
    cases = [
        ("G_half", Ramp(60.0, 50.0), 1.0e8, 2.0),
        ("G_second_offset", Ramp(60.0, 50.0, dw_kwargs=dict(ds_eVA2=0.00026)), 1.0e8, 2.0),
        ("mixed_1kHz", mixed, mixed.boundary()[1], 3.0),
        ("fresh_1kHz", Ramp(60.0, 50.0), 0.0, 2.0),
        ("mixed_1GHz", fast, fast.boundary()[1], 3.0),
    ]
    table = {}
    for name, ramp, rho, emax in cases:
        rows = []
        for n in [300, 500, 2000, 8000, 32000, None]:
            r = ramp.solve(rho, emax, n)
            rows.append(
                dict(
                    n_grid=n,
                    method="uniform" if n else "split",
                    Ec_001=r["Ec_001"],
                    f_G=r["f_G"],
                    C_ratio=r["C_ratio"],
                )
            )
        table[name] = dict(E_max=emax, rho_m1=rho, rows=rows)
    return table


def main():
    thickness = thickness_tables()
    output = dict(
        protocol=dict(
            T_K=300.0,
            f_Hz=1.0e3,
            L_nm=50.0,
            E_ref_MVcm=5.0,
            E_max_MVcm=5.0,
            cos_111=COS_111,
            nsites_m2=N_SITE_M2,
            nu0_Hz=NU0,
            fresh=DEFAULT_NUC,
            lambda_half=0.5,
            lambda_full=1.0,
            m_Av=3.0,
            v0_m_s=1000.0,
            gamma_ref_meV_A=GAMMA_REF * 1.0e3,
            note="Thickness, saddle audit and finite differences use L=30 nm. "
            "Nonfinite entries are null. See solution for conventions.",
        ),
        sine_gordon_kink_table=sine_gordon_kink_table(),
        **thickness,
        **phase_tables(),
        scaling_fingerprints=scaling(thickness["calibration"]["phi_het_3D"]),
        kai_frequency_sweep=frequency_sweep(),
        limiting_cases=limits(),
        quadrature_convergence=convergence(),
        uncertainty_60nm_1kHz=uncertainty(),
    )
    write_results("results_crossover.json", output)
    print("60 nm, 1 kHz:", output["kai_frequency_sweep"][3])
    print("Parameter propagation:", output["uncertainty_60nm_1kHz"])
    print("Saved results_crossover.json and uncertainty_samples.csv")


if __name__ == "__main__":
    main()

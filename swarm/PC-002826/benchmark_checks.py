"""Worked transparent portions of two benchmark slices, without a detector fit.

The chosen starting scales define where we check the assumptions. They are
neither measured bounds nor estimates of a new trapping surface.
"""
import json
from pathlib import Path
import numpy as np

import chameleon_bounds as cb
import symmetron_bounds as sb

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def cast_convergence(solar, sym):
    """Test flat-response reweighting at fixed parameters on two radial meshes."""
    z1, z2 = solar["Z1"], solar["Z2"]
    ref = sym["reference_1meV_bm1e15"]
    near = sym["benchmarks"]["1meV"]["near_tach_cut"]
    rows = []
    for nr, nw in ((400,120), (400,240), (400,480), (400,960),
                   (None,120), (None,480), (None,960)):
        grid = cb.build_solar_grid(solar, N_r=nr)
        _, mg, _, ratio = cb.cast_recast_bound(grid, z1, z2, 100., cb.LAMBDA_DE, 2., N_w=nw)
        cal = cb.cast_calibration(grid,z1,z2)
        row = dict(N_r=len(grid["r"]), N_w=nw, Mg_n2_GeV=mg, signal_ratio=ratio,
                   reference_multiplier=cal["reference_multiplier"],
                   Mg_n2_unscaled_reference_diagnostic_GeV=mg*cal["reference_multiplier"]**.25)
        for label, source in [("ref",ref), ("near",near)]:
            d = sb.sym_cast_recast_bdv(grid, z1, z2, source["mu_eV"], source["beta_m"], N_w=nw)
            row["log10_D_"+label] = float(np.log10(d))
        rows.append(row)
    return rows


def checks(cham, sym):
    solar, _, _ = cb.load_data()
    c = cham["benchmarks"]["2.4meV"]["4.0"]
    s = sym["benchmarks"]["1meV"]["core_broken"]
    # Use a light weakly self-coupled example. In the SN core the local
    # symmetry is restored, so inverse Primakoff from a linear vertex is off.
    lam = 1.e-16
    mu = s["mu_eV"]
    phi_max = mu/np.sqrt(lam)       # eV
    start_c, start_s = 1.e9, 100.  # GeV, selected to test a transparent range
    g_c = 1./start_c
    g_s = 2.*(phi_max*1.e-9)/start_s**2  # upper envelope over the broken zone
    # Reference light-particle estimates from reverse Primakoff conversion.
    p_sun = cham["ceilings"]["Mg_tau_sun_GeV"]
    p_hb = cham["ceilings"]["Mg_tau_hb_GeV"]
    # Repeat the solar optical-depth check across the CAST energy mesh.
    omega = np.linspace(.2,10.,120)*1.e3
    p_cast2 = np.array([cb.primakoff_mfp_and_tau(solar, cb.M_PL_GEV, w) for w in omega])
    p_cast = np.sqrt(p_cast2.max())
    # 3 cos(theta) sin(theta) has magnitude <= 3/2. This uses the maximum
    # angular factor at each shell of the mid magnetic field.
    B = 1.5 * cb.b_solar_ev2(solar["rFrac"], "mid")
    rho = solar["rho"]
    rstar = s["rho_star_g_cm3"] * cb.G_CM3_TO_EV4
    delta_c = cb.M_PL_GEV*B**2/(2*start_c*c["beta_m"]*rho)
    delta_s = B**2/((start_s*1.e9)**2 * mu**2 * abs(1.-rho/rstar))
    # The bore is dilute and the magnetic source can dominate the gas term.
    # Check the largest coherence phase, using the perturbed mass in the bore.
    b_cast = 9.*cb.TESLA_TO_EV2
    rho_bore = 1.e-12*cb.G_CM3_TO_EV4
    rho_c_eff = rho_bore + b_cast**2 * (cb.M_PL_GEV/start_c)/(2.*c["beta_m"])
    _, mc2 = cb.chameleon_phi_m2(rho_c_eff, c["beta_m"], c["Lambda_eV"], c["n"])
    mc2 = max(mc2, (cb.HBARC_CM/(.55*2.15))**2)
    phase_c = mc2*(926./cb.HBARC_CM)/(4.*min(omega))
    bore_shift_s = b_cast**2/((start_s*1.e9)**2*mu**2*(1.-rho_bore/rstar))
    p_levels = {"sun":p_sun, "hb":p_hb, "cast":p_cast}
    linear_edges = {}
    for k, name in [("full","sun"), ("hb","hb"), ("cast","cast")]:
        d = 10.**s["log10_bg_"+k]
        linear_edges[name] = cb.M_PL_GEV*np.sqrt(2./(d*np.sqrt(lam)))
    cast_proxy = linear_edges.pop("cast")
    t_other = {}
    for name in ("sun","hb"):
        op = sym["opacities"][name]
        t_other[name] = (op["Mg_tauGamma1_GeV"]/start_s)**4 + s["pair_prod"][name]["tau_N"]
    t_other["cast"] = (s["pair_prod"]["sun"]["tau_N"] +
                       (sym["opacities"]["sun"]["Mg_tauGamma1_GeV"]/start_s)**4 *
                       max(omega)/sym["opacities"]["sun"]["E_phi_typ_eV"])
    # Quartic contact scattering as a scale check, ignoring final Bose factors.
    # A hypothetical massless thermal scalar distribution gives a reference
    # collision count, not an opacity on the ordinary medium.
    env = sym["meta"]["SN"]
    tr = env["R_cm"]/cb.HBARC_CM * env["T_eV"]
    tau_self = 9.*lam**2*(np.pi**2/6.)*tr/(32.*np.pi**3 * 2.7)
    return {
        "scope": ("CAST fields are luminosity-matched sensitivity proxies only. Worked transparent portions for weak electron interactions. "
                  "The minimum tested photon scales define example domains only."),
        "cast_convergence": cast_convergence(solar, sym),
        "chameleon": {
            "n": c["n"], "Lambda_eV": c["Lambda_eV"], "beta_m": c["beta_m"],
            "test_start_GeV": start_c,
            "edges_GeV": {name: c[key] for name,key in
                          [("sun","Mg_sol_GeV"), ("hb","Mg_hb_GeV")]},
            "cast_proxy_GeV": c["Mg_cast_GeV"],
            "inverse_primakoff_depth": {name:(g_c*p)**2 for name,p in p_levels.items()},
            "max_magnetic_to_matter_source": delta_c.max(),
            "cast_max_phase_with_magnetic_source":phase_c,
        },
        "symmetron": {
            "mu_eV": mu, "beta_m": s["beta_m"], "lambda":lam, "test_start_GeV":start_s,
            "rho_star_g_cm3":s["rho_star_g_cm3"],
            "cast_proxy_GeV": cast_proxy,
            "linear_edges_GeV": linear_edges,
            "inverse_primakoff_depth_envelope": {name:(g_s*p)**2 for name,p in p_levels.items()},
            "photon_plus_nucleon_depth": t_other,
            "max_solar_magnetic_to_density_mass_squared":delta_s.max(),
            "cast_magnetic_to_density_mass_squared":bore_shift_s,
            "max_phi_over_Mgamma": phi_max*1.e-9/start_s,
            "sn_core_broken":s["pair_prod"]["sn"]["broken_core"],
            "sn_pair_window_GeV":s["pair_prod"]["sn"]["window_GeV"],
            "sn_quartic_thermal_reference":tau_self,
        },
    }


def main():
    results = checks(*(json.loads((RES/(k+"_results.json")).read_text())
                       for k in ("chameleon", "symmetron")))
    (RES/"transparent_benchmarks.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    print("Saved transparent_benchmarks.json")


if __name__ == "__main__":
    main()

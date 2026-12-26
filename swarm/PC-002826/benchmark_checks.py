"""Worked transparent portions of two benchmark slices, without a detector fit.

The chosen starting scales define where we check the assumptions. They are
neither measured bounds nor estimates of a new trapping surface.
"""
import json
from pathlib import Path
import numpy as np

import chameleon_bounds as cb

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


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
    grid = cb.build_solar_grid(solar)
    omega = np.linspace(.2,10.,120)*1.e3
    p_cast2 = np.array([cb.primakoff_mfp_and_tau(grid, cb.M_PL_GEV, w) for w in omega])
    p_cast = np.sqrt(p_cast2.max())
    # 3 cos(theta) sin(theta) has magnitude <= 3/2. This uses the maximum
    # angular factor at each shell of the mid magnetic field.
    B = 1.5 * cb.b_solar_ev2(solar["rFrac"], "mid")
    rho = solar["rho"]
    rstar = s["rho_star_g_cm3"] * cb.G_CM3_TO_EV4
    delta_c = cb.M_PL_GEV*B**2/(2*start_c*c["beta_m"]*rho)
    delta_s = B**2/((start_s*1.e9)**2 * mu**2 * abs(1.-rho/rstar))
    p_levels = {"sun":p_sun, "hb":p_hb, "cast":p_cast}
    linear_edges = {}
    for k, name in [("full","sun"), ("hb","hb"), ("cast","cast")]:
        d = 10.**s["log10_bg_"+k]
        linear_edges[name] = cb.M_PL_GEV*np.sqrt(2./(d*np.sqrt(lam)))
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
        "scope": ("Worked transparent portions for weak electron interactions. "
                  "The minimum tested photon scales define example domains only."),
        "chameleon": {
            "n": c["n"], "Lambda_eV": c["Lambda_eV"], "beta_m": c["beta_m"],
            "test_start_GeV": start_c,
            "edges_GeV": {name: c[key] for name,key in
                          [("sun","Mg_sol_GeV"), ("hb","Mg_hb_GeV"), ("cast","Mg_cast_GeV")]},
            "inverse_primakoff_depth": {name:(g_c*p)**2 for name,p in p_levels.items()},
            "max_magnetic_to_matter_source": delta_c.max(),
        },
        "symmetron": {
            "mu_eV": mu, "beta_m": s["beta_m"], "lambda":lam, "test_start_GeV":start_s,
            "rho_star_g_cm3":s["rho_star_g_cm3"],
            "linear_edges_GeV": linear_edges,
            "inverse_primakoff_depth_envelope": {name:(g_s*p)**2 for name,p in p_levels.items()},
            "photon_plus_nucleon_depth": t_other,
            "max_solar_magnetic_to_density_mass_squared":delta_s.max(),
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

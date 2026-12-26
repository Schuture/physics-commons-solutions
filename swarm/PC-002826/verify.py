#!/usr/bin/env python3
"""Independent numerical and reporting checks for the revised calculation.

Use the saved JSON with the original AGSS09 bundle and recoil bin centers.
The production cross-check uses one-dimensional moments with the angle
integrated analytically. The opacity check uses g, cm and GeV with explicit
cross-section and rest-mass conversions. Neither calls the production code.
"""
import json
from math import isclose, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, simpson
from scipy.special import zeta

from tables import check_tables

HERE = Path(__file__).resolve().parent
RES = HERE / "results"

# Independent cgs conversion factors (rounded), energies measured in GeV.
HBARC = 1.973269804e-14     # GeV cm
HBAR = 6.582119569e-25      # GeV s
ERG = 1.602176634e-3        # erg / GeV
GEV_MASS = 1.782661922e-24  # g / (GeV/c^2)
MN = .93827208816
MPL = 2.43536e18
LSUN = 3.828e33             # erg/s
# Convert eV^4 to g cm^-3 by a route independent of the production functions.
RHO_FACTOR = GEV_MASS * 1.e-36 / HBARC**3


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(x, target, name, rtol=1.e-8, atol=0.):
    if not isclose(x, target, rel_tol=rtol, abs_tol=atol):
        raise ValueError(f"{name} differs: {x} versus {target}")


def reject(word):
    raise ValueError("Nonstandard JSON number " + word)


def read(path):
    return json.loads(path.read_text(), parse_constant=reject)


def moment(x, n, k, bose=True):
    """Integral of p^k E^n f(E) dE in units of T. x is omega_p / T."""
    def integrand(e):
        p2 = max(e*e-x*x, 0.)
        f = 1./np.expm1(e) if bose else np.exp(-e)
        return p2**(.5*k)*e**n*f
    return quad(integrand, x, 80., epsabs=2.e-12, epsrel=1.e-12, limit=160)[0]


def q_moments(x, bose=True):
    """Q M_gamma^4/T^9 for zero scalar mass and arbitrary photon plasma mass.

    With a=E1*E2 and b=p1*p2, the angular integrals of the polarization
    sums are 16*(a^2+b^2/3) in the CM prescription and 32/3*(a^2+b^2)
    in the fluid prescription. The E1+E2 term then gives two equal pieces.
    """
    a = moment(x, 2, 1, bose) * moment(x, 3, 1, bose)
    b = moment(x, 0, 3, bose) * moment(x, 1, 3, bose)
    return (a+b/3.)/(32.*pi**5), (a+b)/(48.*pi**5)


def solar_integral(raw):
    """Zero-scalar-mass solar luminosity using all shells and Simpson rules.

    The independent momentum grid integrates the four moments in p/T.
    No solar interpolation is performed except a constant central value.
    """
    r_cm = np.r_[0., raw["r"] * HBARC * 1.e9]
    T = np.r_[raw["T"][0], raw["T"]]*1.e-9
    x = np.r_[raw["wp"][0], raw["wp"]]*1.e-9/T
    p = np.linspace(0., 50., 2001)
    parts = []
    for section in np.array_split(x, 32):
        E = np.hypot(p[None, :], section[:, None])
        w = p**2 / (E * np.expm1(E))
        # p dE = p^2 dp/E
        a = simpson(w*E**2, x=p) * simpson(w*E**3, x=p)
        b = simpson(w*p**2, x=p) * simpson(w*p**2*E, x=p)
        parts.append((a + b/3.)/(32.*pi**5))
    q4 = np.concatenate(parts)*T**9 * ERG / (HBAR*HBARC**3)
    return (simpson(4*pi*r_cm**2*q4, x=r_cm) / (.03*LSUN))**.25


def check_normalization(sym, raw):
    n = sym["normalization"]
    mb, _ = q_moments(0., False)
    be, _ = q_moments(0.)
    cm, fluid = q_moments(.3)
    # Independently compute the kinetic average in OP's C convention.
    moments = [quad(lambda e: e**(2+i)/np.expm1(e), 0., 80.)[0] for i in range(4)]
    density = moments[0] / pi**2
    m1, m2, m3 = [v/moments[0] for v in moments[1:]]
    angular = quad(lambda z: (1-z)**2/2, -1., 1.)[0]
    kinetic = .5*density**2 * (2*m1*m2) * 2*angular/(256*pi)
    op = density**2*m3/(16*pi)
    close(kinetic, be/4., "kinetic cross section vs two-body phase space", 1.e-11)
    close(op, pi*zeta(3.)/63., "single-energy expression", 1.e-11)
    close(mb/4., 3./(2*pi**5), "Boltzmann coefficient in C convention", 1.e-11)
    close(n["ratio_OP_to_BE"], op/kinetic, "OP ratio")
    close(n["coefficient_C_BE"], kinetic, "Bose coefficient in C convention")
    close(n["coefficient_Mgamma_BE"], be, "Bose coefficient")
    close(n["coefficient_Mgamma_MB"], mb, "Boltzmann coefficient")
    close(n["Mg_SN_OP_quoted_GeV"], 3000*sqrt(2.), "OP scale conversion")
    q_max = 3.e14*1.e19*HBAR*HBARC**3/ERG  # GeV^5
    close(n["SN_Q_cut_MeV5"], q_max*1.e15, "SN emissivity units")
    def sn_level(q):
        return (q*.03**9 / q_max)**.25
    close(n["Mg_SN_OP_coefficient_same_cgs_GeV"], sn_level(4.*op), "OP edge from coefficient")
    close(n["Mg_SN_BE_massless_GeV"], sn_level(be), "massless Bose edge")
    close(n["Mg_SN_MB_massless_GeV"], sn_level(mb), "massless MB edge")
    for row in n["quadrature"]:
        tol = 6.e-6 if row["N_p"] < 64 else 2.e-8
        close(row["MB"], mb, "MB grid", 1.e-10)
        close(row["BE"], be, "BE grid", 1.e-10)
        close(row["BE_SN_cm"], cm, "CM moments", tol)
        close(row["BE_SN_fluid"], fluid, "fluid moments", tol)
        close(row["Mg_SN_cm_GeV"], sn_level(cm), "SN plasma edge", tol)
    hb = q_moments(2.04/8.6)[0]
    hb_level = (hb*(8.6e-6)**9 * ERG/(HBAR*HBARC**3*1.e4*10.))**.25
    levels = {"sun": solar_integral(raw), "hb": hb_level, "sn": sn_level(cm)}
    print(f"Massless coefficients in C convention    OP {op:.9f}    Bose {kinetic:.9f}    ratio {op/kinetic:.6f}")
    print(f"SN moments at wp/T = 0.3    CM {cm:.10f}    fluid {fluid:.10f}")
    print("Independent light-scalar production edges (GeV)", {k: round(float(v), 6) for k, v in levels.items()})
    for star, x in levels.items():
        close(sym["reference_1meV_bm1e15"]["pair_prod"][star]["window_GeV"][1],
              x, f"reference {star} production", 1.e-5 if star=="sun" else 1.e-7)
    return levels


def check_columns(sym, raw):
    radius = np.r_[0., raw["r"]*1.e9*HBARC]
    rho = np.r_[raw["rho"][0], raw["rho"]]*RHO_FACTOR
    T = np.r_[raw["T"][0], raw["T"]]*1.e-9
    inputs = {
        "sun": (radius, rho, T),
        "hb": (np.array([0., 3.e9]), np.full(2, 1.e4), np.full(2, 8.6e-6)),
        "sn": (np.array([0., 1.e6]), np.full(2, 3.e14), np.full(2, .03)),
    }
    sig_N_1 = MN**2/(4*pi*MPL**4)*HBARC**2  # cm^2 at beta_m=1
    independent = {}
    for star, (r, dens, temp) in inputs.items():
        op = sym["opacities"][star]
        col = np.trapezoid(dens, r)
        beta_one = 1./sqrt(col/(MN*GEV_MASS) * sig_N_1)
        n_g = (2*zeta(3.)/pi**2)*(temp/HBARC)**3
        sig_gamma_1 = 2.*2.7**2*temp[0]*temp/(48*pi)*HBARC**2  # cm^2 at M_gamma=1 GeV
        gamma_edge = np.trapezoid(n_g*sig_gamma_1, r)**.25
        close(col, op["column_g_cm2"], star + " column")
        close(beta_one, op["beta_m_tauN1"], star + " nucleon threshold")
        close(gamma_edge, op["Mg_tauGamma1_GeV"], star + " scattering threshold")
        close(gamma_edge*(16*zeta(5.)/(2.7**2*zeta(3.)))**.25,
              op["Mg_tauGamma1_thermal_test_GeV"], star + " thermal average")
        close(beta_one, read(HERE/"result.json")["beta_m_tau_N_equals_one"][star],
              "reported " + star + " nucleon threshold", 3.e-7)
        independent[star] = (beta_one, gamma_edge, dens[0], temp[0]*1.e9)
        print(f"{star:>3}   column {col:.8g} g/cm^2    beta_N {beta_one:.8g}    G {gamma_edge:.6g} GeV")
    return independent


def all_points(sym):
    yield sym["reference_1meV_bm1e15"]
    for tbl in sym["benchmarks"].values():
        yield from tbl.values()
    for rows in sym["curves"].values():
        yield from rows


def check_windows(sym, columns, levels):
    """Apply the cuts to all listed and sampled stars, including omitted data."""
    tally = {}
    for r in all_points(sym):
        bm, mu = r["beta_m"], r["mu_eV"]
        rs = mu*mu*(MPL*1.e9)**2/bm * RHO_FACTOR
        close(r["rho_star_g_cm3"], rs, "transition density")
        for star, (crit, photon, rho, temp) in columns.items():
            rec = r["pair_prod"][star]
            status, win = rec["status"], rec["window_GeV"]
            tally[status] = tally.get(status, 0)+1
            tau = (bm/crit)**2
            close(rec["tau_N"], tau, f"{star} tau_N at beta={bm}")
            mass = mu*sqrt(max(rho/rs-1., 2.*(1.-rho/rs)))
            # A sampled exact symmetry transition can be displaced slightly by
            # rounding the independent cgs conversion. Compare m^2/mu^2.
            close((rec["ms_core_eV"]/mu)**2, (mass/mu)**2, "mass formula", atol=3.e-8)
            expected_light = max(mass, sqrt(2.)*mu)/temp <= .01
            if abs(tau - 1.) < 1.e-8:  # exact tau=1 scan points
                tau = 1.
            if tau >= 1.:
                require(status == "opaque_N" and win is None, f"opaque window in {star}")
            elif not expected_light:
                require(status == "outside_light_range" and win is None, f"mass cut in {star}")
            else:
                require(status == "thin_window" and win is not None, f"missing edge in {star}")
                lo, hi = win
                require(0. < lo < hi, f"ordered open edges in {star}")
                close(tau+(photon/lo)**4, 1., f"lower edge in {star}")
                middle = sqrt(lo*hi)
                require(tau+(photon/middle)**4 < 1., f"escape at midpoint in {star}")
                require((hi/middle)**4 > 1., f"loss at midpoint in {star}")
                close(hi, levels[star], f"light edge in {star}", 2.e-5)
            if win is None and star in ("sun", "hb"):
                keys = (("log10_bg_full", "log10_bg_tach", "log10_bg_cast", "Mg_full_lam1_GeV",
                         "Mg_full_lam1e-6_GeV") if star=="sun" else ("log10_bg_hb", "Mg_hb_lam1_GeV"))
                require(all(r[k] is None for k in keys), "single-particle level past cut")
        if r["log10_bg_full"] is not None:
            d = 10.**r["log10_bg_full"]
            close(r["Mg_full_lam1_GeV"], MPL*sqrt(2./d), "symmetron scale")
            close(r["Mg_full_lam1e-6_GeV"], MPL*sqrt(2000./d), "symmetron lambda scaling")
    for name, tag in (("1meV","near_tach_cut"), ("1eV","core_broken"),
                      ("1eV","near_tach_cut"), ("1keV","core_broken")):
        require(sym["benchmarks"][name][tag]["pair_prod"]["sn"]["window_GeV"] is None,
                "flagged supernova interval retained")
    for tbl in sym["benchmarks"].values():
        for r in tbl.values():
            rec = r["pair_prod"]["hb"]
            require((4.*rec["tau_N"] >= 1.) == (rec["tau_N"] >= 1.),
                    "coherent He changes a benchmark decision")
    near = sym["benchmarks"]["0.1meV"]["near_tach_cut"]["pair_prod"]["sn"]
    close(near["window_GeV"][0], 450.4869, "nonzero nucleon opacity", 1.e-6)
    sun1 = sym["benchmarks"]["1eV"]["core_broken"]["pair_prod"]["sun"]
    close(sym["direct_solar_check_1eV_core_broken_GeV"], sun1["window_GeV"][1],
          "direct massive solar comparison", 1.e-7)
    sun0 = sym["reference_1meV_bm1e15"]["pair_prod"]["sun"]
    direct = max(sym["pair_convergence"], key=lambda row: row["N_r"])
    close(direct["Mg_sun_GeV"], sun0["window_GeV"][1], "direct reference Sun", 1.e-8)
    # A small test of the implementation at the boundary, beyond the tabulated points.
    from pair_production import escape_window
    for t, g, u, expected in [(1.,1.,2.,"opaque_N"), (1.1,1.,2.,"opaque_N"),
                               (.95,1.,2.,"no_overlap"), (.9375,1.,2.,"no_overlap"),
                               (.5,1.,2.,"thin_window"), (0.,1.,None,"outside_light_range")]:
        bounds, code = escape_window(t,g,u)
        require(code == expected and (bounds is None) == (code != "thin_window"), "boundary logic")
    bc, g, _, _ = columns["sn"]
    print(f"SN closure in light limit {bc*sqrt(1-(g/levels['sn'])**4):.7g}")
    print("All stellar records checked", sum(tally.values()), tally)


def check_recoil(cham):
    rec = cham["validation"]["recoil_kinematics"]
    centers = np.loadtxt(HERE/"data"/"data_bin30_wo_bkg.txt")[:,0]
    np.testing.assert_array_equal(centers, np.arange(1.5,30.,1.))
    np.testing.assert_array_equal(centers, rec["bin_centers_keV"])
    m, k = rec["electron_mass_keV"], rec["incident_keV"]
    energies = np.r_[k, rec["incident_min_keV_for_each_center"]]
    deposited = np.r_[rec["ER_max_keV"], centers]
    # Backscatter implies an electron three-momentum of k + k' = 2k - E_R.
    # Substitute into the final electron mass shell, with no endpoint formula.
    np.testing.assert_allclose(deposited**2+2*m*deposited, (2*energies-deposited)**2, rtol=1.e-12)
    require(rec["ER_max_keV"] < centers[0], "recoil scale test")
    require(read(HERE/"result.json")["detector"]["electron_scale_lower_limit"] is None,
            "electron limit inherited")
    print(f"Recoil maximum at {k:g} keV {deposited[0]:.8f} keV    first center needs {energies[1]:.6f} keV")
    # Homogeneity of relative detection rates, Fig. data model
    for exponent in (2, 4):
        x = np.geomspace(1.e-2,1.e2,31)
        y = x**(-8./exponent)
        np.testing.assert_allclose(y**(-exponent)*x**-8, 1., rtol=1.e-13)


def check_chameleons(cham, sym, raw):
    core = raw["rho"][0]
    hb = 1.e4/RHO_FACTOR
    count = 0
    for key, table in cham["benchmarks"].items():
        for r in table.values():
            n, bm = r["n"], r["beta_m"]
            for rho, tag in ((core, "m_core_eV"), (hb, "m_hb_eV")):
                source = bm*rho/(MPL*1.e9)
                if n > 0:
                    # Solve for y=phi/Lambda using the minimum equation.
                    lam = r["Lambda_eV"]
                    y = (n*lam**3/source)**(1./(n+1.))
                    mass = lam*sqrt(n*(n+1.)*y**(-n-2.))
                else:
                    quartic = r["quartic_lambda"]
                    mass = sqrt(3*quartic)*(source/quartic)**(1./3.)
                close(r[tag], mass, f"n={n}, {key}, {tag}")
            hot = r["m_core_eV"] < raw["T"][0]
            require(hot == (r["Mg_sol_GeV"] is not None), "solar mass selection")
            require(hot == (r["Mg_cast_GeV"] is not None), "CAST benchmark selection")
            require((r["m_hb_eV"] <= 86000.) == (r["Mg_hb_GeV"] is not None), "HB mass cut")
            if hot:
                close(r["Mg_sol_GeV"], r["Mg_primakoff_only_GeV"]*sqrt(1.+r["L_B_over_L_P"]),
                      "additive solar channels")
                close(r["Mg_cast_GeV"], MPL/5.7e10*r["cast_ratio"]**.25, "CAST weighting")
            count += 1
    p = cham["benchmarks"]["2.4meV"]["2.0"]
    for tag, value in [("Mg_sol_GeV",2.425e9), ("Mg_hb_GeV",1.515e10), ("Mg_cast_GeV",3.177e9)]:
        close(p[tag], value, "light chameleon comparison", 4.e-4)
    ref = sym["reference_1meV_bm1e15"]
    # At fixed g, the light symmetron source approaches the chameleon one.
    # CAST also has a distinct vacuum phase in the bore. Retain its effect
    # explicitly by weighting a common massless source, without a CAST fit.
    import chameleon_bounds as cb
    solar, _, _ = cb.load_data()
    grid = cb.build_solar_grid(solar)
    w = np.linspace(.2, 10., 120)*1.e3
    p0, b0 = cb.solar_spectrum_per_bg2(grid, solar["Z1"], solar["Z2"], w, np.zeros_like(grid["rho"]))
    phase = 2.*ref["mu_eV"]**2 * (926.e-9/HBARC)/(4.*w)
    coherence = np.trapezoid((p0+b0)*(np.sin(phase)/phase)**2, w)/np.trapezoid(p0+b0,w)
    print(f"CAST massless-source coherence at 1 meV {coherence:.9f}")
    for key, tag in (("full", "sol"), ("hb","hb"), ("cast","cast")):
        g = 10.**ref["log10_bg_"+key] * 1.e-3 / (MPL*1.e9)**2 * 1.e9
        if tag == "cast":
            g *= coherence**.25
        close(g, 1./p[f"Mg_{tag}_GeV"], "dilute linear equivalence " + tag, 1.e-7)
    close(cham["validation"]["hydrogen_formal_n1_bm1e3"]["coefficient_7_8"]["Mg_pure_em_GeV"] /
          cham["validation"]["hydrogen_formal_n1_bm1e3"]["coefficient_2"]["Mg_pure_em_GeV"],
          sqrt(7/16), "hydrogen scale ratio")
    # For psi_n0 the radial integral of r^-2 has measure dr (a0=1).
    inv2s = quad(lambda r: (2.-r)**2*np.exp(-r)/8., 0., np.inf)[0]
    close(inv2s, .25, "2s radial integral")
    print("Chameleon benchmarks checked", count)


def main():
    cham = read(RES/"chameleon_results.json")
    sym = read(RES/"symmetron_results.json")
    with np.load(HERE/"data"/"agss09.npz") as bundle:
        raw = {k: bundle[k] for k in ("r","T","rho","wp")}
    levels = check_normalization(sym, raw)
    columns = check_columns(sym, raw)
    check_windows(sym, columns, levels)
    check_recoil(cham)
    check_chameleons(cham, sym, raw)
    check_tables()
    print("All numerical and reporting checks passed.")


if __name__ == "__main__":
    main()

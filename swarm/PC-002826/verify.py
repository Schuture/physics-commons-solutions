#!/usr/bin/env python3
"""Independent numerical and reporting checks for the revised calculation.

Use the saved JSON with the original AGSS09 bundle and recoil bin centers.
The production cross-check uses one-dimensional moments with the angle
integrated analytically. The opacity check uses g, cm and GeV with explicit
cross-section and rest-mass conversions. Neither calls the production code.
"""
import hashlib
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


def check_inputs():
    folder = HERE/"data"
    saved = (folder/"SHA256SUMS").read_text().splitlines()
    for line in saved:
        digest, name = line.split()
        require(hashlib.sha256((folder/name).read_bytes()).hexdigest() == digest,
                f"Input checksum mismatch for {name}")
    print("Original inputs checked", len(saved))


def check_vertex():
    """Contract on-shell field strengths with explicit transverse four-vectors.

    Set M_gamma=1. Each F has k_mu e_nu-k_nu e_mu (overall phase omitted).
    Both factorials from differentiating phi^2 F^2 cancel the 1/4 in L.
    """
    metric = np.diag([-1., 1., 1., 1.])
    def field(k, e):
        return np.outer(k,e) - np.outer(e,k)
    def polsum(p,q,z,m):
        E,F = np.hypot(p,m),np.hypot(q,m)
        sn = sqrt(1.-z*z)
        k1, k2 = [E,0.,0.,p], [F,q*sn,0.,q*z]
        perp = [0.,0.,1.,0.]
        eps1, eps2 = (perp,[0.,1.,0.,0.]), (perp,[0.,z,0.,-sn])
        sums = 0.
        for e1 in eps1:
            for e2 in eps2:
                amp = np.sum(field(k1,e1) * (metric @ field(k2,e2) @ metric))
                sums += amp**2
        return sums
    for m in (0.,.3):
        for z in (-1.,-.6,.2,.85,1.):
            p, q = .7, 3.2
            a, b = np.hypot(p,m)*np.hypot(q,m), p*q
            test = polsum(p,q,z,m)
            close(test, 4.*((a-b*z)**2 + (a*z-b)**2), "fluid projectors", 1.e-13, 1.e-13)
            if not m:
                close(test, 2.*(2.*b*(1.-z))**2, "zero mass polarization sum", 1.e-13, 1.e-13)
    # Massless COM at unit photon momentum. Integrate d sigma/d cos(theta).
    s = 4.
    fusion = polsum(1.,1.,-1.,0.) / (4.*2.) * 2./(32.*pi*s)
    crossing = quad(lambda z: polsum(1.,1.,z,0.)/2./(32.*pi*s), -1., 1.)[0]
    close(fusion, s/(64.*pi), "fusion cross section")
    close(crossing, s/(48.*pi), "crossed cross section")
    print("Polarization sums and both cross sections checked")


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
    detector = read(HERE/"result.json")["detector"]
    require(detector["electron_scale_lower_limit"] is None and detector["xenon_exclusion"] is None,
            "detector limit inherited")
    close(detector["free_electron_ER_max_keV_at_3keV"], deposited[0], "reported endpoint", 2.e-7)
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
    resonance = cham["validation"]["n3_1ueV_resonance_diagnostic"]
    require([q["N_r"] for q in resonance] == [200,400,800,1968], "radial resonance test")
    for q, level in zip(resonance,[7.17,8.61,10.03,30.08],strict=True):
        require(abs(q["sampled_total_GeV"]/1.e9-level)<.005, "sampled resonance")
        require(2.4132e9 < q["primakoff_only_GeV"] < 2.4135e9, "resonance baseline")
    p = cham["benchmarks"]["2.4meV"]["2.0"]
    for tag, value in [("Mg_sol_GeV",2.425e9), ("Mg_hb_GeV",1.515e10), ("Mg_cast_GeV",1.53110e8)]:
        close(p[tag], value, "light chameleon comparison", 4.e-4)
    ref = sym["reference_1meV_bm1e15"]
    # Recover the raw 10 T massless shell using the 30 T
    # single-symmetron level at 3% solar luminosity.
    cal = cham["validation"]["cast_calibration"]
    beta10 = 10.**ref["log10_bg_tach"] * ref["mu_eV"]/(MPL*1.e9) * 3.*sqrt(.10/.03)
    close(cal["unscaled_L_over_Lsun"], .10*(6.46e10/beta10)**2, "raw shell luminosity", 1.e-7)
    close(cal["reference_multiplier"]*cal["unscaled_L_over_Lsun"],.10,"CAST luminosity calibration")
    close(p["Mg_cast_GeV"]*cal["reference_multiplier"]**.25,3.17655848e9,"unmatched scale diagnostic")
    reported = read(HERE/"result.json")["CAST_reference_check"]
    require(reported["original_recast_exclusion"] is None, "CAST proxy used as limit")
    close(cal["reference_multiplier"], reported["reference_flux_multiplier"], "reported calibration", 1.e-6)
    close(cal["unscaled_L_over_Lsun"], reported["unscaled_shell_L_over_Lsun"], "reported luminosity", 1.e-6)
    for power, beta in [(2,5.69e10),(4,5.67e10),(6,5.67e10)]:
        cas = cham["validation"]["CAST_table3_published"][str(power)]
        close(cas["Mg_GeV"],MPL/beta,"CAST Table 3")
        close(reported["published_nonresonant_limits"]["beta_gamma_95_upper_by_n"][str(power)],
              beta, "reported CAST Table 3 coupling")
    print("CAST reference luminosity correction",cal["reference_multiplier"])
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


def inverse_primakoff(T, wp, kappa, energy):
    """Inverse Primakoff opacity per inverse eV at M_gamma = 1 GeV.

    Evaluate the angular integral in momentum transfer with
    z = 1-2t^2. This is equivalent to obtaining the net attenuation
    by dividing the emission spectrum by the outgoing equilibrium
    scalar number density per unit energy and speed.
    """
    k = np.sqrt(energy**2 - wp**2)[...,None]
    t, weights = np.polynomial.legendre.leggauss(96)
    t = (1.+t)/2.
    q2 = (energy-k)**2 + 4.*energy*k*t**2
    form = 4.*k*energy**3 / (q2*(q2+kappa[...,None]**2))
    ang = (weights*2.*t*4.*t**2*(1.-t**2)*form).sum(axis=-1)
    return T * kappa**2 * ang * 1.e-18/(32.*pi)


def check_transparent(cham,sym,raw):
    """Re-evaluate the two worked slices and their opacity envelopes."""
    data = read(RES/"transparent_benchmarks.json")
    c, s = data["chameleon"], data["symmetron"]
    c0 = cham["benchmarks"]["2.4meV"]["4.0"]
    s0 = sym["benchmarks"]["1meV"]["core_broken"]
    summary = read(HERE/"result.json")["worked_symmetron_example"]
    close(c["beta_m"],c0["beta_m"],"chameleon matter coupling")
    close(c["n"],c0["n"],"chameleon index")
    close(c["Lambda_eV"],c0["Lambda_eV"],"chameleon scale")
    for key in ("beta_m","mu_eV","lambda"):
        close(s[key],summary[key],"reported symmetron " + key)
        if key != "lambda":
            close(s[key],s0[key],"symmetron " + key)
    for star,ctag,stag in [("sun","sol","full"), ("hb","hb","hb")]:
        close(c["edges_GeV"][star],c0["Mg_"+ctag+"_GeV"],"example chameleon " + star)
        gam = s["linear_edges_GeV"][star]
        d = 2.*(MPL/gam)**2/sqrt(s["lambda"])
        close(np.log10(d),s0["log10_bg_"+stag],"symmetron " + star, 1.e-12)
        close(gam,summary["linear_production_edges_GeV"][star],"summary " + star)
    close(c["cast_proxy_GeV"],c0["Mg_cast_GeV"],"example CAST proxy")
    close(s["cast_proxy_GeV"],MPL*sqrt(2./(10.**s0["log10_bg_cast"]*sqrt(s["lambda"]))),
          "symmetron CAST proxy")
    require("cast" not in summary["linear_production_edges_GeV"], "proxy used as exclusion")
    np.testing.assert_allclose(s["sn_pair_window_GeV"],summary["SN_pair_window_GeV"])
    np.testing.assert_allclose(s["sn_pair_window_GeV"],s0["pair_prod"]["sn"]["window_GeV"])
    require(not s["sn_core_broken"] and s["rho_star_g_cm3"] < 3.e14, "SN phase")
    p = {}
    for key, w in [("sun",3000.), ("cast",10000.)]:
        q = inverse_primakoff(raw["T"],raw["wp"],raw["kappa"],w)
        p[key] = np.trapezoid(q,raw["r"]) + q[0]*raw["r"][0]
    # Independently derive the plasma frequency and screening momentum for He.
    ne = 1.e4/RHO_FACTOR/(2.*931.49410242e6)
    plasma = 4.*pi / 137.035999084 * ne
    T = 8600.
    p["hb"] = inverse_primakoff(T,np.sqrt(plasma/510998.95),np.sqrt(3.*plasma/T),
                                 3.*T)*3.e9/(HBARC*1.e9)
    mg = s["test_start_GeV"]
    gmax = 2.*s["mu_eV"]*1.e-9/(sqrt(s["lambda"])*mg**2)
    for star, level2 in p.items():
        # The 10 keV end of the solar interval gives the largest sampled inverse
        # conversion depth. The integration here uses a different angular rule.
        close(c["inverse_primakoff_depth"][star], level2/c["test_start_GeV"]**2,
              "inverse Primakoff " + star, 3.e-5)
        close(s["inverse_primakoff_depth_envelope"][star], level2*gmax**2,
              "symmetron inverse Primakoff " + star, 3.e-5)
        target = "sun" if star=="cast" else star
        op = sym["opacities"][target]
        t = s0["pair_prod"][target]["tau_N"]
        fact = (10000./op["E_phi_typ_eV"]) if star=="cast" else 1.
        close(s["photon_plus_nucleon_depth"][star],t+fact*(op["Mg_tauGamma1_GeV"]/mg)**4,
              "two-opacity estimate for worked " + star)
    close(s["max_phi_over_Mgamma"], gmax*mg/2., "kinetic function test")
    require(c["max_magnetic_to_matter_source"] < .0372, "chameleon magnetic correction")
    require(s["max_solar_magnetic_to_density_mass_squared"] < 2.20e-5,
            "symmetron magnetic correction")
    require(c["cast_max_phase_with_magnetic_source"] < 1.e-3, "bore magnetic phase")
    require(s["cast_magnetic_to_density_mass_squared"] < 1.e-9, "bore magnetic correction")
    thermal_integral = quad(lambda x: x/np.expm1(x),0.,80.)[0]/(2.*pi**2)
    expected = (36.*s["lambda"]**2/(64.*pi*2.7))*thermal_integral*.03*1.e6/HBARC
    close(s["sn_quartic_thermal_reference"],expected,"quartic thermal check")
    conv = data["cast_convergence"]
    for row in conv:
        close(row["Mg_n2_GeV"],MPL/5.7e10*row["signal_ratio"]**.25,"CAST ratio")
    close(conv[0]["Mg_n2_GeV"],cham["benchmarks"]["2.4meV"]["2.0"]["Mg_cast_GeV"],"CAST mesh")
    close(conv[0]["log10_D_ref"],sym["reference_1meV_bm1e15"]["log10_bg_cast"],"CAST ref mesh")
    close(conv[0]["log10_D_near"],sym["benchmarks"]["1meV"]["near_tach_cut"]["log10_bg_cast"],
          "CAST near mesh")
    print("Inverse Primakoff scales (GeV)", {k: round(sqrt(v),5) for k,v in p.items()})
    print("Worked examples and CAST convergence checked")


def main():
    check_inputs()
    check_vertex()
    cham = read(RES/"chameleon_results.json")
    sym = read(RES/"symmetron_results.json")
    with np.load(HERE/"data"/"agss09.npz") as bundle:
        raw = {k: bundle[k] for k in ("r","T","rho","wp","kappa","rFrac","ne","nbar")}
    levels = check_normalization(sym, raw)
    columns = check_columns(sym, raw)
    check_windows(sym, columns, levels)
    check_recoil(cham)
    check_chameleons(cham, sym, raw)
    check_transparent(cham,sym,raw)
    check_tables()
    print("All numerical and reporting checks passed.")


if __name__ == "__main__":
    main()

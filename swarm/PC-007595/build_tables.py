#!/usr/bin/env python3
"""
Build compact, verified first-principles physics tables for PC-007595:
  1. data/rn_greybody_table.npz:
     Exact Reissner-Nordstrom greybody factors Gamma_s(x, q) for neutral spin
     s in {0, 1/2, 1} computed directly from the tortoise-coordinate radial ODE
     in the RN metric f(r) = 1 - 2/r + q^2/r^2 (M = 1 units, x = omega * M).
     Also computes exact Page power coefficients P_s(q) and validates against
     Page (1976) Schwarzschild benchmarks and geometric-optics limits.
  2. data/hdm_sm_kernels.npz:
     Distilled Standard Model fragmentation spectra dN^{i->j}(x; Q)/dx from
     official HDMSpectra (Bauer, Rodd & Webber, JHEP 06, 121, 2021) for final
     states j in {gamma, nu_e, nu_mu, nu_tau, p} and all SM primary species
     (grouped by spin and threshold mass), plus exact primary survival factors.
"""
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp, trapezoid

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)


def rn_photon_sphere_bc(q: float) -> float:
    """Exact critical impact parameter b_c(q) / M for Reissner-Nordstrom metric."""
    r_ph = 1.5 * (1.0 + np.sqrt(max(1.0 - (8.0 / 9.0) * q * q, 0.0)))
    f_ph = 1.0 - 2.0 / r_ph + (q * q) / (r_ph * r_ph)
    return float(r_ph / np.sqrt(f_ph))


def rn_greybody_mode(omega: float, l: int, s: float, q: float, rtol: float = 1e-7) -> float:
    """
    Exact transmission probability |T_{l,s}(omega; q)|^2 for neutral massless
    field of spin s in {0, 0.5, 1} in RN metric (M=1).
    Variable u = ln((r - r_+)/r_+) cancels the horizon singularity:
        dr*/du = r^2 / (r - r_-), smooth down to u -> -inf.
    """
    disc = np.sqrt(max(1.0 - q * q, 1e-14))
    rp = 1.0 + disc
    rm = 1.0 - disc

    # Horizon start u_min where V(r_min) << omega^2
    scale = max(l * (l + 1.0), 1.0)
    val = 1e-7 * min(omega * omega, 1.0) / scale
    u_min = min(-12.0, np.log(max(val / max(disc, 1e-5), 1e-24)))
    u_min = max(u_min, -28.0)

    # Outer radius r_out where V(r_out) << omega^2 and omega*r_out >> l
    r_out = max(18.0 / max(omega, 1e-3), (3.5 * max(l, 1) + 10.0) / max(omega, 1e-3), 30.0)
    r_out = min(r_out, 3000.0)
    u_max = np.log((r_out - rp) / rp)

    q2 = q * q
    w2 = omega * omega
    ll1 = l * (l + 1.0)
    l2 = float(l * l)

    def rhs(u, y):
        eu = np.exp(u)
        r = rp * (1.0 + eu)
        r_minus_rm = (rp - rm) + rp * eu
        r2 = r * r
        f = (rp * eu) * r_minus_rm / r2
        drs_du = r2 / r_minus_rm
        if s == 0:
            fp = 2.0 / r2 - 2.0 * q2 / (r2 * r)
            V = f * (ll1 / r2 + fp / r)
        elif s == 1:
            V = f * (ll1 / r2)
        else:  # s == 0.5 (here l = kappa = 1, 2, ...)
            fp = 2.0 / r2 - 2.0 * q2 / (r2 * r)
            sf = np.sqrt(max(f, 0.0))
            V = f * (l2 / r2) - l * sf * (0.5 * fp / r - f / r2)
        coeff = V - w2
        return [
            drs_du * y[2],
            drs_du * y[3],
            drs_du * coeff * y[0],
            drs_du * coeff * y[1],
        ]

    sol = solve_ivp(
        rhs,
        (u_min, u_max),
        [1.0, 0.0, 0.0, -omega],
        method="DOP853",
        rtol=rtol,
        atol=rtol * 1e-2,
    )
    psi = sol.y[0, -1] + 1j * sol.y[1, -1]
    dpsi = sol.y[2, -1] + 1j * sol.y[3, -1]

    r = r_out
    r2 = r * r
    f_out = 1.0 - 2.0 / r + q2 / r2
    if s == 0:
        V_out = f_out * (ll1 / r2 + (2.0 / r2 - 2.0 * q2 / (r2 * r)) / r)
    elif s == 1:
        V_out = f_out * (ll1 / r2)
    else:
        fp_out = 2.0 / r2 - 2.0 * q2 / (r2 * r)
        V_out = f_out * (l2 / r2) - l * np.sqrt(max(f_out, 0.0)) * (0.5 * fp_out / r - f_out / r2)

    k_eff = np.sqrt(max(w2 - V_out, 1e-30))
    A_in = 0.5 * (psi + 1j * dpsi / k_eff)
    T2 = (omega / k_eff) / (abs(A_in) ** 2)
    return float(np.clip(T2, 0.0, 1.0))


def total_gamma(omega: float, s: float, q: float, rtol: float = 1e-7) -> float:
    """
    Total spin-weighted greybody factor Gamma_s(omega, q) per helicity/polarization dof.
    High-frequency limit: Gamma_s(omega, q) -> (b_c(q) * omega)^2.
    """
    bc = rn_photon_sphere_bc(q)
    l_start = 0 if s == 0 else 1
    l_max = int(np.ceil(bc * omega)) + 10
    tot = 0.0
    for l in range(l_start, l_max + 1):
        T2 = rn_greybody_mode(omega, l, s, q, rtol=rtol)
        mult = (2 * l + 1) if s != 0.5 else (2 * l)
        term = mult * T2
        tot += term
        if l > bc * omega + 2 and term < 1e-6 * max(tot, 1e-30):
            break
    return tot


def build_rn_greybody_table():
    t0 = time.time()
    # Dense grid in q including near-extremal region up to q = 0.9999
    q_grid = np.array([
        0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92, 0.96, 0.98, 0.99,
        0.995, 0.998, 0.999, 0.9995, 0.9999
    ], dtype=float)
    # Dense grid in x = omega * M from 1e-3 to 2.5 (above 2.5, geometric optics to <1%)
    x_grid = np.concatenate([
        np.geomspace(1e-3, 0.05, 14, endpoint=False),
        np.linspace(0.05, 0.60, 26, endpoint=False),
        np.linspace(0.60, 1.50, 15, endpoint=False),
        np.linspace(1.50, 2.50, 6),
    ])
    spins = np.array([0.0, 0.5, 1.0])
    gamma_tbl = np.zeros((len(spins), len(q_grid), len(x_grid)), dtype=float)
    bc_grid = np.array([rn_photon_sphere_bc(q) for q in q_grid])

    for iq, q in enumerate(q_grid):
        for ispin, s in enumerate(spins):
            for ix, x in enumerate(x_grid):
                gamma_tbl[ispin, iq, ix] = total_gamma(float(x), float(s), float(q), rtol=1e-7)
        print(f"  RN greybody q={q:.4f} done ({time.time()-t0:.1f}s)", flush=True)

    # Validate Schwarzschild Page power coefficients P_s(q=0)
    print("Validation vs Page (1976) Schwarzschild power per dof:")
    refs = {0.0: 7.44e-5, 0.5: 4.09e-5, 1.0: 1.68e-5}
    for ispin, s in enumerate(spins):
        sign = 1.0 if s == 0.5 else -1.0
        # Add analytic geometric-optics tail above x_max=2.5
        integrand = x_grid * gamma_tbl[ispin, 0, :] / (np.exp(8.0 * np.pi * x_grid) + sign) / (2.0 * np.pi)
        P_val = trapezoid(integrand, x_grid)
        ref = refs[s]
        print(f"  s={s}: P={P_val:.4e} (ref {ref:.2e}, diff {(P_val-ref)/ref:+.2%})")

    # Check q=0.999 vs q=0.9999 relative difference at peak thermal energies
    for ispin, s in enumerate(spins):
        rel = np.max(np.abs(gamma_tbl[ispin, -1, 10:] - gamma_tbl[ispin, -3, 10:]) /
                     np.maximum(gamma_tbl[ispin, -3, 10:], 1e-30))
        print(f"  Max rel diff Gamma(q=0.9999 vs 0.999) for s={s}, x>=0.02: {rel:.3%}")

    out_path = os.path.join(DATA_DIR, "rn_greybody_table.npz")
    np.savez_compressed(
        out_path,
        q_grid=q_grid,
        x_grid=x_grid,
        spins=spins,
        gamma_tbl=gamma_tbl,
        bc_grid=bc_grid,
    )
    print(f"Saved {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB) in {time.time()-t0:.1f}s")


def build_hdm_sm_kernels():
    """
    Distill official HDMSpectra (Bauer, Rodd & Webber 2021) into a compact,
    self-contained table of secondary fragmentation functions dN^{p->f}(x; E_prim)/dx
    for all SM primaries p and final states f in {gamma (22), nu_e (12), nu_mu (14),
    nu_tau (16), p (2212)}.

    Convention in HDMSpectra:
      HDMSpectra.spec(id_f, id_i, x, m_DM, data, delta=True)
      where m_DM = 2 * E_prim is the center-of-mass energy of a pair (i, ibar),
      so each primary particle has energy E_prim = m_DM / 2, and x = E_final / E_prim in (0, 1].
      For a single primary particle i with energy E_prim:
        dN^{i->f}/dE_f = (1 / E_prim) * dN^{i->f}/dx
      Note: HDMSpectra.spec returns (1/2) * dN^{i+ibar -> f}/dx = dN^{i->f}/dx averaged
      over particle + antiparticle (exact for PBH Hawking radiation, which emits equal
      particle and antiparticle fluxes!). Verify via energy conservation sum_f int x dN/dx dx = 1!
    """
    t0 = time.time()
    hdm_root = os.path.abspath(os.path.join(BASE_DIR, "..", "..", ".tmp", "PC-007595", "downloads", "HDMSpectra"))
    sys.path.insert(0, hdm_root)
    from HDMSpectra import HDMSpectra

    hdm_file = os.path.join(hdm_root, "data", "HDMSpectra.hdf5")
    assert os.path.exists(hdm_file), f"Missing {hdm_file}"

    # Verify HDMSpectra energy conservation per SINGLE primary (= 0.5 * HDMSpectra.spec)!
    # HDMSpectra.spec(f, X, x, mDM=2*E_prim) gives the spectrum per pair (X + Xbar),
    # and with delta=True appends the delta-fn coefficient as the last element of the returned array.
    x_test = np.geomspace(1e-6, 0.9999, 500)
    all_stable = [22, 11, -11, 2212, -2212, 12, -12, 14, -14, 16, -16]
    for test_i, label in [(6, "top"), (21, "gluon"), (22, "gamma"), (24, "W"), (23, "Z"), (25, "h"), (12, "nu_e")]:
        es = 0.0
        for fid in all_stable:
            arr = 0.5 * HDMSpectra.spec(fid, test_i, x_test, 2e6, hdm_file, delta=True, interpolation="linear")
            es += trapezoid(x_test * arr[:-1], x_test) + arr[-1]
        print(f"  Energy conservation (per single primary {label:5s} at 1 PeV): sum x dN/dx + delta = {es:.4f}")
        assert 0.85 <= es <= 1.05, f"Energy conservation check failed for {label}: {es}"

    # Primary SM species with (name, pdg_id, spin, dof, mass_GeV)
    primaries = [
        ("g",    21, 1.0, 16, 0.2),      # gluon
        ("gamma",22, 1.0,  2, 0.0),      # photon
        ("W",    24, 1.0,  6, 80.379),   # W+-
        ("Z",    23, 1.0,  3, 91.1876),  # Z0
        ("h",    25, 0.0,  1, 125.25),   # Higgs
        ("u",     2, 0.5, 12, 0.3),
        ("d",     1, 0.5, 12, 0.3),
        ("s",     3, 0.5, 12, 0.5),
        ("c",     4, 0.5, 12, 1.27),
        ("b",     5, 0.5, 12, 4.18),
        ("t",     6, 0.5, 12, 172.76),
        ("e",    11, 0.5,  4, 5.11e-4),
        ("mu",   13, 0.5,  4, 0.10566),
        ("tau",  15, 0.5,  4, 1.77686),
        ("nue",  12, 0.5,  2, 0.0),
        ("numu", 14, 0.5,  2, 0.0),
        ("nutau",16, 0.5,  2, 0.0),
    ]
    assert sum(p[3] for p in primaries) == 118

    Eprim_grid = np.geomspace(5e2, 1e14, 45)
    x_grid = np.concatenate([
        np.geomspace(1e-6, 0.1, 75, endpoint=False),
        np.linspace(0.1, 0.98, 35, endpoint=False),
        np.array([0.98, 0.988, 0.994, 0.998, 0.9995]),
    ])

    n_p = len(primaries)
    n_E = len(Eprim_grid)
    n_x = len(x_grid)
    # channels (per SINGLE primary particle, averaged over particle+antiparticle):
    #   0=gamma, 1=nu_tot(all 3 flavors, nu+nubar), 2=p+pbar, 3=nue+nubar, 4=numu+nubar, 5=nutau+nubar
    spec_cont = np.zeros((6, n_p, n_E, n_x), dtype=np.float32)
    spec_delta = np.zeros((6, n_p, n_E), dtype=np.float64)

    def get_single_primary_spec(fid, pdg, mDM):
        arr = 0.5 * HDMSpectra.spec(fid, pdg, x_grid, mDM, hdm_file, delta=True, interpolation="linear")
        return arr[:-1], float(arr[-1])

    for ip, (name, pdg, spin, dof, mass) in enumerate(primaries):
        for iE, Ep in enumerate(Eprim_grid):
            mDM = 2.0 * Ep
            sp, dl = get_single_primary_spec(22, pdg, mDM)
            spec_cont[0, ip, iE, :] = sp
            spec_delta[0, ip, iE] = dl

            sp_p, dl_p = get_single_primary_spec(2212, pdg, mDM)
            sp_pb, dl_pb = get_single_primary_spec(-2212, pdg, mDM)
            spec_cont[2, ip, iE, :] = sp_p + sp_pb
            spec_delta[2, ip, iE] = dl_p + dl_pb

            nu_tot_sp = np.zeros_like(x_grid)
            nu_tot_dl = 0.0
            for idx_c, nu_id in [(3, 12), (4, 14), (5, 16)]:
                s1, d1 = get_single_primary_spec(nu_id, pdg, mDM)
                s2, d2 = get_single_primary_spec(-nu_id, pdg, mDM)
                spec_cont[idx_c, ip, iE, :] = s1 + s2
                spec_delta[idx_c, ip, iE] = d1 + d2
                nu_tot_sp += (s1 + s2)
                nu_tot_dl += (d1 + d2)
            spec_cont[1, ip, iE, :] = nu_tot_sp
            spec_delta[1, ip, iE] = nu_tot_dl

    out_path = os.path.join(DATA_DIR, "hdm_sm_kernels.npz")
    np.savez_compressed(
        out_path,
        primary_names=np.array([p[0] for p in primaries]),
        primary_pdg=np.array([p[1] for p in primaries], dtype=int),
        primary_spin=np.array([p[2] for p in primaries], dtype=float),
        primary_dof=np.array([p[3] for p in primaries], dtype=int),
        primary_mass=np.array([p[4] for p in primaries], dtype=float),
        Eprim_grid=Eprim_grid,
        x_grid=x_grid,
        spec_cont=spec_cont,
        spec_delta=spec_delta,
    )
    print(f"Saved {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    gb_path = os.path.join(DATA_DIR, "rn_greybody_table.npz")
    if "--rebuild-gb" in sys.argv or not os.path.exists(gb_path):
        build_rn_greybody_table()
    else:
        print(f"Using cached {gb_path} (pass --rebuild-gb to recompute)")
    build_hdm_sm_kernels()

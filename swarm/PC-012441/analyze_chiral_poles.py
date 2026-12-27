#!/usr/bin/env python3
"""Massless one-loop IAM pole searches, LEC sensitivity and scheme checks.

All formulas here set the meson masses to zero first except for the
explicit physical-mass LO N/D example. For near-Adler poles of the plain
IAM at positive masses see review_checks.py.
"""
import cmath
import json
from pathlib import Path

import math
import numpy as np
from scipy import optimize

import su3_chpt_iam as iam

# Exact symbolic-derived SU(3) chiral-limit coefficients (from chiral_limit_exact.py):
# t_{2,R}(s) = alpha_R * s / (16 pi F0^2)
# t_{4,R}(s) = s^2 / (pi * (16 pi F0^2)^2) * [16 pi^2 (c1 L1^r + c2 L2^r + c3 L3) + d_R
#                                             - alpha_R^2 log(-s/mu^2) - bL_R log(s/mu^2)]
CHIRAL_COEFFS = {
    "1": {
        "alpha": 3.0 / 2.0,
        "bR": 9.0 / 4.0,
        "bL": 7.0 / 8.0,
        "c1": 104.0 / 3.0,
        "c2": 16.0,
        "c3": 124.0 / 9.0,
        "d": 51.0 / 16.0,
    },
    "8_s": {
        "alpha": 3.0 / 4.0,
        "bR": 9.0 / 16.0,
        "bL": 1.0 / 16.0,
        "c1": 8.0 / 3.0,
        "c2": 16.0 / 3.0,
        "c3": 32.0 / 9.0,
        "d": 17.0 / 32.0,
    },
    "27": {
        "alpha": -1.0 / 2.0,
        "bR": 1.0 / 4.0,
        "bL": 3.0 / 8.0,
        "c1": 8.0 / 3.0,
        "c2": 16.0 / 3.0,
        "c3": 4.0 / 3.0,
        "d": 119.0 / 144.0,
    },
    "8_a": {
        "alpha": 1.0 / 4.0,
        "bR": 1.0 / 16.0,
        "bL": -1.0 / 16.0,
        "c1": -4.0 / 3.0,
        "c2": 2.0 / 3.0,
        "c3": -1.0,
        "d": 1.0 / 24.0,
    },
}

HERE = Path(__file__).resolve().parent
O_SU3 = iam.O_SU3
SHEETS = {
    "I": (0,0,0), "II": (1,0,0), "III": (1,1,0), "IV": (0,1,0),
    "V": (1,1,1), "VI": (0,1,1), "VII": (0,0,1), "VIII": (1,0,1),
}


def constant_A(L, rep):
    c = CHIRAL_COEFFS[rep]
    return c["d"] + 16*math.pi**2 * (c["c1"]*L[1] + c["c2"]*L[2] + c["c3"]*L[3])


def A_at_4piF(L, mu, F0, rep="1"):
    c = CHIRAL_COEFFS[rep]
    return constant_A(L,rep) - 2*(c["bR"]+c["bL"])*math.log(4*math.pi*F0/mu)


def angle_parameters(theta, rep="1"):
    """Return (A_R(4*pi*F0), E/F0) for z=r exp(-i theta) on V.

    Equating imaginary parts fixes r. The real equation is monotone in
    theta for the singlet and scalar octet (see solution.md, Sec. 4.2).
    """
    c = CHIRAL_COEFFS[rep]
    alpha, b = c["alpha"], c["bR"]+c["bL"]
    phase = math.pi*c["bR"]+b*theta
    r = alpha*math.sin(theta)/phase
    A = phase/math.tan(theta)+b*math.log(r)
    E_over_F = 4*math.pi*math.sqrt(r)*cmath.exp(-.5j*theta)
    return A, E_over_F


def pole_at_A(A, rep="1"):
    """Return E/F0 from the scalar equation by a real bracketing solve."""
    theta = optimize.brentq(lambda t: angle_parameters(t,rep)[0]-A,
                            1e-10, math.pi-1e-10, xtol=1e-14)
    return angle_parameters(theta,rep)[1]


def stationary_singlet():
    c = CHIRAL_COEFFS["1"]
    b = c["bR"]+c["bL"]
    def derivative(t):
        return 1/math.tan(t)-b/(math.pi*c["bR"]+b*t)-math.tan(t/2)
    t = optimize.brentq(derivative, 1e-8, math.pi-1e-8, xtol=1e-14)
    return angle_parameters(t)


def sheet_v_global_extrema(rep):
    """Unique global maxima of Re(E/F0) and |E|/F0 on Sheet V over all real LECs."""
    c = CHIRAL_COEFFS[rep]
    b = c["bR"] + c["bL"]
    assert b / (math.pi * c["bR"]) < 1.0
    t_re = optimize.brentq(lambda t: 1/math.tan(t) - b/(math.pi*c["bR"] + b*t) - math.tan(t/2),
                           1e-8, math.pi - 1e-8, xtol=1e-14)
    t_abs = optimize.brentq(lambda t: 1/math.tan(t) - b/(math.pi*c["bR"] + b*t),
                            1e-8, math.pi - 1e-8, xtol=1e-14)
    A_re, ef_re = angle_parameters(t_re, rep)
    A_abs, ef_abs = angle_parameters(t_abs, rep)
    return dict(max_Re_E_over_F0=ef_re.real, minus_Im_at_max_Re=-ef_re.imag, A_at_max_Re=A_re,
                max_abs_E_over_F0=abs(ef_abs), Re_at_max_abs=ef_abs.real,
                minus_Im_at_max_abs=-ef_abs.imag, A_at_max_abs=A_abs)


def chiral_t2_t4_irrep(s, F0, L, mu, rep, include_lhc=True):
    """Exact closed-form (t2, t4^I) for SU(3) irrep R in the exact chiral limit M0=0."""
    c = CHIRAL_COEFFS[rep]
    s = complex(s)
    t2 = c["alpha"] * s / (16.0 * math.pi * F0**2)
    A = constant_A(L, rep)
    LR = cmath.log(-s / mu**2)
    LL = cmath.log(s / mu**2) if include_lhc else 0.0
    t4 = (s**2 / (math.pi * (16.0 * math.pi * F0**2)**2)) * (A - c["bR"] * LR - c["bL"] * LL)
    return t2, t4


def chiral_iam_denom_irrep(E, F0, L, mu, rep, sheet_eps_eff=1, include_lhc=True):
    """For Im s<0, flipping all cuts adds -2i*t2 to the reduced denominator."""
    s = complex(E)**2
    t2, t4 = chiral_t2_t4_irrep(s, F0, L, mu, rep, include_lhc=include_lhc)
    sig = -1.0 if s.imag < 0 else +1.0
    return 1.0 - t4 / t2 + 2j * sheet_eps_eff * sig * t2


def find_root_2d(fn, E0):
    """Find complex root E of fn(E) = 0 starting from complex guess E0."""
    def res(xy):
        v = fn(complex(xy[0], xy[1]))
        return [v.real, v.imag]
    sol = optimize.root(res, [E0.real, E0.imag], method="hybr", tol=1e-11)
    E = complex(sol.x[0], sol.x[1])
    residual = abs(fn(E))
    # HYBR can report stagnation when already at numerical precision.
    if residual < 1e-9 and (sol.success or residual < 1e-12):
        return E
    return None


def find_all_roots_grid(fn, re_range, im_range, n_re=20, n_im=16):
    """Scan grid and polish all distinct complex roots."""
    roots = []
    res = np.linspace(re_range[0], re_range[1], n_re)
    ims = np.linspace(im_range[0], im_range[1], n_im)
    for r in res:
        for im in ims:
            rt = find_root_2d(fn, complex(r, im))
            if rt is not None and re_range[0] <= rt.real <= re_range[1] and im_range[0] <= rt.imag <= im_range[1]:
                if all(abs(rt - prev) > 1e-4 for prev in roots):
                    roots.append(rt)
    return sorted(roots, key=lambda z: (round(z.real, 5), round(z.imag, 5)))


def chiral_denom_matrix_sheet(E, F0, L, mu, sheet_eps):
    """
    Exact determinant of M_red(s) = I - T2^{-1} T4^I + 2i diag(eps_k sigma_k) T2
    at M0=0. Channel-sign choices with unequal eps mix the scalar irreps.
    """
    s = complex(E)**2
    t2_d = []
    t4_d = []
    for rep in ("1", "8_s", "27"):
        a2, a4 = chiral_t2_t4_irrep(s, F0, L, mu, rep)
        t2_d.append(a2)
        t4_d.append(a4)
    T2 = O_SU3 @ np.diag(t2_d) @ O_SU3.T
    T4 = O_SU3 @ np.diag(t4_d) @ O_SU3.T
    sig = -1.0 if s.imag < 0 else +1.0
    d_sig = np.diag([2j * eps * sig for eps in sheet_eps])
    M = np.eye(3, dtype=complex) - np.linalg.solve(T2, T4) + d_sig @ T2
    return complex(np.linalg.det(M))


def chiral_pole_residue_su3(E_pole, F0, L, mu, sheet_eps):
    """Contour integral of -16*pi*T in the irrep basis (s variable, GeV^2)."""
    sp = complex(E_pole)**2
    rad = 1e-4
    npts = 32
    res_sum = np.zeros((3, 3), dtype=complex)
    for k in range(npts):
        ang = 2.0 * math.pi * k / npts
        dz = rad * cmath.exp(1j * ang)
        s = sp + dz
        t2_d, t4_d = [], []
        for rep in ("1", "8_s", "27"):
            a2, a4 = chiral_t2_t4_irrep(s, F0, L, mu, rep)
            t2_d.append(a2)
            t4_d.append(a4)
        T2 = O_SU3 @ np.diag(t2_d) @ O_SU3.T
        T4 = O_SU3 @ np.diag(t4_d) @ O_SU3.T
        sig = -1.0 if s.imag < 0 else +1.0
        d_sig = np.diag([2j * eps * sig for eps in sheet_eps])
        T_S = T2 @ np.linalg.inv(np.eye(3, dtype=complex) - np.linalg.solve(T2, T4) + d_sig @ T2)
        res_sum += dz * (O_SU3.T @ T_S @ O_SU3)
    res_mat = res_sum / npts
    g2_mat = -16.0 * math.pi * res_mat
    return g2_mat


def irrep_bound_radius(F0, L, mu, rep, sheet_eps_eff=1):
    """Numerical majorant crossing for a decoupled massless partial wave.

    The radial bound is on |E|. Use only for a decoupled
    channel, never as an exclusion radius along a finite-mass trajectory.
    The singlet V radius quoted in the text is rounded down and separately
    verified using integer arithmetic by massless_certificate.py.
    """
    c = CHIRAL_COEFFS[rep]
    pref = mu**2 / (16.0 * math.pi**2 * F0**2 * abs(c["alpha"]))
    A = constant_A(L, rep)
    B = abs(c["bR"]) + abs(c["bL"])
    # The phase is affine in arg(s) on the lower half-plane.
    phi_lo = c["bR"] * math.pi * (1 - 2 * sheet_eps_eff) - (c["bR"] + c["bL"]) * math.pi
    phi_hi = c["bR"] * math.pi * (1 - 2 * sheet_eps_eff)
    phi_bound = max(abs(phi_lo), abs(phi_hi))
    def g(z):
        return pref * z * math.sqrt((abs(A) + B * abs(math.log(z)))**2 + phi_bound**2) - 1.0
    # Locate the first sign change on the sampled interval.
    zs = np.geomspace(1e-10, 1.0, 2000)
    vals = [g(z) for z in zs]
    for i in range(len(zs) - 1):
        if vals[i] < 0 and vals[i + 1] >= 0:
            z_min = optimize.brentq(g, zs[i], zs[i + 1], xtol=1e-14)
            return math.sqrt(z_min) * mu
    return None


def coordinates(E):
    return [E.real*1000, -E.imag*1000]


def sheet_search(F0,L,mu):
    out = {}
    for name,eps in SHEETS.items():
        fn = lambda E: chiral_denom_matrix_sheet(E,F0,L,mu,eps)
        poles = find_all_roots_grid(fn, (.001,1.200), (-.700,-.001), 16,12)
        rows = []
        for pole in poles:
            g2 = chiral_pole_residue_su3(pole,F0,L,mu,eps)
            norms = np.abs(np.diag(g2))
            fractions = norms / norms.sum()
            rows.append(dict(m_MeV=pole.real*1000, halfG_MeV=-pole.imag*1000,
                             g2_abs=norms.tolist(), fracs=fractions.tolist(),
                             dom=("1","8_s","27")[np.argmax(norms)],
                             residual=abs(fn(pole))))
        out[str(eps)] = rows
        print(f"  {name:4s} {eps}  {[f'{z*1000:.4f}' for z in poles]} MeV")
    return out


def central_poles(F0,L,mu):
    """Independent complex roots and angular checks for each central set."""
    data = {}
    for rep,key,seed in [("1","1_V",.312-.145j),("8_s","8s_V",.42-.325j),
                         ("8_a","8a_III",.68-.13j)]:
        root = find_root_2d(lambda E: chiral_iam_denom_irrep(E,F0,L,mu,rep), seed*F0/.08)
        assert root is not None
        data[key] = coordinates(root)
        if rep in ("1","8_s"):
            a = A_at_4piF(L,mu,F0,rep)
            assert abs(root - F0*pole_at_A(a,rep)) < 1e-10
    r2 = find_root_2d(lambda E: chiral_denom_matrix_sheet(E,F0,L,mu,SHEETS["II"]),
                      (.415-.218j)*F0/.08)
    assert r2 is not None and r2.real > 0 and r2.imag < 0
    data.update(II_light=coordinates(r2), A1_770=constant_A(L,"1"),
                A1_4piF0=A_at_4piF(L,mu,F0))
    return data


def mc_singlet(name, N, rng, F0=.080):
    """Independent normal input draws with a bracketed solve for every draw."""
    d = iam.LEC_SETS[name]
    energies = []
    worst = 0.
    for _ in range(N):
        L = {i:d["L"][i]+rng.normal(0.,d["dL"][i]) for i in (1,2,3)}
        pole = F0*pole_at_A(A_at_4piF(L,d["mu"],F0))
        worst = max(worst, abs(chiral_iam_denom_irrep(pole,F0,L,d["mu"],"1")))
        energies.append(pole*1000)
    assert worst < 1e-10
    es = np.asarray(energies)
    q = lambda x: np.percentile(x,[16,50,84]).tolist()
    return dict(found=len(es), m_16_50_84=q(es.real), hG_16_50_84=q(-es.imag),
                m_min=es.real.min(), absE_min=abs(es).min(), max_residual=worst)


def nd_chiral_pole(a, rep, F0=.080, mu=1.):
    """Illustrative LO N/D, not a reproduction of the Oller-Oset fit."""
    def denom(E):
        s = complex(E)**2
        t2 = CHIRAL_COEFFS[rep]["alpha"]*s/(16*math.pi*F0**2)
        lr = cmath.log(-s/mu**2) - (2j*math.pi if s.imag < 0 else 0.)
        return 1/t2 + (a+lr)/math.pi
    root = find_root_2d(denom, .32-.15j if rep=="1" else .45-.25j)
    assert root is not None and root.imag < 0
    return root


def nd_physical_pole(a, mu=1.):
    """LO test using the physical eta mass (not the IAM GMO trajectory)."""
    m, k, h, f = (.13957,.4957,.54745,.0924)
    L = iam.LEC_SETS["GNP02_fit"]["L"]
    def denom(E):
        s = E**2
        T2,_ = iam.T2_T4_matrix_I0J0(s,m,k,h,f,L,.770,n_gl=8)
        G = [(a+2+math.log(M**2/mu**2))/(16*math.pi**2) - iam.jbar_equal(s,M)
             for M in (m,k,h)]
        G[0] += 2j*iam.sigma_pq(s,m,m)/(16*math.pi)
        return np.linalg.det(np.eye(3) + 16*math.pi*T2 @ np.diag(G))
    return find_root_2d(denom,.46-.25j)


def schemes(F0,L,mu):
    out = {}
    for rep in ("1","8_s"):
        d = {}
        for scale in (mu,4*math.pi*F0):
            Ls = iam.run_L(L,mu,scale)
            r = find_root_2d(lambda E: chiral_iam_denom_irrep(
                E,F0,Ls,scale,rep,include_lhc=False),
                .325-.165j if rep=="1" else .43-.33j)
            d["no_LHC_at_"+str(scale)] = coordinates(r)
        d["K_matrix"] = coordinates((1-1j)*F0*math.sqrt(8*math.pi/CHIRAL_COEFFS[rep]["alpha"]))
        d["nd"] = {str(a):coordinates(nd_chiral_pole(a,rep,F0))
                   for a in (-.5,-1.,-1.3,-1.5,-2.,-2.5,-3.)}
        out[rep] = d
    out["ND_physical_II"] = {str(a):coordinates(nd_physical_pole(a))
                             for a in (-1.,-1.5,-2.,-2.5)}
    return out


def main():
    F0 = .080
    L = iam.LEC_SETS["GNP02_fit"]["L"]
    mu = .770
    print("Massless IAM at GNP02, F0=80 MeV. Rectangle [1,1200] x [-700,-1] MeV.")
    out = dict(all_sheets_GNP02_F0_80=sheet_search(F0,L,mu))
    out["majorant_crossing_MeV"] = {
        rep:1000*irrep_bound_radius(F0,L,mu,rep) for rep in CHIRAL_COEFFS}
    out["lec_sets_F0_80"] = {}
    for name,d in iam.LEC_SETS.items():
        row = central_poles(F0,d["L"],d["mu"])
        out["lec_sets_F0_80"][name] = row
        print(name,row)

    out["F0_scan_GNP02"] = {str(f):central_poles(f/1000,L,mu)
                            for f in (67,70,73,80,81,86,92.4)}
    # Among L1..3, MRE20 Table X gives 2L1-L2 and L3. These are auxiliary
    # illustrative inputs, excluded from the ten-set ranges.
    out["MRE20_FitIV_L2_scan_1e3"] = {}
    for l2 in (.70,.90,1.10,1.21,1.30,1.50):
        Ls = {1:(.36+l2)*.5e-3,2:l2*1e-3,3:-3.44e-3}
        out["MRE20_FitIV_L2_scan_1e3"][str(l2)] = central_poles(F0,Ls,mu)
    rng = np.random.default_rng(42)
    out["mc_F0_80"] = {name:mc_singlet(name,1000,rng)
                       for name in ("GNP02_fit","GNP02_ChPT","BE14_p4","BE14_p6")}
    out["schemes_F0_80"] = schemes(F0,L,mu)
    out["singlet_extreme_A_4piF0"] = {str(a):coordinates(F0*pole_at_A(a))
                                     for a in (-100,-50,0,50,100,500)}
    print("Scheme tests",out["schemes_F0_80"])
    (HERE/"chiral_poles_summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

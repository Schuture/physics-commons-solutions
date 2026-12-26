#!/usr/bin/env python3
"""Independent numerical checks of the two revisions, using only mpmath.

Uses the corrected decimal couplings (including the printed table), not the
effective ratios used to parametrize the main computation. No calculation
or parameter conversion is imported from the main verifier.
"""
import json
import re
from decimal import Decimal
from pathlib import Path

import mpmath as mp


def close(actual, reference, name, tol="3e-14", absolute="1e-44"):
    error = abs(actual - reference)
    if not mp.isfinite(error) or error > mp.mpf(absolute) + mp.mpf(tol) * abs(reference):
        raise AssertionError(f"{name}: {actual} vs {reference}")


def eta(tau):
    # Euler's pentagonal series instead of an eta product.
    q = mp.exp(2j * mp.pi * tau)
    return mp.exp(1j * mp.pi * tau / 12) * sum(
        (-1 if n % 2 else 1) * q**(n*(3*n - 1)//2) for n in range(-10, 11))


def matrices(tau, p, y):
    # x = theta_3(2 tau)^2, z = theta_2(2 tau)^2.  Sum exponentials
    # directly so there are no fractional powers of a complex nome.
    def theta(offset):
        return sum(mp.exp(2j*mp.pi*tau*(n + offset)**2) for n in range(-10, 11))

    a, b = theta(0), theta(mp.mpf("0.5"))
    x, w, z = a**2, mp.sqrt(2)*a*b, b**2
    # Use eta and a Lambert series for the two scalar forms.
    h = 2 * mp.sqrt(2) * eta(tau)**6
    q = mp.exp(2j * mp.pi * tau)
    e = 1 + 240 * sum(n**3*q**n / (1 - q**n) for n in range(1, 55))
    # P has already been applied to the triplets in these rows.
    r1 = mp.matrix([[z, -w, x]])
    r2 = mp.matrix([[x*w, (x**2 - z**2)/2, -w*z]])
    r3 = mp.matrix([[z*(5*x**2-z**2), -2*w*(x**2+z**2), x*(5*z**2-x**2)]]) / 5
    r3b = mp.matrix([[x*(x**2+3*z**2), 4*x*w*z, z*(3*x**2+z**2)]])
    r4 = mp.matrix([[x*w*(x**2+7*z**2), z**4-x**4, -w*z*(7*x**2+z**2)]])

    def stack(*rows):
        return mp.matrix([[r[0, j] for j in range(3)] for r in rows])

    U = stack(mp.sqrt(y)*r1,
              y**mp.mpf("2.5")*(p["bu1_over_au"]*e*r1 + p["bu2_over_au"]*h*r2),
              y**3*p["gu_over_au"]*h*r3)
    D = stack(y*r2, y**2*p["bd_over_ad"]*r4,
              y**3*(p["gd1_over_ad"]*e*r2 + p["gd2_over_ad"]*h*r3b))
    return p["au"]*U, p["ad"]*D


def printed_parameters():
    """Read the eight entries in the middle column of the Section 5.4 table."""
    text = Path(__file__).with_name("solution.md").read_text()
    part = text.split("### 5.4 ", 1)[1].split("### 5.5 ", 1)[0]
    table = part.split("| Coefficient |", 1)[1].split("\n\n", 1)[0]
    rows = table.splitlines()[2:]
    keys = ("au", "bu1_over_au", "bu2_over_au", "gu_over_au",
            "ad", "bd_over_ad", "gd1_over_ad", "gd2_over_ad")
    if len(rows) != len(keys):
        raise AssertionError("Section 5.4 coupling table")
    p = {name: mp.mpf(row.split("|")[2].strip().strip("$")) for name, row in zip(keys, rows)}
    coord = re.search(r"\\tau_\*=([-0-9.]+)\+([0-9.]+)", part)
    t = mp.mpc(*coord.groups())
    # Check the effective column separately, including the two scales.
    for key, row, power in zip(keys, rows, (1, 4, 4, 5, 2, 2, 4, 4)):
        value = mp.mpf(row.split("|")[3].strip().strip("$"))
        close(p[key]*mp.sqrt((2*t.imag)**power), value, "effective " + key, "1e-15")
    return t, p


def check_printed_tables(data):
    """Compare the convergence, threshold and scan tables to the stored numbers.

    Allow half a unit in the last displayed digit, with a separate absolute
    tolerance for the analytically zero entries.
    """
    text = Path(__file__).with_name("solution.md").read_text()
    tables = re.findall(r"(?m)(?:^\|.*\|\n){3,}", text)
    rad = data["radiative_and_UV_audit"]
    checks = (
        ("| Decimal digits |", data["convergence_table"], 0,
         ("dps", "N_terms", "rel_err_det_identity", "rel_err_det_vs_ref",
          "rel_err_J_vs_ref", "abs_err_delta_deg_vs_ref")),
        ("| Point |", rad["sugra_tau_bf_ReS2"] + rad["comparison_KY48"]["rows"], 1,
         ("B_tilde_h", "delta_GS", "B_tilde_3", "abs_Ft_over_FS", "dth_tree",
          "dth_KL_tau_only", "dth_KL_both_F")),
        ("| $\\mathrm{Im}", rad["cusp_decoupling_Bh_m12_dGS_m15_B3_12"], 0,
         ("Im_tau", "abs_q", "eps_N16", "abs_Ft_over_FS", "dth_tree", "dth_KL_tau_only")),
    )
    for header, records, skip, keys in checks:
        table, = [s for s in tables if s.startswith(header)]
        for line, record in zip(table.splitlines()[2:], records, strict=True):
            cells = line.split("|")[1+skip:-1]
            for cell, key in zip(cells, keys, strict=True):
                val = Decimal(cell.strip().strip("$").replace("−", "-"))
                eps = Decimal("0.5").scaleb(val.as_tuple().exponent) if val else Decimal("1e-44")
                if abs(val - Decimal(str(record[key]))) > eps:
                    raise AssertionError(f"table {header}, {key}: {val} vs {record[key]}")
    print("Printed convergence, threshold and scan values agree with the data.")


def check_flavor(data, t, p, printed=False):
    y = 2*t.imag
    U, D = matrices(t, p, y)
    # Direct SVD returns descending singular values and V^dagger.
    _, su, Ru = mp.svd_c(U)
    _, sd, Rd = mp.svd_c(D)
    product = Ru * Rd.H
    V = mp.matrix([[product[2-i, 2-j] for j in range(3)] for i in range(3)])
    mass_tol = "1e-17" if printed else "1e-28"
    close(1740*su[0]/mp.sqrt(101), mp.mpf("87.5"), "mt", mass_tol)
    close(174*sd[0]/mp.sqrt(101), mp.mpf("0.97"), "mb", mass_tol)
    for key, s in (("physical_Yukawas_su", su), ("physical_Yukawas_sd", sd)):
        for i in range(3):
            close(s[2-i], data[key][i], key)
    # J from the commutator, with the positive product of squared-mass gaps.
    def gaps(s):
        return mp.fprod(s[i]**2 - s[j]**2 for i, j in ((0, 1), (0, 2), (1, 2)))

    A, B = U.H * U, D.H * D
    J = mp.det(A*B - B*A).imag / (2 * gaps(su) * gaps(sd))
    quartet = V[0, 1] * V[1, 2] * mp.conj(V[0, 2] * V[1, 1])
    close(J, quartet.imag, "commutator vs CKM", "1e-39")
    close(J, data["J_CP"], "J")
    u, v, w = abs(V[0, 1])**2, abs(V[0, 2])**2, abs(V[1, 2])**2
    # In the standard convention this sum is a positive multiple of exp(i delta).
    delta_pi = mp.arg(quartet + u*v*w / (1-v)) / mp.pi
    obs = [su[2]/su[1], su[1]/su[0], sd[2]/sd[1], sd[1]/sd[0],
           u/(1-v), v, w/(1-v), delta_pi]
    for x, z in zip(obs, data["obs_2505_Table1"]):
        close(x, z, "dimensionless observable")
    chi2 = sum(((x - mu) / sigma)**2 for x, mu, sigma in
               zip(obs, data["target_2505_Table1"], data["sigma_2505_Table1"]))
    close(chi2, data["chi2_mp50"], "chi-square", "1e-7" if printed else "1e-13")
    close(delta_pi*180, data["delta_CKM_deg"], "CKM phase")
    coeff = (mp.mpf(288)**2/5 * (p["au"]*p["ad"])**3
             * p["bu2_over_au"]*p["gu_over_au"]*p["bd_over_ad"]*p["gd2_over_ad"])
    if coeff <= 0:
        raise AssertionError("determinant sign")
    close(mp.det(U) * mp.det(D) / (y**12 * eta(t)**48 * coeff), 1, "determinant", "1e-45")
    for M, cp in zip((U, D), matrices(-mp.conj(t), p, y)):
        close(mp.norm(cp - M.conjugate()), 0, "CP reflection")
    # Normalization removes |ct+d|^k from each row. The common right
    # rotation of U and D preserves their relative left-handed mixing.
    a, b = mp.mpf("0.5"), 1/mp.sqrt(2)
    qs = -mp.matrix([[a, b, a], [b, 0, -b], [a, -b, a]])
    qt = mp.diag([-1j, 1, 1j])
    for image, phase, Q in ((-1/t, t/abs(t), qs), (t+1, 1, qt)):
        moved = matrices(image, p, 2*image.imag)
        for original, transformed, weights, twists in (
                (U, moved[0], (1, 5, 6), (9, 9, 6)),
                (D, moved[1], (2, 4, 6), (0, 0, 0))):
            phases = mp.diag([phase**k * (1j)**(-n//3) for k, n in zip(weights, twists)])
            close(mp.norm(transformed - phases*original*Q.H), 0, "canonical S,T covariance")
    source = "Printed couplings" if printed else "Stored decimals"
    print(source + " passed the canonical SVD and CKM commutator checks.")
    print("chi^2 =", mp.nstr(chi2, 9), "  J =", mp.nstr(J, 9), "  delta [deg] =", mp.nstr(delta_pi*180, 10))


def check_threshold(t, row, K_Y):
    b, B, delta = (row[k] for k in ("B_tilde_h", "B_tilde_3", "delta_GS"))
    if (row["K_Y"] != K_Y or row["C_h"] != 3 or B - delta != K_Y + 3
            or b - delta != 3 or B % 12 or b % 12 or K_Y - B + b != 0):
        raise AssertionError("anomaly or divisor check")
    # Obtain K_{I Jbar} by differentiating K(s=Re S, v=Im tau) in real variables.
    x = (mp.mpf(2), t.imag)

    def K(s, v):
        return -mp.log(2*s - delta*mp.log(2*v)/(8*mp.pi**2)) - mp.log(2*v)

    ks = mp.diff(K, x, (1, 0)) / 2
    kt = -1j * mp.diff(K, x, (0, 1)) / 2
    kss = mp.diff(K, x, (2, 0)) / 4
    kst = 1j * mp.diff(K, x, (1, 1)) / 4
    ktt = mp.diff(K, x, (0, 2)) / 4
    dln = mp.diff(eta, t) / eta(t)
    gs, gt = ks - 8*mp.pi**2/3, kt - 2*b*dln/3
    discr = kss*ktt - abs(kst)**2
    if discr <= 0:
        raise AssertionError("kinetic matrix")
    fs = mp.conj((gs*ktt - gt*kst) / discr)
    ft = mp.conj((gt*kss - gs*mp.conj(kst)) / discr)
    tree = fs + B * ft * dln / (4*mp.pi**2)
    partial = tree - ft * (-3*kt + 1j*(K_Y + 6)/(2*t.imag)) / (8*mp.pi**2)
    kl = partial + 3*ks*fs / (8*mp.pi**2)
    close(abs(ft/fs), row["abs_Ft_over_FS"], "auxiliary ratio")
    close(3*mp.arg(-tree), row["dth_tree"], "tree")
    close(3*mp.arg(-partial), row["dth_KL_tau_only"], "tau-only")
    close(3*mp.arg(-kl), 0, "both derivatives")
    close(3*mp.arg(-kl), row["dth_KL_both_F"], "stored KL")

    # Differentiate the modular-invariant real coupling in Section 6.2. This
    # uses only Y and y |eta|^4, independently of the Kähler-connection split.
    def coupling(s, u, v):
        y = 2*v
        Y = 2*s - delta*mp.log(y)/(8*mp.pi**2)
        return Y/2 + (B*mp.log(y*abs(eta(mp.mpc(u, v)))**4) - 3*mp.log(Y))/(16*mp.pi**2)

    coords = (x[0], t.real, t.imag)
    ds, dx, dy = [mp.diff(coupling, coords, k) for k in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    close(fs*ds + ft*(dx - 1j*dy), kl, "invariant gauge coupling derivative", "1e-45")
    if "modular_S_image" in row:
        image = row["modular_S_image"]
        a = delta/(8*mp.pi**2)
        ts, ss = -1/t, x[0] - a*mp.log(abs(t))
        fs2, ft2 = fs - a*ft/t, ft/t**2
        close(coupling(ss, ts.real, ts.imag), coupling(*coords), "S invariance", "1e-45")
        close(mp.mpc(*image["tau"]), ts, "modular image")
        close(image["Re_S"], ss, "transformed Re S")
        tree2 = fs2 + B*ft2*mp.diff(eta, ts)/(4*mp.pi**2 * eta(ts))
        kt2 = -1j * mp.diff(K, (ss, ts.imag), (0, 1)) / 2
        part2 = tree2 - ft2 * (-3*kt2 + 1j*(K_Y + 6)/(2*ts.imag)) / (8*mp.pi**2)
        close(3*mp.arg(-tree2), image["dth_tree"], "transformed tree")
        close(3*mp.arg(-part2), image["dth_KL_tau_only"], "transformed partial")
        close(image["dth_KL_both_F"], 0, "transformed KL")
    # Check the holomorphic phase including all three local condensate branches.
    f3 = x[0] + B*mp.log(eta(t))/(4*mp.pi**2)
    fh = x[0] + b*mp.log(eta(t))/(4*mp.pi**2)
    close(f3.real, row["Re_f3"], "Re f3")
    close(fh.real, row["Re_fh"], "Re fh")
    # Track the branch label under T and S, including the dilaton shift.
    def condensate(s, z, j):
        return mp.exp(-8*mp.pi**2*s/3 + 2j*mp.pi*j/3) * eta(z)**(-2*b//3)

    transformed_s = x[0] - delta*mp.log(t)/(8*mp.pi**2)
    for j in range(3):
        W = mp.exp(-8*mp.pi**2*fh/3 + 2j*mp.pi*j/3)
        close(mp.exp(-8*mp.pi**2*f3) * eta(t)**(2*K_Y) / W**3, 1, "A_SG", "1e-45")
        W_T = condensate(x[0], t+1, j)
        close(W_T / condensate(x[0], t, (j - b//12) % 3), 1, "T branch", "1e-45")
        close(t * condensate(transformed_s, -1/t, j) / W, 1, "S branch", "1e-45")
    ratio = 2*f3.real*ft/tree
    # Rotate to the aligned mass phase at fixed modulus.
    aligned = ratio * mp.exp(1j*mp.arg(-tree))
    return ratio, abs(ft/(2*t.imag))**2, aligned


def check_loops(t, p, row, ratio, split, aligned):
    # Differentiate theta-series matrices with mpmath's working-precision
    # extension. The kinetic factors and superpotential coefficients stay fixed.
    y = 2*t.imag
    U, D = matrices(t, p, y)
    du, dd = (mp.diff(lambda z: matrices(z, p, y)[i], t) for i in (0, 1))

    def tr(matrix):
        return sum(matrix[i, i] for i in range(3))

    a = tr(mp.diag([1, 5, 6])*du*U**-1)
    b = tr(mp.diag([2, 4, 6])*dd*D**-1)
    c = tr(U.H*U*D**-1*dd)
    for key, val in (("wtr_u", a), ("wtr_d", b), ("rg_tr_Qspace", c), ("Ft_over_M3_tree", ratio)):
        close(val, mp.mpc(*row[key]), key)
    close(split, row["dm2_over_m32sq_per_k"], "splitting")
    norm = mp.mpf("0.04")/(3*mp.pi)
    e1 = norm*split*abs(mp.im(ratio*(a+b)))
    e2 = norm*2/mp.pi**2*abs(mp.im(ratio*c))
    close(e1, row["est_1loop_nondeg_weight"], "splitting insertion")
    close(e2, row["est_2loop_RG_YuDagYu"], "RG insertion")
    print("Individual insertions:", mp.nstr(e1, 8), mp.nstr(e2, 8))

    # Test the row identities with the independent theta and pentagonal
    # series. Differentiate the metric factors in real coordinates.
    def connection(M, deriv, weights):
        diag = deriv * M**-1
        for i, k in enumerate(weights):
            close(diag[i, i], 2*k*mp.diff(eta, t)/eta(t), "row identity", "1e-43")
        log_z = [-0.5j*mp.diff(lambda v: mp.log((2*v)**(-k)), t.imag)
                 for k in weights]
        return deriv - mp.diag(log_z)*M

    gu = connection(U, du, [1, 5, 6])
    gd = connection(D, dd, [2, 4, 6])
    weighted = tr(mp.diag([1, 5, 6])*gu*U**-1 + mp.diag([2, 4, 6])*gd*D**-1)
    rg = tr(U.H*U*D**-1*gd)
    conn = row["connection_check"]
    for key, val in (("r_parallel", aligned), ("weighted_trace_sum", weighted),
                     ("rg_trace", rg)):
        close(val, mp.mpc(*conn[key]), key)
    close(mp.im(aligned*weighted), 0, "aligned splitting contraction")
    close(conn["split_insertion_abs_residual"], 0, "finite-difference residual", absolute="1e-28")
    rg_est = norm*2/mp.pi**2 * abs(mp.im(aligned*rg))
    close(rg_est, conn["rg_insertion_abs"], "aligned RG insertion")
    print("With metric connection and aligned phase: split = 0, RG =", mp.nstr(rg_est, 8))


def main():
    mp.mp.dps = 75
    data = json.loads(Path(__file__).with_name("results_data.json").read_text(), parse_float=mp.mpf)
    fit = data["S4p_benchmark"]
    inputs = fit["input_decimals"]
    t = mp.mpc(*inputs["tau"])
    p = {k: mp.mpf(v) for k, v in inputs.items() if k != "tau"}
    for key, val in p.items():
        close(val, fit[key], key)
    check_flavor(fit, t, p)
    check_flavor(fit, *printed_parameters(), printed=True)
    check_printed_tables(data)
    rad = data["radiative_and_UV_audit"]
    for row in rad["sugra_tau_bf_ReS2"]:
        check_threshold(t, row, 24)
    other = rad["comparison_KY48"]
    for row in other["rows"]:
        check_threshold(mp.mpc(*other["tau"]), row, 48)
    scan = rad["cusp_decoupling_Bh_m12_dGS_m15_B3_12"]
    if [row["Im_tau"]*2 for row in scan] != list(range(2, 12)):
        raise AssertionError("scan grid")
    for row in scan:
        tscan = mp.mpc("0.25", row["Im_tau"])
        if row["B_tilde_h"] != -12:
            raise AssertionError("hidden threshold changed in scan")
        _, split, _ = check_threshold(tscan, row, 24)
        close(split, row["dm2_over_m32sq_per_k"], "scan splitting")
        close(mp.exp(-2*mp.pi*tscan.imag), row["abs_q"], "scan nome")
        close(mp.exp(-mp.pi*tscan.imag/8), row["eps_N16"], "scan epsilon")
    print("Color and hidden anomaly tests, branch phases and all scan points passed.")
    loop = rad["loop_Ftau_Bh_m12_dGS_m15_B3_12"]
    base = next(row for row in rad["sugra_tau_bf_ReS2"] if row["B_tilde_h"] == -12)
    check_loops(t, p, loop, *check_threshold(t, base, 24))


if __name__ == "__main__":
    main()

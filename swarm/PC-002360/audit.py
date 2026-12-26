#!/usr/bin/env python3
"""Independent numerical checks for the three review questions.

No imports from the production calculation. Only fit_input.json supplies
fit parameters. results_data.json supplies the numbers to compare with.
Use python3 audit.py after verify_nb_uv.py. Requires mpmath, NumPy, SciPy.
"""

from pathlib import Path
import json
import math
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from determinant_bound import check_inputs, rational_bounds

mp.mp.dps = 60
root = Path(__file__).resolve().parent
fit = json.loads((root / "fit_input.json").read_text(), parse_float=mp.mpf)
reported = json.loads((root / "results_data.json").read_text())
mu, md = mp.matrix(fit["m_u"]), mp.matrix(fit["m_d"])
f1, f2 = mp.matrix(fit["f1"]).T, mp.matrix(fit["f2"]).T
vp = mp.mpf("174.1") / mp.sqrt(2)
Y = (mu + md) / (2 * vp)
M = mp.mpf
mg, mc, v0 = M("1e16"), M("3e16"), M("3e9")
loop = 16 * mp.pi**2


def agree(x, y, rel=1.0e-10, ab=0.0):
    if not math.isclose(float(x), float(y), rel_tol=rel, abs_tol=ab):
        raise AssertionError((x, y))


def running():
    """Obtain the sum of the three threshold logs from one determinant."""
    a0 = 1 / M(".1180") + (7 * mp.log(mg / M("91.1876")) - M(19) / 3 * mp.log(mc / mg)) / (2 * mp.pi)
    log_de = mp.log(mg**2 / (M("1.964e4") * M("1.964e8")))
    delta = 2 / (3 * mp.pi) * mp.log(abs(mp.det(Y)))
    old = a0 - 8 / (3 * mp.pi) * log_de
    review = old + delta
    common = a0 - 4 / (3 * mp.pi) * log_de + delta
    R = reported["rg_running"]
    for name, value in (("original", old), ("old_DE_plus_X", review), ("four_each_common_plus_X", common)):
        agree(value, R[name]["inv_alpha_c"])
    s = mp.eigsy(Y.T * Y, eigvals_only=True)
    for i in range(3):
        agree(mp.sqrt(s[i]) * mg, reported["colored_spectrum"]["X_masses_GeV"][i])
    # With g5^2 = g4^2 * 2 pi/Mc, the unit-factor crossing is pi Mc a6/2.
    cutoff = mp.pi * mc * review / 2
    agree(cutoff, R["working_cutoff_GeV"])
    return (
        cutoff,
        a0,
        dict(
            delta_from_log_det=float(delta),
            old_plus_X=float(review),
            four_each_common=float(common),
            Lambda=float(cutoff),
        ),
    )


def vacuum(scale, cutoff):
    """Solve Cartesian field equations, then diagonalize the 6x6 Hessian.

    The equations are the three derivatives of V with respect to the
    conjugate fields, in dimensionless units. rho is real at the root.
    """
    eps = scale / cutoff

    def derivatives(a1, a2, b1, b2, r1, r2):
        a, b, r = mp.mpc(a1, a2), mp.mpc(b1, b2), mp.mpc(r1, r2)
        x, y, z = abs(a) ** 2, abs(b) ** 2, abs(r) ** 2
        t = a.conjugate() * b
        ga = (
            (-M("1.44") + x + M(".4") * y + M(".002") * z) * a
            - M(".15") * b
            + M(".7") * t * b
            + M(".05") * (2 * t.real * a + (x - y) * b)
            + eps * r.conjugate() ** 4
        )
        gb = (
            (-1 + y + M(".4") * x + M(".002") * z) * b
            - M(".15") * a
            + M(".7") * t.conjugate() * a
            + M(".05") * (-2 * t.real * b + (x - y) * a)
            - M(".7") * eps * r.conjugate() ** 4
        )
        gr = (-M(".0104") + M(".8") * z + M(".002") * (x + y)) * r + 4 * eps * (
            a - M(".7") * b
        ).conjugate() * r.conjugate() ** 3
        return [ga.real, ga.imag, gb.real, gb.imag, gr.real, gr.imag]

    guess = (-1.15, -0.76, 0.63, -1.09, 0.0655)

    # Replace the almost flat phase equation by the imaginary rho
    # equation divided by -4 eps r^3. Check all six original equations.
    def independent(*x):
        eq = derivatives(*x, 0)[:5]
        eq[1] = x[1] - M(".7") * x[3]
        return eq

    point = list(mp.findroot(independent, guess, tol=M("1e-51"))) + [M(0)]
    assert max(map(abs, derivatives(*point))) < M("1e-42")
    # The derivatives are polynomials of degree at most four. A centered
    # five-point derivative is exact for these polynomials in real arithmetic.
    H = mp.matrix(6)
    for j in range(6):
        h = M(".001")
        for offset, num in [(-2, 1), (-1, -8), (1, 8), (2, -1)]:
            perturbed = point.copy()
            perturbed[j] += offset * h
            H[:, j] += mp.matrix(derivatives(*perturbed)) * num / (12 * h)
    assert mp.norm(H - H.T) < M("1e-40")
    eig, modes = mp.eigsy(H)
    assert abs(eig[0]) < M("1e-38") and eig[1] > 0
    u = mp.matrix(point) * scale * mp.sqrt(2)
    return (
        mp.mpc(point[0], point[1]) * scale,
        mp.mpc(point[2], point[3]) * scale,
        point[4] * scale,
        u,
        eig[1:, :] * scale**2,
        modes[:, 1:],
    )


def mass_matrix(m, b, mass):
    a = mp.matrix(4)
    a[:3, :3] = m
    a[3, :3] = b
    a[3, 3] = mass
    return a


def full_spectrum(vac, a0):
    e1, e2, r, _, s, _ = vac
    for i in range(5):
        agree(s[i], reported["potential"]["physical_masses2_GeV2"][i])
    rdata = reported["portal_matching"]
    for j, c in enumerate(("1.44", "1", ".15", ".0104")):
        agree(M(c) * v0**2 / (2 * mg**2 + 2 * vp**2), rdata["fractional_residual"][j])
    B, m = f1 * e1 + f2 * e2, r * M("1e-4")
    mats = [mass_matrix(a, sign * B, m) for a, sign in ((mu, 1), (md, -1), (mg * Y, 1), (mg * Y, -1))]
    eigen = [mp.eighe(a * a.H) for a in mats]
    masses = [[mp.sqrt(t) for t in eig] for eig, _ in eigen]
    # All the heavy masses, with only the six ordinary light quarks removed.
    triplets = [masses[0][-1], masses[1][-1]] + masses[2] + masses[3] + [r] * 4
    assert len(triplets) == 14
    inv = a0 - mp.fsum(mp.log(mg / t) for t in triplets) / (3 * mp.pi)
    R = reported["rg_running"]["physical"]
    agree(inv, R["inv_alpha_c"])
    for mult, label in [(2, "2piR"), (1, "piR")]:
        length = mult * mp.pi / mc
        m5 = mp.root(M("2.435e18") ** 2 / length, 3)
        eps = 6 * (4 * mp.pi / inv) * length * m5 / (24 * mp.pi**3)
        agree(eps, R["factor_" + label])
        agree(m5 / eps, R["crossing_" + label + "_GeV"])
    V = eigen[0][1][:3, :3].H * eigen[1][1][:3, :3]
    jac = (V[0, 1] * V[1, 2] * V[0, 2].conjugate() * V[1, 1].conjugate()).imag
    gamma = mp.arg(-V[0, 0] * V[0, 2].conjugate() / (V[1, 0] * V[1, 2].conjugate()))
    agree(jac, reported["ckm_matching"]["J_CKM"], 5.0e-8)
    agree(gamma, reported["ckm_matching"]["gamma_CKM_rad"], 5.0e-8)
    assert abs(mp.arg(mp.fprod(mp.det(a) for a in mats))) < M("1e-40")
    return (
        mats,
        eigen,
        inv,
        dict(physical_inv_alpha=float(inv), J=float(jac), gamma=float(gamma), m_a=float(mp.sqrt(s[0]))),
    )


def trace(m):
    return mp.fsum(m[j, j] for j in range(m.rows))


def loop_audit(vac, mats, eigen, scale=v0, fscale=1, check=True):
    """Full 4x4 traces in a LEFT mass eigenbasis, with partial fractions."""
    _, _, r, u, s, U = vac
    pure = M(0)
    rows = mp.matrix(4, 4)
    for k, mat in enumerate(mats):
        vev, h2 = (vp, M(125) ** 2) if k < 2 else (mg, mg**2)
        H = mp.matrix(4)
        H[:3, :3] = mat[:3, :3] / (2 * vev)
        inv = mat**-1
        t, left = eigen[k]
        for a in range(5):

            def weight(m):
                return mp.fsum(
                    x * mp.log(x) / ((x - y) * (x - z))
                    for x, y, z in [(m, s[a], h2), (s[a], h2, m), (h2, m, s[a])]
                )

            def b0(m):
                return 1 - (m * mp.log(m / scale**2) - s[a] * mp.log(s[a] / scale**2)) / (m - s[a])

            G = mp.matrix(4)
            G[3, :3] = (
                ((U[0, a] + 1j * U[1, a]) * f1 + (U[2, a] + 1j * U[3, a]) * f2)
                * ((-1) ** k)
                * fscale
                / mp.sqrt(2)
            )
            G[3, 3] = (U[4, a] + 1j * U[5, a]) * mat[3, 3] / (r * mp.sqrt(2))
            W = mat.H * left * mp.diag([weight(v) for v in t]) * left.H
            Z = mat.H * left * mp.diag([b0(v) for v in t]) * left.H
            im = trace(inv * (H * W * G + G * W * H)).imag / loop
            pure -= trace(inv * G * Z * G).imag / loop
            pure -= ((U[4, a] - 1j * U[5, a]) ** 2 / 2 * b0(r**2)).imag / loop
            factors = [
                U[0, a] * u[0] + U[1, a] * u[1],
                U[2, a] * u[2] + U[3, a] * u[3],
                U[0, a] * u[2] + U[1, a] * u[3] + U[2, a] * u[0] + U[3, a] * u[1],
                U[4, a] * u[4],
            ]
            for j in range(4):
                rows[k, j] += 2 * vev * factors[j] * im
    sums = [mp.fsum(rows[:, j]) for j in range(4)]
    bench34 = ((rows[2, :] + rows[3, :]) * mp.matrix([1, M(".8"), M(".5"), 0]))[0]
    if not check:
        return sums, pure
    ref = reported["loops"]
    for x, y in zip(sums, ref["neutral"]["total_portal"]):
        agree(x, y, 1.0e-8, 1.0e-25)
    agree(bench34, ref["neutral_portal_34_bench"], 1.0e-8)
    agree(pure, ref["neutral"]["pure_total"], 1.0e-7)
    return (
        np.array(sums, float),
        float(pure),
        dict(per_gamma=list(map(float, sums)), pure_singlet=float(pure), portal_34_bench=float(bench34)),
    )


def mixed_scalar_check(vac, mats, eigen, portal, scale=v0, fscale=1):
    """Unexpanded neutral-scalar mixing in a retuned local Hessian.

    Keep the low-energy singlet Hessian and light radial mass fixed by
    Schur matching at zero momentum. This tests the mixing approximation
    under one explicit retuning, not the stability of a full potential.
    """
    _, _, r, u, s, U = vac
    a, b, c, d = map(M, portal)
    gu = mp.matrix(
        [
            a * u[0] + c * u[2],
            a * u[1] + c * u[3],
            c * u[0] + b * u[2],
            c * u[1] + b * u[3],
            d * u[4],
            d * u[5],
        ]
    )
    g = U.T * gu
    low, high = 2 * vp * g, 2 * mg * g
    h, H = M(125) ** 2, mg**2
    S = mp.diag(s)
    shift_s = high * high.T / H
    shift_h = (low.T * (S**-1) * low)[0]
    curvature = mp.matrix(7)
    curvature[0, 0], curvature[6, 6] = h + shift_h, H
    curvature[1:6, 1:6] = S + shift_s
    curvature[1:6, 0], curvature[0, 1:6] = low, low.T
    curvature[1:6, 6], curvature[6, 1:6] = high, high.T
    masses2, rotation = mp.eigsy(curvature)
    assert min(masses2) > 0
    # If the two mixing entries were simply inserted between the
    # unshifted diagonal blocks, the singlet Schur complement would
    # be S - (4 vp^2/h + 4 mg^2/H)*g g^T. Rank-one positivity test.
    unm = (4 * vp**2 / h + 4 * mg**2 / H) * (g.T * (S**-1) * g)[0]
    us = U * rotation[1:6, :]
    total = M(0)
    for k, mat in enumerate(mats):
        vev = vp if k < 2 else mg
        rad = mp.matrix(4)
        rad[:3, :3] = mat[:3, :3] / (2 * vev)
        inv = mat**-1
        t, left = eigen[k]
        for i, sq in enumerate(masses2):
            # Yukawa to the complete mixed scalar eigenstate.
            vertex = rad * rotation[0 if k < 2 else 6, i]
            vertex[3, :3] = (
                ((us[0, i] + 1j * us[1, i]) * f1 + (us[2, i] + 1j * us[3, i]) * f2)
                * ((-1) ** k)
                * fscale
                / mp.sqrt(2)
            )
            vertex[3, 3] = (us[4, i] + 1j * us[5, i]) * mat[3, 3] / (r * mp.sqrt(2))

            def b0(m):
                return 1 - (m * mp.log(m / scale**2) - sq * mp.log(sq / scale**2)) / (m - sq)

            Z = mat.H * left * mp.diag([b0(m) for m in t]) * left.H
            total -= trace(inv * vertex * Z * vertex).imag / loop
            total -= ((us[4, i] - 1j * us[5, i]) ** 2 / 2 * b0(r**2)).imag / loop
    return total, dict(
        diagonal_light_shift_GeV2=float(shift_h),
        singlet_shift_norm_GeV2=float(trace(shift_s)),
        unadjusted_rank_one_ratio=float(unm),
        light_mass_GeV=float(mp.sqrt(min(masses2))),
    )


def mixing_controls(vac, mats, eigen, beta, pure):
    controls = []
    for portal in ((0, 0, 0, 0), (1, ".8", ".5", 0), (1, -1, -1, 1), (0, 1, 0, 0)):
        full, details = mixed_scalar_check(vac, mats, eigen, portal)
        gam = list(map(float, portal))
        approx = pure + np.dot(beta, gam)
        diff = float(full) - approx
        assert abs(diff) < 1.0e-20
        controls.append(
            dict(portals=gam, expanded=approx, unexpanded=float(full), difference=diff, **details)
        )
    assert controls[1]["unadjusted_rank_one_ratio"] > 1
    return controls


def preliminary():
    cutoff, a0, rg = running()
    print("Running from det Y", rg)
    vac = vacuum(v0, cutoff)
    mats, eigen, inv, quarks = full_spectrum(vac, a0)
    print("Spectrum from MM^dagger", quarks)
    mixing, constant, loops = loop_audit(vac, mats, eigen)
    print("Full traces", loops)
    controls = mixing_controls(vac, mats, eigen, mixing, constant)
    return (
        cutoff,
        vac,
        mats,
        inv,
        mixing,
        constant,
        dict(running=rg, spectrum=quarks, loops=loops, scalar_mixing=controls),
    )


def matrix_phase(inputs, vac, mats, cutoff, inv_alpha):
    """Direct determinant of every 4x4 complex mass matrix after perturbation."""
    e1, e2, r = vac[:3]
    eta = (e1, e2)
    mD, mE = mats[0][3, 3], r
    dY = mp.matrix(3, 3)
    A = mp.matrix(3, 1)
    gauge = inputs[-1] * (-8 * mp.pi * inv_alpha) * (e1.conjugate() * e2).imag / cutoff**2
    for a in range(2):
        for j in range(3):
            A[j] += inputs[36 + 3 * a + j] * eta[a].conjugate() * r / cutoff**2
        for b in range(2):
            ab = 2 * a + b
            z = eta[a].conjugate() * eta[b] / cutoff**2
            mD += r * z * inputs[42 + ab]
            mE += r * z * inputs[46 + ab]
            for i in range(3):
                for j in range(3):
                    dY[i, j] += inputs[9 * ab + 3 * i + j] * z
    product = mE**4
    for k, a in enumerate(mats):
        vev = vp if k < 2 else mg
        b = a.copy()
        b[:3, :3] += dY * vev
        b[:3, 3] = A * ((-1) ** k * vev)
        b[3, 3] = mD
        product *= mp.det(b)
    return mp.arg(product) + gauge


def response_audit(cutoff, vac, mats, inv_alpha):
    # Obtain the coefficients by differentiating high-precision determinants
    # one entry at a time, without taking inverse Yukawa matrices.
    weights = np.zeros(55)
    step = M("1e-7")
    for j in [*range(50), 54]:
        draw = [0] * 55
        draw[j] = step
        plus = matrix_phase(draw, vac, mats, cutoff, inv_alpha)
        draw[j] = -step
        minus = matrix_phase(draw, vac, mats, cutoff, inv_alpha)
        weights[j] = float((plus - minus) / (2 * step))
    saved = reported["theta_budget"]
    assert max(abs(weights - np.array(saved["responses_per_unit"]))) < 1.0e-21
    draw = [0] * 55
    draw[9] = 1
    test = matrix_phase(draw, vac, mats, cutoff, inv_alpha)
    agree(test, saved["working"]["single_unit_a12_11"]["total_determinant"])
    assert test > M("1e-10")
    return weights, float(test)


def flavor_check(cutoff, vac, mats):
    """Re-evaluate the ten fit observables for the single-coefficient witness."""

    def light_fit(up, down):
        su, lu = mp.eighe(up * up.H)
        sd, ld = mp.eighe(down * down.H)
        V = lu[:3, :3].H * ld[:3, :3]
        jac = (V[0, 1] * V[1, 2] * V[0, 2].conjugate() * V[1, 1].conjugate()).imag
        return [mp.sqrt(t[i]) for t in (su, sd) for i in range(3)] + [
            abs(V[0, 1]),
            abs(V[1, 2]),
            abs(V[0, 2]),
            jac,
        ]

    target = list(
        map(M, (".0011", ".52", "138", ".0024", ".047", "2.38", ".225", ".0418", ".00373", "3.08e-5"))
    )
    tree = light_fit(*mats[:2])
    conjugate = light_fit(mats[0].conjugate(), mats[1].conjugate())
    assert max(abs(x - y) for x, y in zip(tree[:-1], conjugate[:-1])) < M("1e-40")
    assert abs(tree[-1] + conjugate[-1]) < M("1e-40")
    witness = [mat.copy() for mat in mats[:2]]
    for mat in witness:
        mat[0, 0] += vp * vac[0].conjugate() * vac[1] / cutoff**2
    pert = light_fit(*witness)

    def max_relative(x, y):
        return max(abs(a / b - 1) for a, b in zip(x, y))

    assert max_relative(pert, target) < M("4e-6")
    return dict(
        tree_max_relative_error=float(max_relative(tree, target)),
        single_unit_max_relative_error=float(max_relative(pert, target)),
        single_unit_max_change=float(max_relative(pert, tree)),
        J_after_conjugation=float(conjugate[-1]),
    )


def split_yukawa_quantiles(cutoff, vac):
    """Population quantiles of the missing 3,4 Yukawa contribution.

    Condition on the smaller entries. Where the remaining random shift
    cannot cross a kink of the triangular CDF, only its variance enters.
    """
    grav = mp.root(M("2.435e18") ** 2 * mc / (2 * mp.pi), 3)
    out = {}
    saved = reported["theta_budget"]
    for label, L, C, point in (
        ("grav_unit", grav, 1, vacuum(v0, grav)),
        ("working", cutoff, M("5.6"), vac),
    ):
        phase = (point[0].conjugate() * point[1]).imag / L**2
        weights = 2 * C * phase * (Y**-1).T
        major = abs(weights[0, 0])
        weights[0, 0] = 0
        radius = 2 * mp.fsum(abs(x) for x in weights)
        var = M(2) / 3 * mp.fsum(x * x for x in weights)
        results = dict(leading_weight=float(major), rest_radius=float(radius), variance_of_rest=float(var))
        for name, p in (("median", M(".5")), ("p95", M(".95"))):
            t = 2 * major - mp.sqrt(4 * major**2 * (1 - p) - var)
            obs = M(saved[label]["contributions"]["a_34"][name])
            # Both thresholds stay on the same smooth CDF segments
            # for all values of the other eight coefficient pairs.
            for x in (t, obs):
                assert radius < min(x, 2 * major - x)
            prob_at_obs = 1 - ((2 * major - obs) ** 2 + var) / (4 * major**2)
            discrepancy = (prob_at_obs - p) / mp.sqrt(p * (1 - p) / saved["N"])
            assert abs(discrepancy) < 5
            results[name] = float(t)
            results[name + "_sample_cdf"] = float(prob_at_obs)
        out[label] = results
    return out


def box_probability(widths, constant, bound=1.0e-10):
    """Fourier inversion of independent uniforms. Bound only the far tail.

    Normalize by the largest width. At z > Z use |sinc(w z)| <= 1/(|w|z)
    for the k largest widths. Minimize the resulting absolute tail bound
    over k. Quad's integration error estimate is separate and heuristic.
    """
    radii = np.sort(np.abs(widths))[::-1]
    norm = radii[0]
    w = radii[radii > 0] / norm
    target, center = bound / norm, constant / norm

    def kernel(z):
        # numpy.sinc(x) = sin(pi*x)/(pi*x)
        return (
            (2 / math.pi)
            * target
            * np.sinc(z * target / math.pi)
            * math.cos(z * center)
            * np.prod(np.sinc(w * z / math.pi))
        )

    estimates = []
    for Z in (128, 256):
        points = np.arange(1, Z, 2)
        val, err = quad(kernel, 0.0, Z, epsrel=5.0e-12, epsabs=5.0e-14, limit=1000, points=points)
        ks = np.arange(1, len(w) + 1)
        log_bounds = np.log(2 / (math.pi * ks)) - np.cumsum(np.log(w * Z))
        tail = math.exp(min(log_bounds))
        estimates.append(dict(limit=Z, prob=val, quad_err=err, tail_bound=float(tail)))
    assert abs(estimates[0]["prob"] - estimates[1]["prob"]) < 1.0e-9
    return estimates


def distribution_audit(weights, beta, pure):
    # Compare independent high-precision response and Fourier inversion
    # with the exact seeds/box from the production run.
    saved = reported["theta_budget"]
    w = weights * 5.6
    w[50:54] = beta
    estimates = box_probability(w, pure)
    p = estimates[-1]["prob"]
    mc = saved["working"]["contributions"]["sum"]
    assert abs(mc["fraction"] - p) < 5 * mc["binomial_se"]
    rng, field = np.random.Generator(np.random.PCG64(777)), np.random.Generator(np.random.PCG64(778))
    chunks = []
    for _ in range(100):
        x = 2 * rng.random((1000, 54)) - 1
        y = 2 * field.random(1000) - 1
        chunks.append(abs(pure + x @ w[:54] + y * w[54]))
    samples = np.concatenate(chunks)
    nearest = float(min(abs(samples - 1.0e-10)))
    assert nearest > 1.84e-17
    box = saved["working"]["box"]
    dim6, mixed = np.sum(abs(weights)), np.sum(abs(beta))
    agree(dim6, box["dim6_unit_l1"])
    agree(mixed, box["mixed_unit_l1"])
    agree((1.0e-10 - abs(pure) - mixed) / dim6, box["C_limit_at_G"])
    agree((1.0e-10 - abs(pure)) / dim6, box["C_limit_at_G0"])
    for row in saved["convergence"]:
        prefix = samples[: row["n"]]
        assert np.count_nonzero(prefix < 1.0e-10) == row["hits"]
        agree(np.median(prefix), row["median"], 1.0e-7)
        agree(np.quantile(prefix, 0.95), row["p95"], 1.0e-7)
    return dict(
        inversion=estimates,
        hits=int(np.count_nonzero(samples < 1.0e-10)),
        nearest_to_pass_boundary=nearest,
        MC_minus_inversion_in_standard_errors=(mc["fraction"] - p) / mc["binomial_se"],
    )


def grid_witnesses(cutoff, vac):
    """Two-point certificates, independent of the corner sign algorithm.

    At the 20 larger-v0 cells vary just c^{11}_{12} by +/-5.6. For the
    10 smaller-v0 cells vary just gamma_22 by +/-1. An endpoint separation
    above 2e-10 implies at least one endpoint violates the bound, independent
    of an additive constant common to the two evaluations.
    """
    certificates = []
    for scale0 in ("1e8", "3e8", "1e9", "3e9", "1e10", "3e10"):
        scale = M(scale0)
        v = vacuum(scale, cutoff)
        e1, e2, r = v[:3]
        if scale >= M("1e9"):
            # The determinant is triangular at either endpoint. The B
            # row is immaterial and can be taken zero for this test.
            z = M("5.6") * e1.conjugate() * e2 / cutoff**2
            active = mp.matrix(3)
            active[0, 0] = z

            def endpoint(sign):
                return mp.arg(
                    mp.det(mu + sign * vp * active)
                    * mp.det(md + sign * vp * active)
                    * mp.det(Y + sign * active) ** 2
                )

            gap = abs(endpoint(1) - endpoint(-1)) / 2
            assert gap > M("1e-10")
            certificates.append(
                dict(v0=float(scale), MD="all five", varied="a12_11", half_separation=float(gap))
            )
        else:
            for m0 in ("1e4", "3e4", "1e5", "3e5", "1e6"):
                m = M(m0)
                factor = m / (vac[2] * M("1e-4")) * v0 / scale
                b = (f1 * e1 + f2 * e2) * factor
                mats = [
                    mass_matrix(block, sign * b, m)
                    for block, sign in ((mu, 1), (md, -1), (mg * Y, 1), (mg * Y, -1))
                ]
                eig = [mp.eighe(a * a.H) for a in mats]
                portal, _ = loop_audit(v, mats, eig, scale=scale, fscale=factor, check=False)
                gap = abs(portal[1])
                ends = [
                    mixed_scalar_check(v, mats, eig, (0, sign, 0, 0), scale=scale, fscale=factor)[0]
                    for sign in (-1, 1)
                ]
                full_gap = abs(ends[1] - ends[0]) / 2
                assert min(gap, full_gap) > M("1e-10")
                certificates.append(
                    dict(
                        v0=float(scale),
                        MD=float(m),
                        varied="gamma22",
                        half_separation=float(gap),
                        unexpanded_half_separation=float(full_gap),
                    )
                )
    assert sum(5 if v["MD"] == "all five" else 1 for v in certificates) == 30
    return certificates


def main():
    cutoff, vac, mats, inv, beta, const, output = preliminary()
    check_inputs(*vac[:3], cutoff, vp)
    bounds = rational_bounds()
    output["conditional_bounds"] = bounds
    print("Rational mass bounds", bounds)
    output["flavor"] = flavor_check(cutoff, vac, mats)
    weights, witness = response_audit(cutoff, vac, mats, inv)
    assert witness >= bounds["single_unit_phase_lower"]
    old_window = reported["theta_budget"]["former_window"]
    assert old_window["n_formerly_below"] == 5
    assert old_window["min_pair_phase_on_formerly_selected"] >= bounds["old_labels_pair_phase_lower"]
    assert reported["theta_budget"]["max_abs_nonlinear_minus_linear"] <= bounds["mass_log_remainder_upper"]
    output["single_unit_direct_phase"] = witness
    print("Single-coefficient determinant", witness)
    output["split_yukawa_quantiles"] = split_yukawa_quantiles(cutoff, vac)
    print("Population quantiles of (a) on 3,4", output["split_yukawa_quantiles"])
    output["distribution"] = distribution_audit(weights, beta, const)
    assert output["distribution"]["inversion"][-1]["prob"] < bounds["conditional_pass_upper_C_5p6"]
    print("Independent distribution check", output["distribution"])
    output["grid"] = grid_witnesses(cutoff, vac)
    print("Minimum half-separation", min(x["half_separation"] for x in output["grid"]))
    (root / "audit_data.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print("Audit passed. Wrote audit_data.json.")


if __name__ == "__main__":
    main()

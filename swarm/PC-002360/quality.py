"""Phase response, controlled comparisons and finite-box diagnostics.

One common set of real Wilson draws is used across all threshold and
cutoff choices. No Gaussian approximation to the coefficient law is made.
"""

import math
import numpy as np
from benchmark import (
    VP,
    M_G,
    M_GRAV,
    MU,
    MD,
    Y,
    WORK,
    REVIEW,
    VT,
    T,
    YE,
    color_running,
    match,
    singlet_vacuum,
    fit_coefficients,
)
from thresholds import LOOP, neutral_thresholds, reference_loop

LIMIT = 1.0e-10
SEED, F_SEED, N = 777, 778, 100000
C_WORK, G_WORK = 5.6, 1.0
# Flatten in C order: c_a[abij], c_b[aj], c_D[ab], c_E[ab], gamma, c_F.
IB, IC, ID, IG, IF = 36, 42, 46, 50, 54
DIM = 55


def draws(n=N):
    # The first 54 variates per trial have the same order as in the
    # submitted convergence table. Use a separate stream for c_F.
    x = np.empty((n, DIM))
    x[:, :IF] = np.random.default_rng(SEED).uniform(-1.0, 1.0, (n, IF))
    x[:, IF] = np.random.default_rng(F_SEED).uniform(-1.0, 1.0, n)
    return x


def singlet_pairs(pot):
    """z_ab with exactly real diagonal even when using fused arithmetic."""
    z = np.outer(pot.eta.conj(), pot.eta) / pot.cutoff**2
    return (z + z.conj().T) / 2


def responses(pot, q, g2):
    """Coefficients of Im Tr(M^{-1} delta M) for unit real inputs."""
    e, r, L = pot.eta, pot.rho, pot.cutoff
    v = singlet_pairs(pot)
    w = e.conj() * r / L**2

    def row(start, a):
        x = np.zeros(DIM)
        x[start : start + np.size(a)] = np.ravel(a)
        return x

    def ab(inv):
        # inv = vev times inverse real block. Both the A and B
        # off-diagonal entries acquire the same rephasing sign.
        a = row(0, np.einsum("ab,ij->abij", v.imag, inv.T))
        b = row(IB, -np.outer(w, q.B @ inv / q.mass).imag)
        return a, b

    au, bu = ab(VP * np.linalg.inv(MU))
    ad, bd = ab(VP * np.linalg.inv(MD))
    ax, bx = ab(2 * np.linalg.inv(Y))
    cpair = row(IC, 2 * (r / q.mass) * v.imag)
    e4 = row(ID, 4 / YE * v.imag)
    gauge = row(IF, -2 * LOOP / g2 * v[0, 1].imag)
    pieces = dict(a_ud=au + ad, a_34=ax, b_ud=bu + bd, b_34=bx, c_ud=cpair, c_34=cpair, d_E=e4, e_F=gauge)
    total = sum(pieces.values())
    # Diagonal singlet products in (a),(c),(d) have no linear phase.
    assert not np.any(total[np.r_[0:9, 27:36, IC, IC + 3, ID, ID + 3]])
    # Original program had the same A_u and A_d in the opposite-B
    # convention, omitted c_34, both X terms and the sampled gauge term.
    old = au + ad + bu - bd + cpair + e4
    return pieces, total, old


def full_determinants(inputs, pot, q, g2):
    """Nonlinear check. The inputs here already include the box widths.

    Compute arguments of determinant RATIOS. Scaling the real 3x3 rows
    by their VEVs avoids combining 10^16 and 10^4 in a determinant.
    """
    n = len(inputs)
    e, r, L = pot.eta, pot.rho, pot.cutoff
    pairs = singlet_pairs(pot).ravel()
    dY = np.einsum("nai,a->ni", inputs[:, :IB].reshape(n, 4, 9), pairs).reshape(n, 3, 3)
    A = np.einsum("nai,a->ni", inputs[:, IB:IC].reshape(n, 2, 3), e.conj()) * r / L**2
    dD = (inputs[:, IC:ID] @ pairs) * r
    dE = (inputs[:, ID:IG] @ pairs) * r
    total = 4 * np.angle(1 + dE / q.mass_E) - 2 * LOOP / g2 * pairs[1].imag * inputs[:, IF]
    for k, m in enumerate(q.matrices):
        vev = VP if k < 2 else M_G
        scale = np.array([vev, vev, vev, q.mass])
        m0 = m / scale[:, None]
        delta = np.zeros((n, 4, 4), dtype=complex)
        delta[:, :3, :3] = dY
        delta[:, :3, 3] = (1 if k in (0, 2) else -1) * A
        delta[:, 3, 3] = dD / q.mass
        ratio = np.eye(4) + np.linalg.inv(m0) @ delta
        total += np.angle(np.linalg.det(ratio))
    return total


def contraction_check(pot, q, g2):
    """Build all twenty colored species with explicit symplectic tensors.

    The species at each symplectic index are the three psi flavors, D, E.
    This check starts before pairing right columns or rephasing D. It tests
    the signs of both off-diagonal entries, including the correlation in (b).
    """
    omega = np.kron(np.eye(2), [[0.0, 1.0], [-1.0, 0.0]])
    phi = np.diag([VP, VP, M_G, M_G])
    tr = np.diag([1.0, -1.0, 0.0, 0.0])
    y, splitting, low = np.zeros((3, 5, 5), complex)
    y[:3, :3], splitting[:3, :3] = Y, T
    low[3, :3], low[3, 3], low[4, 4] = q.B, q.mass, q.mass_E
    tree = np.kron(omega @ phi, y) - np.kron(omega @ phi @ tr, splitting) + np.kron(omega, low)
    right = np.kron(omega.T, np.eye(5))
    rephase = np.eye(20)
    rephase[8, 8] = rephase[18, 18] = -1
    assert np.linalg.det(right) == np.linalg.det(rephase) == 1
    paired = rephase @ tree @ right @ rephase
    target = np.zeros_like(tree)
    for k, mat in enumerate(q.matrices):
        first = k * 5
        target[first : first + 4, first : first + 4] = mat
        target[first + 4, first + 4] = q.mass_E
    np.testing.assert_allclose(paired, target, atol=1.0e-12, rtol=1.0e-13)
    scale = np.repeat([VP, VP, M_G, M_G], 5)
    scale[3::5], scale[4::5] = q.mass, q.mass_E
    base = tree / scale[:, None]
    # Use the ratio to avoid subtracting two determinants in the test.
    det0 = np.linalg.slogdet(base)[0]
    assert abs(det0 - 1) < 1.0e-12
    z = np.outer(pot.eta.conj(), pot.eta).ravel() / pot.cutoff**2
    a = pot.eta.conj() * pot.rho / pot.cutoff**2
    rng = np.random.default_rng(2360)
    checks = np.zeros((5, DIM))
    for row, cols in zip(checks, [slice(0, IB), slice(IB, IC), slice(IC, ID), slice(ID, IG), slice(0, IG)]):
        row[cols] = rng.uniform(-C_WORK, C_WORK, row[cols].size)
    phases = []
    for row in checks:
        dy, dl = np.zeros((2, 5, 5), complex)
        dy[:3, :3] = (z @ row[:IB].reshape(4, 9)).reshape(3, 3)
        dy[:3, 3] = a @ row[IB:IC].reshape(2, 3)
        dl[3, 3], dl[4, 4] = pot.rho * (z @ row[IC:ID]), pot.rho * (z @ row[ID:IG])
        pert = np.kron(omega @ phi, dy) + np.kron(omega, dl)
        phases.append(np.angle(np.linalg.det(np.eye(20) + np.linalg.solve(base, pert / scale[:, None]))))
    paired_phases = full_determinants(checks, pot, q, g2)
    np.testing.assert_allclose(phases, paired_phases, rtol=1.0e-10, atol=1.0e-25)
    return dict(
        species=len(base),
        seed=2360,
        operators=["a", "b", "c", "d", "a-d"],
        determinant_phases=phases,
        max_abs_difference=max(abs(phases - paired_phases)),
    )


def stats(x, with_fraction=True):
    a = abs(x)
    med, p95 = np.quantile(a, [0.5, 0.95])
    result = dict(median=med, p95=p95)
    if with_fraction:
        count = int(np.count_nonzero(a < LIMIT))
        p = count / len(a)
        result.update(hits=count, fraction=p, binomial_se=math.sqrt(p * (1 - p) / len(a)))
    return result


def measure(x, pot, q):
    rg = color_running(q)["physical"]
    g2 = rg["g6_squared"]
    parts, total, old = responses(pot, q, g2)
    neutral = neutral_thresholds(pot, q)
    ref = reference_loop(pot, q)
    return dict(
        d6=x @ total,
        old=x @ old,
        only_a34=x @ (old + parts["a_34"]),
        old_loop=x[:, IG:IF] @ ref,
        mix=x[:, IG:IF] @ neutral["total_portal"],
        pure=neutral["pure_total"],
        parts=parts,
        total=total,
        g2=g2,
        portal=neutral["total_portal"],
        old_portal=ref,
        physical_factor_2piR=pot.cutoff / rg["crossing_2piR_GeV"],
    )


def corner(pot, q, model, C, G):
    """Exact maximizer over the box for the specified linear diagnostic."""
    total = model["total"]
    rw = C * total
    rw[IG:IF] = G * model["portal"]
    sign = 1 if model["pure"] >= 0 else -1
    corner = sign * np.sign(rw)
    scaled = C * corner
    scaled[IG:IF] = G * corner[IG:IF]
    phase = full_determinants(scaled[None, :], pot, q, model["g2"])[0]
    loop = scaled[IG:IF] @ model["portal"] + model["pure"]
    l1 = np.sum(abs(rw)) + abs(model["pure"])
    np.testing.assert_allclose(l1, abs(scaled @ total + loop), rtol=1.0e-13)
    mass_bound = np.sum(abs(total))
    mix_bound = np.sum(abs(model["portal"]))
    assert mass_bound > 0
    tol = LIMIT - abs(model["pure"])
    # Strict inequality at this half-width is required for every point
    # in the closed coefficient box. None means no C>=0 passes the test.
    return dict(
        linear_box_max=l1,
        nonlinear_at_corner=abs(phase + loop),
        dim6_box_max=C * mass_bound,
        portal_box_max=G * mix_bound,
        dim6_unit_l1=mass_bound,
        mixed_unit_l1=mix_bound,
        C_limit_at_G=(tol - G * mix_bound) / mass_bound if tol > G * mix_bound else None,
        C_limit_at_G0=tol / mass_bound if tol > 0 else None,
        corner_signs=corner.astype(int),
    )


def convergence(arr):
    return [dict(n=n, **stats(arr[:n])) for n in (1000, 3000, 10000, 30000, N)]


def scenario(pot, model, C, G):
    d6 = C * model["d6"]
    return dict(
        cutoff_GeV=pot.cutoff,
        C=C,
        G=G,
        dim6=stats(d6),
        with_reference_loop=stats(d6 + G * model["old_loop"]),
        with_neutral_loop=stats(d6 + G * model["mix"] + model["pure"]),
    )


def leading_terms(x, pot, q, model, C, G):
    parts = {k: stats(C * (x @ v), False) for k, v in model["parts"].items()}
    parts["d6"] = stats(C * model["d6"])
    parts["neutral_loop"] = stats(G * model["mix"] + model["pure"])
    parts["sum"] = stats(C * model["d6"] + G * model["mix"] + model["pure"])
    # A sparse allowed coefficient, no tuning of its sign against a loop.
    witness = np.zeros((1, DIM))
    witness[0, 9] = 1.0  # [a=1,b=2,i=1,j=1] in one-based notation
    exact = full_determinants(witness, pot, q, model["g2"])[0]
    wide = full_determinants(C_WORK * witness, pot, q, model["g2"])[0]
    lin = witness[0] @ model["total"]
    assert abs(exact - lin) < 1.0e-17
    return dict(
        cutoff_GeV=pot.cutoff,
        C=C,
        G=G,
        contributions=parts,
        single_unit_a12_11=dict(
            total_linear=lin,
            total_determinant=exact,
            determinant_at_c_5p6=wide,
            X_only=model["parts"]["a_34"][9],
            ud_only=model["parts"]["a_ud"][9],
        ),
        box=corner(pot, q, model, C, G),
    )


def former_window():
    """Retain the old scale labels, rho = 0.1 v_eta and all three proxies.

    At these same labels, test the mass determinant at the working cutoff
    for an eta vector of length v_eta in the fitted complex direction. No
    assumption on the new scalar spectrum enters this kinematic comparison.
    """
    p = singlet_vacuum(WORK)
    direction = p.eta / np.linalg.norm(p.eta)
    r11 = [VP * np.linalg.inv(mat)[0, 0] for mat in (MU, MD)]
    r11 += [np.linalg.inv(Y)[0, 0]] * 2
    rows = []
    for v in SCAN_SCALES:
        for m in SCAN_MASSES:
            r = 0.1 * v
            yd = m / r
            proxy = [
                (v / M_GRAV) ** 2 / 1.38e-5,
                (v / M_GRAV) ** 2 / yd,
                (m / v) ** 2 * math.log(v / m) / (4 * math.pi**2),
            ]
            # c_12^11 = -c_21^11 = C_WORK. Purely imaginary rank-one change.
            e = v * direction
            change = 2j * C_WORK * (e[0].conj() * e[1]).imag / WORK**2
            ratio = np.prod(1 + change * np.array(r11))
            angle = abs(np.angle(ratio))
            rows.append(
                dict(
                    v_eta_GeV=v,
                    rho_GeV=r,
                    M_D_GeV=m,
                    y_D=yd,
                    old_proxies=proxy,
                    old_max=max(proxy),
                    old_below=max(proxy) < LIMIT,
                    updated_pair_phase=angle,
                )
            )
    selected = [row for row in rows if row["old_below"]]
    smallest = min(r["updated_pair_phase"] for r in selected)
    assert len(selected) == 5 and smallest > LIMIT
    return dict(
        n=len(rows), n_formerly_below=len(selected), min_pair_phase_on_formerly_selected=smallest, rows=rows
    )


SCAN_SCALES = (1.0e8, 3.0e8, 1.0e9, 3.0e9, 1.0e10, 3.0e10)
SCAN_MASSES = (1.0e4, 3.0e4, 1.0e5, 3.0e5, 1.0e6)


def scan(x):
    rows = []
    for scale in SCAN_SCALES:
        p = singlet_vacuum(WORK, scale)
        for m in SCAN_MASSES:
            q = match(p, mass=m)
            data = measure(x, p, q)
            estimates = C_WORK * data["d6"] + G_WORK * data["mix"] + data["pure"]
            worst = corner(p, q, data, C_WORK, G_WORK)
            rows.append(
                dict(
                    v0_GeV=scale,
                    rho_GeV=p.rho,
                    M_D_GeV=m,
                    y_D=m / p.rho,
                    B_over_D=q.results["B_over_D"],
                    max_CKM_mass_residual=q.results["max_relative_residual"],
                    factor_2piR_at_working=data["physical_factor_2piR"],
                    **stats(estimates),
                    linear_max=worst["linear_box_max"],
                    corner_value=worst["nonlinear_at_corner"],
                    fraction_ref=stats(C_WORK * data["d6"] + G_WORK * data["old_loop"])["fraction"],
                )
            )
    return dict(
        n=len(rows),
        n_with_linear_box_max_below=sum(r["linear_max"] < LIMIT for r in rows),
        min_linear_box_max=min(r["linear_max"] for r in rows),
        min_corner_value=min(r["corner_value"] for r in rows),
        rows=rows,
    )


def budget(pot, q):
    assert pot.cutoff == WORK
    x = draws()
    work = measure(x, pot, q)
    pg = singlet_vacuum(M_GRAV)
    qg = match(pg)
    grav = measure(x, pg, qg)
    pp = singlet_vacuum(REVIEW["crossing_piR_GeV"])
    pi_model = measure(x, pp, match(pp))
    baseline = []
    for p, a, C in [(pg, grav, 1.0), (pg, grav, 5.6), (pot, work, 1.0), (pot, work, 5.6)]:
        baseline.append(
            dict(
                cutoff_GeV=p.cutoff,
                C=C,
                original=stats(C * a["old"] + a["old_loop"]),
                just_add_a34=stats(C * a["only_a34"] + a["old_loop"]),
                all_selected=stats(C * a["d6"] + a["old_loop"]),
            )
        )
    s = {}
    for name, p, a in [("gravity", pg, grav), ("review_piR", pp, pi_model), ("working", pot, work)]:
        fitted = abs(T).max() * p.cutoff / VT
        s[name] = dict(
            gravity_or_cutoff_GeV=p.cutoff,
            coefficients=fit_coefficients(p.cutoff),
            pNGB_GeV=math.sqrt(p.masses2[0]),
            rows=[
                scenario(p, a, C, G)
                for C, G in [
                    (1.0, 1.0),
                    (5.6, 1.0),
                    (11.2, 1.0),
                    (fitted / 2, 1.0),
                    (fitted, 1.0),
                    (5.6, 5.6),
                    (5.6, 0.0),
                ]
            ],
        )
    selected = C_WORK * work["d6"] + G_WORK * work["mix"] + work["pure"]
    error = full_determinants(C_WORK * x, pot, q, work["g2"]) - C_WORK * work["d6"]
    assert max(abs(error)) < 1.0e-15
    fit_limit = abs(T).max() * pot.cutoff / VT
    assert C_WORK > fit_limit and pot.cutoff < M_GRAV
    return dict(
        N=N,
        seed=SEED,
        gauge_seed=F_SEED,
        limit=LIMIT,
        C_work=C_WORK,
        G_work=G_WORK,
        v_T_GeV=VT,
        common_fit_max=fit_limit,
        responses_per_unit=work["total"],
        symplectic_test=contraction_check(pot, q, work["g2"]),
        comparisons=baseline,
        sensitivity=s,
        grav_unit=leading_terms(x, pg, qg, grav, 1.0, 1.0),
        working=leading_terms(x, pot, q, work, C_WORK, G_WORK),
        convergence=convergence(selected),
        reference_convergence=convergence(C_WORK * work["d6"] + G_WORK * work["old_loop"]),
        original_convergence=convergence(grav["old"] + grav["old_loop"]),
        max_abs_nonlinear_minus_linear=max(abs(error)),
        changed_pass_count=int(np.sum((abs(selected) < LIMIT) != (abs(selected + error) < LIMIT))),
        former_window=former_window(),
        scan=scan(x),
    )

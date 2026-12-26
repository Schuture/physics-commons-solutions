"""Fixed NB fit, singlet vacuum and one-loop gauge thresholds for PC-002360.

Masses and field values are in GeV.  A coefficient in a d-dimensional
operator multiplies Lambda**(4-d).  Mgrav is a separate reference scale.
"""

from dataclasses import dataclass
import json
from pathlib import Path
import math
import numpy as np

PI = math.pi
M_Z = 91.1876
M_G = 1.0e16  # <Phi_R>_33 = <Phi_R>_44
M_C = 3.0e16
M_PL = 2.435e18
M_GRAV = (M_PL**2 * M_C / (2 * PI)) ** (1 / 3)
M_GRAV_PI = (M_PL**2 * M_C / PI) ** (1 / 3)
VT = 1.5e16  # use a second value, 3e16, for comparison
VP = 174.10 / math.sqrt(2)
V0 = 3.0e9
YD = 1.0e-4
YE = 1.0
FIT = json.loads(Path(__file__).with_name("fit_input.json").read_text())
MU, MD, F1, F2 = (np.array(FIT[k]) for k in ("m_u", "m_d", "f1", "f2"))
Y = (MU + MD) / (2 * VP)
T = (MU - MD) / (2 * VP)  # equals (v_T/Lambda)*C_T, before mixing
MX = np.sort(np.linalg.svd(Y, compute_uv=False)) * M_G
assert np.allclose(VP * (Y + T), MU) and np.allclose(VP * (Y - T), MD)
assert np.linalg.det(MU) * np.linalg.det(MD) > 0 and np.linalg.det(Y) != 0
assert np.all((MX > 0) & (MX < M_G))


def fit_coefficients(Lambda):
    """Contrast the physical-mass shortcut with the actual matrix fit."""
    approx = (138.0 - 2.38) / (2 * VP)
    rows = []
    for vt in (1.5e16, 3.0e16):
        c = T * Lambda / vt
        rows.append(
            dict(
                v_T_GeV=vt,
                vT_over_cutoff=vt / Lambda,
                estimate_from_top_bottom=approx * Lambda / vt,
                max_abs_entry=np.max(abs(c)),
                cT_33=c[2, 2],
                spectral_norm=np.linalg.norm(c, 2),
            )
        )
    return rows


def spectrum():
    return dict(
        v_phi_GeV=VP,
        Y=Y,
        T=T,
        det_Y=np.linalg.det(Y),
        singular_values_Y=MX / M_G,
        X_masses_GeV=MX,
        X_Dirac_triplets_per_mass=2,
        Y_33=Y[2, 2],
        T_33=T[2, 2],
        C_T_at_Mgrav=fit_coefficients(M_GRAV),
        sigma_min_inverse=M_G / MX[0],
        relative_33_splitting=abs((Y - T)[2, 2] / (Y + T)[2, 2]),
    )


@dataclass
class Vacuum:
    scale: float
    cutoff: float
    eta: np.ndarray  # VEVs in the conjugate-field mass convention
    rho: float
    u: np.ndarray  # canonical real VEVs
    gauge: np.ndarray  # unit zero direction
    pNGB: np.ndarray  # common phase direction before mixing
    hess: np.ndarray
    masses2: np.ndarray  # after projecting out the gauge direction
    modes: np.ndarray  # corresponding columns
    invariant_modes: np.ndarray  # components orthogonal to both common phases
    details: dict

    def record(self):
        return dict(
            Lambda_GeV=self.cutoff,
            v0_GeV=self.scale,
            abs_eta_GeV=np.abs(self.eta),
            arg_eta_rad=np.angle(self.eta),
            delta12_rad=np.angle(self.eta[0].conj() * self.eta[1]),
            rho_GeV=self.rho,
            physical_masses2_GeV2=self.masses2,
            m_a_GeV=math.sqrt(self.masses2[0]),
            **self.details,
        )


def singlet_vacuum(Lambda, scale=V0):
    """Stationary point of the matched singlet potential in solution sec. 5.

    Work in invariants p=(|e1|^2,|e2|^2,|r|^2,Re(e1* e2))/scale^2.
    The phase arg[(e1-0.7 e2) r^4] is minimized analytically.  Taking
    differences of the total potential numerically would lose the pNGB.
    """
    eps = scale / Lambda
    K = np.array(
        [[1.0, -0.3, 0.002, 0.1], [-0.3, 1.0, 0.002, -0.1], [0.002, 0.002, 0.8, 0.0], [0.1, -0.1, 0.0, 2.8]]
    )
    b = np.array([1.44, 1.0, 0.0104, 0.30])
    d = np.array([1.0, 0.49, 0.0, -1.4])
    ez = np.array([0.0, 0.0, 1.0, 0.0])

    def reduced(p):
        z = p[2]
        D = math.sqrt(d @ p)
        val = p @ K @ p / 2 - b @ p - 2 * eps * z * z * D
        grad = K @ p - b - 2 * eps * (2 * z * D * ez + z * z * d / (2 * D))
        hs = K - 2 * eps * (
            2 * D * np.outer(ez, ez)
            + z / D * (np.outer(ez, d) + np.outer(d, ez))
            - z * z / (4 * D**3) * np.outer(d, d)
        )
        return val, grad, hs

    p = np.linalg.solve(K, b)
    for _ in range(4):
        _, grad, hess = reduced(p)
        p -= np.linalg.solve(hess, grad)
    val, grad, hp = reduced(p)
    x, y, z, t = p
    assert min(x, y, z, x * y - t * t) > 0 and np.max(abs(grad)) < 2.0e-14
    assert np.linalg.eigvalsh(hp)[0] > 0
    delta = math.acos(t / math.sqrt(x * y))
    eta = np.array([math.sqrt(x), math.sqrt(y) * np.exp(1j * delta)]) * scale
    eta *= -np.exp(-1j * np.angle(eta[0] - 0.7 * eta[1]))
    rho = scale * math.sqrt(z)
    combo = eta[0] - 0.7 * eta[1]
    assert abs(combo.imag) < 1.0e-14 * scale and combo.real < 0
    u = math.sqrt(2) * np.array([eta[0].real, eta[0].imag, eta[1].real, eta[1].imag, rho, 0.0])
    q = u / scale
    J = np.zeros((4, 6))  # dp / d(canonical fields in units of scale)
    J[0, :2], J[1, 2:4], J[2, 4:] = q[:2], q[2:4], q[4:]
    J[3, :2], J[3, 2:4] = q[2:4] / 2, q[:2] / 2

    def perp(r):
        return np.array([-r[1], r[0]])

    def arggrad(r):
        return perp(r) / (r @ r)

    a = arggrad(q[:2] - 0.7 * q[2:4])
    phase_grad = np.r_[a, -0.7 * a, 4 * arggrad(q[4:])]
    curvature = 2 * eps * z * z * math.sqrt(d @ p)
    # At the stationary point there are no terms involving d^2p/dq^2.
    H0 = J.T @ hp @ J
    H = H0 + curvature * np.outer(phase_grad, phase_grad)
    g = np.r_[-12 * perp(q[:2]), -12 * perp(q[2:4]), 3 * perp(q[4:])]
    g /= np.linalg.norm(g)
    r = z / (4 * (x + y))
    a0 = np.r_[r * perp(q[:2]), r * perp(q[2:4]), perp(q[4:])]
    a0 /= np.linalg.norm(a0)
    assert abs(g @ a0) < 1.0e-14 and np.linalg.norm(H @ g) < 2.0e-14
    assert np.linalg.norm(J @ a0) < 1.0e-14
    # The two phase directions span the common eta rotation and the
    # imaginary rho coordinate. Keep the latter *exactly* zero in Q.
    # A floating-point residue here pollutes the small CP-odd rho mixing.
    Q = np.zeros((6, 4))
    Q[:4, :3] = np.linalg.qr(g[:4, None], mode="complete")[0][:, 1:]
    Q[4, 3] = 1.0
    assert max(abs(Q.T @ g)) < 1.0e-14 and max(abs(Q.T @ a0)) < 1.0e-14
    # Form the projected matrix explicitly to avoid cancellation in the
    # small (phase,phase) entry. Include mixing with all four other modes.
    S = np.column_stack((a0, Q))
    projected = np.zeros((5, 5))
    projected[1:, 1:] = Q.T @ H0 @ Q
    v = S.T @ phase_grad
    projected += curvature * np.outer(v, v)
    w, U = np.linalg.eigh(projected)
    # Recover tiny components from the eigenvector equations to avoid
    # taking differences between quantities of order one.
    coupling = projected[1:, 0]
    U[1:, 0] = -np.linalg.solve(projected[1:, 1:] - w[0] * np.eye(4), coupling) * U[0, 0]
    U[0, 1:] = (coupling @ U[1:, 1:]) / (w[1:] - projected[0, 0])
    U /= np.linalg.norm(U, axis=0)
    assert np.max(abs(U.T @ U - np.eye(5))) < 2.0e-14
    invariant_modes = Q @ U[1:, :]
    modes = np.outer(a0, U[0]) + invariant_modes
    assert min(w) > 0 and np.max(abs(H @ modes - modes * w)) < 2.0e-14
    ma_axis2 = abs(combo) * rho**2 / Lambda * (16 + z / (x + y))
    np.testing.assert_allclose(projected[0, 0] * scale**2, ma_axis2, rtol=2.0e-14)
    np.testing.assert_allclose(w[0] * scale**2, ma_axis2, rtol=2.0e-6)

    # Direct substitution in the original fields checks the reduced potential.
    def potential(e, rho0):
        a, b0 = e / scale
        rc = rho0 / scale
        ax, by, cr, ab = abs(a) ** 2, abs(b0) ** 2, abs(rc) ** 2, a.conjugate() * b0
        return (
            -1.44 * ax
            - by
            - 0.0104 * cr
            - 0.30 * ab.real
            + 0.5 * (ax**2 + by**2)
            + 0.4 * ax * by
            + 0.7 * (ab**2).real
            + 0.1 * (ax - by) * ab.real
            + 0.4 * cr**2
            + 0.002 * cr * (ax + by)
            + 2 * eps * ((a - 0.7 * b0) * rc**4).real
        )

    for e, r0 in [(eta, rho), (eta.conjugate(), rho), (eta * np.exp(-12j * 0.37), rho * np.exp(3j * 0.37))]:
        assert abs(potential(e, r0) - val) < 1.0e-13
    return Vacuum(
        scale,
        Lambda,
        eta,
        rho,
        u,
        g,
        a0,
        H * scale**2,
        w * scale**2,
        modes,
        invariant_modes,
        dict(
            invariants=p,
            V_over_v0_4=val,
            max_reduced_grad=np.max(abs(grad)),
            gauge_residual=np.linalg.norm(H @ g),
            m_a_phase_axis_GeV=math.sqrt(ma_axis2),
            min_invariant_hessian=np.linalg.eigvalsh(hp)[0],
        ),
    )


def portal_sensitivity(pot):
    """Compare the large-VEV mass contributions per unit portal to IR inputs."""
    tr = 2 * (M_G**2 + VP**2)
    m2 = pot.scale**2 * np.array([1.44, 1.0, 0.15, 0.0104])
    eta2 = abs(pot.eta) ** 2
    return dict(
        trace_Phi2_GeV2=tr,
        entry_order=["11", "22", "12", "rho"],
        abs_mass2_after_matching_GeV2=m2,
        unit_shift_over_retained=tr / m2,
        fractional_residual=m2 / tr,
        unit_shift_over_abs_eta2=tr / eta2,
        unit_shift_over_rho2=tr / pot.rho**2,
        unit_shift_over_v0_squared=tr / pot.scale**2,
    )


def block(m, B, mass):
    mat = np.zeros((4, 4), dtype=complex)
    mat[:3, :3], mat[3, :3], mat[3, 3] = m, B, mass
    return mat


@dataclass
class Quarks:
    B: np.ndarray
    mass: float
    mass_E: float
    f1: np.ndarray
    f2: np.ndarray
    matrices: list
    results: dict


def match(pot, mass=None):
    """Evaluate the fixed, non-unique fit without re-optimizing on each machine.

    For the scale scan rescale f and y_D to hold the zero-order B/mass
    fixed relative to the central benchmark.  Both heavy blocks use Y.
    """
    if mass is None:
        mass = YD * pot.rho
        factor = 1.0
    else:
        factor = (mass / REFERENCE_D) * (V0 / pot.scale)
    f1, f2 = factor * F1, factor * F2
    B = f1 * pot.eta[0] + f2 * pot.eta[1]
    blocks = [block(m, sign * B, mass) for m, sign in [(MU, 1), (MD, -1), (M_G * Y, 1), (M_G * Y, -1)]]
    # Only the first three LH components transform as SU(2)_L doublets.
    U, su, _ = np.linalg.svd(blocks[0])
    W, sd, _ = np.linalg.svd(blocks[1])
    su, sd = su[::-1], sd[::-1]
    U, W = U[:, ::-1], W[:, ::-1]
    V = U[:3, :3].conj().T @ W[:3, :3]
    jac = (V[0, 1] * V[1, 2] * V[0, 2].conj() * V[1, 1].conj()).imag
    gam = np.angle(-V[0, 0] * V[0, 2].conj() / (V[1, 0] * V[1, 2].conj()))
    phase = np.angle(np.prod([np.linalg.slogdet(m)[0] for m in blocks]))
    assert abs(phase) < 1.0e-12 and YE * pot.rho > 0
    residuals = (
        np.r_[
            su[:3] / [0.0011, 0.52, 138.0],
            sd[:3] / [0.0024, 0.047, 2.38],
            abs(V[0, 1]) / 0.225,
            abs(V[1, 2]) / 0.0418,
            abs(V[0, 2]) / 0.00373,
            jac / 3.08e-5,
        ]
        - 1
    )
    results = dict(
        M_D=mass,
        M_E=YE * pot.rho,
        y_D=mass / pot.rho,
        B_norm=np.linalg.norm(B),
        B_over_D=np.linalg.norm(B) / mass,
        light_u_GeV=su[:3],
        heavy_U_GeV=su[3],
        light_d_GeV=sd[:3],
        heavy_D_GeV=sd[3],
        heavy_34_GeV=np.linalg.svd(blocks[2], compute_uv=False)[::-1],
        J_CKM=jac,
        V_CKM_abs=abs(V),
        gamma_CKM_rad=gam,
        max_relative_residual=np.max(abs(residuals)),
        arg_det_tree_rad=phase,
        unitarity_err=np.max(abs(V.conj().T @ V - np.eye(3))),
    )
    return Quarks(B, mass, YE * pot.rho, f1, f2, blocks, results)


# SU(6) above the common GUT matching scale. Weyl, complex and real
# scalar index sums in the normalization T(fund)=1/2.
SUM_T6 = np.array([(3 * 4 + 3 * 4 + 4 + 4 + 4 + 4) * 0.5, 2 + 10 * 4, 6])
B6 = 11 * 6 / 3 - np.array([2 / 3, 1 / 3, 1 / 6]) @ SUM_T6
assert np.isclose(B6, -19 / 3)


def nda(a6c):
    """a6c denotes alpha_6^{-1}(M_c). Hold g4 at M_c for the 5D estimate."""
    g2 = 4 * PI / a6c
    cross = 12 * PI**2 * M_C / (6 * g2)
    return dict(
        g6_squared=g2,
        factor_2piR=M_GRAV / cross,
        factor_piR=M_GRAV_PI / (2 * cross),
        crossing_2piR_GeV=cross,
        crossing_piR_GeV=2 * cross,
    )


def run_color(thresholds):
    """List of (name, Dirac triplet count, threshold). b=11-2*N_f/3."""
    a = 1 / 0.1180
    b = 7.0
    mu = M_Z
    trace = []
    for name, n, m in sorted(thresholds, key=lambda row: row[2]):
        assert mu <= m <= M_G
        a += b / (2 * PI) * math.log(m / mu)
        b -= 2 * n / 3
        mu = m
        trace.append(dict(field=name, n_dirac=n, mu=m, alpha3_inv=a, b3_after=b))
    aG = a + b / (2 * PI) * math.log(M_G / mu)
    ac = aG + B6 / (2 * PI) * math.log(M_C / M_G)
    independent = 1 / 0.1180 + (
        7 * math.log(M_G / M_Z)
        + B6 * math.log(M_C / M_G)
        - sum(2 * n / 3 * math.log(M_G / m) for _, n, m in thresholds)
    ) / (2 * PI)
    assert abs(ac - independent) < 1.0e-12 and ac > 0
    return dict(inv_alpha_GUT=aG, inv_alpha_c=ac, thresholds=trace, **nda(ac))


X_STEPS = [(f"X{i + 1}", 2, m) for i, m in enumerate(MX)]
# Comparison only. The former b3 shifts of -16/3 per quartet are
# equivalent to *eight* Dirac triplets each. Use the former rounded inputs.
OLD_QUARTETS = [("D (old counting)", 8, 1.964e4), ("E (old counting)", 8, 1.964e8)]
REVIEW = run_color(OLD_QUARTETS + X_STEPS)
# Adopt the smaller review scale for a common conservative EFT test.
# It is not the physical strong-coupling scale of the recounted spectrum.
WORK = REVIEW["crossing_2piR_GeV"]
REFERENCE_D = YD * singlet_vacuum(WORK).rho


def color_running(q):
    before = run_color(OLD_QUARTETS)
    common = run_color([("D", 4, 1.964e4), ("E", 4, 1.964e8)] + X_STEPS)
    # At tree level two D mix with the light SM rows and the two
    # remaining D mix with X. Take the actual singular values here.
    exact_X = [(f"X{i + 1}", 2, m) for i, m in enumerate(q.results["heavy_34_GeV"][1:])]
    phys = run_color(
        [
            ("D34", 2, q.results["heavy_34_GeV"][0]),
            ("U", 1, q.results["heavy_U_GeV"]),
            ("D", 1, q.results["heavy_D_GeV"]),
            ("E", 4, q.mass_E),
        ]
        + exact_X
    )
    delta = -(4 / 3) / (2 * PI) * np.log(M_G / MX)
    change_DE = (8 / 3) / (2 * PI) * sum(math.log(M_G / m) for _, _, m in OLD_QUARTETS)
    assert abs(before["inv_alpha_c"] + delta.sum() - REVIEW["inv_alpha_c"]) < 1.0e-12
    assert abs(common["inv_alpha_c"] - change_DE - REVIEW["inv_alpha_c"]) < 1.0e-12
    assert np.isclose(phys["thresholds"][-1]["b3_after"], -7 / 3)
    # SU(6) index above M_G agrees with the total low-energy colored
    # fermion index after all the thresholds have been crossed.
    assert sum(t["n_dirac"] for t in phys["thresholds"]) + 6 == SUM_T6[0]
    # The historical comparison starts with six active flavors at M_Z.
    # A diagnostic of that convention, delaying the sixth to 2 M_Z.
    top_shift = (11 - 2 * 5 / 3 - 7) * math.log(2) / (2 * PI)
    assert math.isclose(top_shift, math.log(2) / (3 * PI))
    return dict(
        M_GUT=M_G,
        M_c=M_C,
        M_grav=M_GRAV,
        M_grav_piR=M_GRAV_PI,
        b6=B6,
        T6_sums=SUM_T6,
        delta_inv_alpha_X=delta,
        delta_DE=change_DE,
        delta_if_sixth_flavor_at_2MZ=top_shift,
        original=before,
        old_DE_plus_X=REVIEW,
        four_each_common_plus_X=common,
        physical=phys,
        working_cutoff_GeV=WORK,
        working_over_Mc=WORK / M_C,
        physical_factor_2piR_at_working=WORK / phys["crossing_2piR_GeV"],
    )


def real_splitting_test(q, cutoff=WORK):
    """Vary just rho D^T Omega T_R1 D^c, holding the original fit fixed.

    For a real coefficient c the vector-like determinant changes sign
    when |c| v_T/cutoff exceeds y_D. The perturbed point is not a refit.
    """
    omega = np.kron(np.eye(2), [[0.0, 1.0], [-1.0, 0.0]])
    tr = np.diag([1.0, -1.0, 0.0, 0.0])
    assert np.allclose(tr.T @ omega + omega @ tr, 0)
    assert np.allclose((omega @ tr).T, omega @ tr)
    paired_tr = omega @ tr @ omega.T
    h = VT / cutoff
    crit = YD / h
    records = []
    for c in (0.0, 0.5 * crit, 2 * crit, 1.0):
        # Direct determinant in the original symplectic basis.
        ratio = np.linalg.det(omega @ (YD * np.eye(4) + c * h * tr)) / np.linalg.det(YD * omega)
        # Check using the four colored mass matrices including the B rows.
        product = 1.0 + 0.0j
        for k, m in enumerate(q.matrices):
            shifted = m.copy()
            shifted[3, 3] *= 1 + c * h * paired_tr[k, k] / YD
            product *= np.linalg.det(shifted) / np.linalg.det(m)
        np.testing.assert_allclose([ratio, product], 1 - (c / crit) ** 2, rtol=1.0e-12)
        records.append(dict(c=c, det_ratio=ratio, phase_magnitude_rad=abs(np.angle(product))))
    assert records[-1]["det_ratio"] < 0
    return dict(critical_abs_c=crit, unit_yukawa_shift=h, variations=records)

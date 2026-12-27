#!/usr/bin/env python3
"""Linear-response illustrations for PC-008434, solution.md Sec. 7.

Theorem 3 (normal-state Hall rounding), two examples outside its bounds,
the restricted Theorem 4 (an optically active transition surface), and a
weak-pairing test of Hall rounding. The existence and zero-absorption
arguments are analytic. The checks here are numerical illustrations.
"""
import json
import numpy as np


def fhs_chern(d_fn, nk=64):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dx, dy, dz = d_fn(KX, KY)
    E = np.sqrt(dx**2 + dy**2 + dz**2)
    a = dx - 1j * dy; b = E + dz
    nrm = np.sqrt(np.abs(a) ** 2 + np.abs(b) ** 2)
    mask = nrm < 1e-10
    u = np.where(mask, 1.0 + 0j, a / np.where(mask, 1.0, nrm))
    v = np.where(mask, 0.0 + 0j, -b / np.where(mask, 1.0, nrm))
    Ux = np.conj(u) * np.roll(u, -1, axis=0) + np.conj(v) * np.roll(v, -1, axis=0)
    Uy = np.conj(u) * np.roll(u, -1, axis=1) + np.conj(v) * np.roll(v, -1, axis=1)
    Ux /= np.abs(Ux); Uy /= np.abs(Uy)
    plaq = Ux * np.roll(Uy, -1, axis=0) / (np.roll(Ux, -1, axis=1) * Uy)
    return float(np.sum(np.angle(plaq)) / (2.0 * np.pi))


def kubo_sigma_xy_2band(dv_fn, omega, nk=96):
    """Compute Re sigma_xy(omega) in units of e^2/h for 2-band insulator H = d.sigma,
    for 0 <= omega < min gap.
    Exact formula: (e^2/h) * (1/(2pi)) int d^2k Omega_v(k) * Delta(k)^2 / (Delta(k)^2 - omega^2),
    where Omega_v(k) = +(1/2) d_hat . (d_x d_hat x d_y d_hat)."""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dx, dy, dz, vx_x, vx_y, vx_z, vy_x, vy_y, vy_z = dv_fn(KX, KY)
    E = np.sqrt(dx**2 + dy**2 + dz**2)
    Delta = 2.0 * E
    # Berry curvature of lower band: Omega = + d . (d_x d x d_y d) / (2 E^3)
    cx = vx_y * vy_z - vx_z * vy_y
    cy = vx_z * vy_x - vx_x * vy_z
    cz = vx_x * vy_y - vx_y * vy_x
    Om = (dx * cx + dy * cy + dz * cz) / (2.0 * E**3)
    # (1/(2pi)) int_BZ Omega d^2k = 2*pi * mean(Omega) for unit cell area 1.
    C_kubo = float(2.0 * np.pi * np.mean(Om))
    wt = Delta**2 / (Delta**2 - omega**2)
    sig_xy = float(2.0 * np.pi * np.mean(Om * wt))
    # Mesh extrema are diagnostic only. See main() for rigorous input bounds.
    V_x = np.sqrt(vx_x**2 + vx_y**2 + vx_z**2)
    V_y = np.sqrt(vy_x**2 + vy_y**2 + vy_z**2)
    V_max = float(max(np.max(V_x), np.max(V_y)))
    D_min = float(np.min(Delta))
    return C_kubo, sig_xy, D_min, V_max


def qwz(m):
    def f(kx, ky):
        z = np.zeros_like(kx)
        return (np.sin(kx), np.sin(ky), m - np.cos(kx) - np.cos(ky),
                np.cos(kx), z, np.sin(kx), z, np.cos(ky), np.sin(ky))
    return f


def chern2_slice(m=1.0):
    """Double-Weyl slice in Section 7.1 (|C|=2):
    d = (cos kx - cos ky, sin kx sin ky, m - cos kx - cos ky)."""
    def f(kx, ky):
        z = np.zeros_like(kx)
        return (np.cos(kx) - np.cos(ky), np.sin(kx) * np.sin(ky), m - np.cos(kx) - np.cos(ky),
                -np.sin(kx), np.cos(kx) * np.sin(ky), np.sin(kx),
                np.sin(ky), np.sin(kx) * np.cos(ky), np.sin(ky))
    return f


def doubled_qwz():
    """Square-lattice |C|=2 insulator from QWZ with kx replaced by 2*kx:
    d = (sin(2kx), sin(ky), 1.0 - cos(2kx) - cos(ky))."""
    def f(kx, ky):
        z = np.zeros_like(kx)
        return (np.sin(2 * kx), np.sin(ky), 1.0 - np.cos(2 * kx) - np.cos(ky),
                2 * np.cos(2 * kx), z, 2 * np.sin(2 * kx),
                z, np.cos(ky), np.sin(ky))
    return f


def skyrmion_dipole_counterexample(w1=0.2, Delta0=1.0):
    """Two disjoint disks with Chern contributions +32 and -32.
    Solve for the second gap so the weighted Hall sum is one at w1=0.2.
    """
    M = 32
    Da = Delta0
    fa = Da**2 / (Da**2 - w1**2)
    fb = fa - 1.0 / M
    Db = float(np.sqrt(w1**2 * fb / (fb - 1.0)))
    assert Da < Db <= 2.0 * Da

    # Radial midpoint check after analytic integration over the polar angle.
    r0 = 0.9
    nr = 200
    us = (np.arange(nr) + 0.5) / nr
    du = 1.0 / nr
    def smooth_f(u):
        # C^infty from pi at u=0 to 0 at u=1, flat to all orders at u=0,1
        e1 = np.exp(-1.0 / u)
        e2 = np.exp(-1.0 / (1.0 - u))
        return np.pi * (1.0 - e1 / (e1 + e2))
    # Central difference for the radial derivative.
    h = 1e-7
    fu = smooth_f(us)
    fpu = (smooth_f(us + h) - smooth_f(us - h)) / (2.0 * h)
    # f falls from pi to zero, so angular winding -M gives charge +M.
    om_a_int = float(np.sum(0.5 * np.sin(fu) * fpu * (-M) * du))
    om_b_int = float(np.sum(0.5 * np.sin(fu) * fpu * (+M) * du))
    C_total = om_a_int + om_b_int
    sig_xy = om_a_int * (Da**2 / (Da**2 - w1**2)) + om_b_int * (Db**2 / (Db**2 - w1**2))
    # Max velocity |d/dk d| = max |R * f'(u) / r0, R * M * sin(f) / (u * r0)|
    # These sampled velocities approximate a lower bound on the supremum.
    v_disk_a = float(max(np.max(0.5 * Da * np.abs(fpu) / r0),
                         np.max(0.5 * Da * M * np.abs(np.sin(fu)) / (us * r0))))
    v_disk_b = float(max(np.max(0.5 * Db * np.abs(fpu) / r0),
                         np.max(0.5 * Db * M * np.abs(np.sin(fu)) / (us * r0))))
    return {
        "M": M, "w1": w1, "Delta_a": Da, "Delta_b": Db,
        "C_disk_a": om_a_int, "C_disk_b": om_b_int, "C_total": C_total,
        "Re_sigma_xy_at_w1": sig_xy,
        "V_max_sampled_in_disks": max(v_disk_a, v_disk_b),
        "gap_range": [Da, 2.0 * Da],
    }


def triangle_molecule_demo():
    """Two-frequency example with two species of isolated triangles.
    Unit-radius columns are normalized basis vectors. The physical radii
    and integer multiplicities are computed after the two-by-two solve.
    """
    # Equilateral triangle vertices r_k = a_r (cos(2pi k/3), sin(2pi k/3)), hopping -t e^{i Phi/3}
    def tri_sig_xy(t, phi, omegas, radius=1.0):
        # 3x3 Hermitian matrix
        p = np.exp(1j * phi / 3.0)
        H = np.array([[0, -t * p, -t * np.conj(p)],
                      [-t * np.conj(p), 0, -t * p],
                      [-t * p, -t * np.conj(p), 0]], dtype=complex)
        ev, vecs = np.linalg.eigh(H)
        # Position operators for radius a_r.
        angs = np.array([0.0, 2 * np.pi / 3, 4 * np.pi / 3])
        X = radius*np.diag(np.cos(angs)).astype(complex)
        Y = radius*np.diag(np.sin(angs)).astype(complex)
        # velocity operators v_j = i [H, r_j]
        # Kubo: Re sigma_xy(w) = sum_{m>0} (-2 Im(r^x_{0m} r^y_{m0})) * D_m^2 / (D_m^2 - w^2)
        # (in units of e^2/h, multiply by 2pi)
        u0 = vecs[:, 0]
        res = []
        oms = []
        gaps = []
        for m in (1, 2):
            um = vecs[:, m]
            Dm = float(ev[m] - ev[0])
            rx = np.vdot(u0, X @ um)
            ry = np.vdot(um, Y @ u0)
            Om_m = float(-2.0 * np.imag(rx * ry))
            oms.append(Om_m)
            gaps.append(Dm)
        for w in omegas:
            s = sum(om * (D**2 / (D**2 - w**2)) for om, D in zip(oms, gaps))
            res.append(float(2.0 * np.pi * s))
        return np.array(res), gaps, oms

    omegas = [0.15, 0.35]
    # Two distinct triangle species with different hoppings t1, t2 (both min gap >= 1.0!)
    s1, g1, o1 = tri_sig_xy(t=1.0, phi=0.7, omegas=omegas)
    s2, g2, o2 = tri_sig_xy(t=2.0, phi=0.7, omegas=omegas)
    S = np.column_stack([s1, s2])
    det = float(np.linalg.det(S))
    target = np.array([1.0, 1.0])  # Target rounded Hall data.
    weights = np.linalg.solve(S, target)
    # Reversing flux reverses the sign. The signal scales as radius^2.
    counts = np.floor(4*np.abs(weights)).astype(int) + 1
    radii = np.sqrt(np.abs(weights) / counts)
    fluxes = 0.7 * np.sign(weights)
    physical = sum(n * tri_sig_xy(t, phi, omegas, radius)[0]
                   for n, t, phi, radius in zip(counts, [1., 2.], fluxes, radii))
    assert np.all(radii < .5) and np.linalg.norm(physical - target) < 1e-8
    return {
        "omegas": omegas,
        "species1_t1_phi0.7": {"gaps": g1, "Om": o1, "sig_xy": s1.tolist()},
        "species2_t2_phi0.7": {"gaps": g2, "Om": o2, "sig_xy": s2.tolist()},
        "det_S": det,
        "target_sig_xy": target.tolist(),
        "weights_signed_flux": weights.tolist(),
        "integer_counts": counts.tolist(), "radii": radii.tolist(),
        "fluxes": fluxes.tolist(),
        "physical_residual": float(np.linalg.norm(physical - target)),
        "check_residual": float(np.linalg.norm(S @ weights - target)),
    }


def weyl_shell_xx(w, n):
    """Unbroadened Re sigma_xx for d=(sin x, sin y, 2-cos x-cos y-cos z).

    With p=d(k)=(w/2)*u the radial delta function contributes (w/2)^2/2.
    Each direction u has two preimages for 0<w<=0.5. The two sheets have
    the same |Jacobian| and |v_x(vc)|^2. Units e=hbar=a=1.
    """
    assert 0 < w <= 0.5
    r = w / 2
    uz, weights = np.polynomial.legendre.leggauss(n)
    uz = uz[:, None]
    phi = np.arange(2*n) * (np.pi/n)
    ux = np.sqrt(1 - uz**2) * np.cos(phi)
    uy = np.sqrt(1 - uz**2) * np.sin(phi)
    px, py = r*ux, r*uy
    cx, cy = np.sqrt(1 - px**2), np.sqrt(1 - py**2)
    cz = 2 - cx - cy - r*uz
    assert np.max(np.abs(cz)) < 1
    jac = cx * cy * np.sqrt(1 - cz**2)
    # d_x'=(cos x,0,sin x). Subtract its component parallel to d.
    v2 = 1 - (cx*ux + px*uz)**2
    angular = np.sum(weights[:, None] * v2 / jac) * np.pi/n
    return float((np.pi/w) * r**2 * angular / (2*np.pi)**3)


def dark_weyl_check(w=0.25):
    """Smooth Weyl model of Sec. 7.2. Sample both signs of d_z and k_z.
    Only points on the requested surface are used. The global argument
    excluding other solutions and proving zero absorption is in solution.md.
    """
    a, b = 0.03, 0.08
    def d(k):
        x, y, z = np.moveaxis(k, -1, 0)
        q = (2 - np.cos(x) - np.cos(y) - np.cos(z))/5
        # C-infinity bump, chi(0)=1 and chi=0 with all derivatives at |q|>=b.
        u2 = (q/b)**2
        chi = np.zeros_like(q)
        mask = u2 < 1
        chi[mask] = np.exp(-u2[mask] / (1 - u2[mask]))
        return np.stack([a * chi * np.sin(x), a * chi * np.sin(y), q], axis=-1)

    def jacobian(k):
        step = 1e-6
        return np.stack([(d(k+h) - d(k-h))/(2*step) for h in step*np.eye(3)], axis=-1)

    gap_bound = 2*np.sqrt(b*b + 2*a*a)
    assert gap_bound < 0.2 < w
    nodes = np.array([[0., 0., -np.pi/2], [0., 0., np.pi/2]])
    assert np.max(np.abs(d(nodes))) < 1e-15
    det = np.linalg.det(jacobian(nodes))
    np.testing.assert_allclose(det, [-a*a/5, a*a/5], rtol=1e-8)
    near = np.array([[0., 0., np.arccos(-0.1)]])  # q=0.02, inside the bump
    def gap_and_velocity_squared(k):
        dv = d(k)
        norm = np.linalg.norm(dv, axis=-1)
        # The interband part is perpendicular to d, for each driving axis.
        projected = np.cross(dv[:, None, :]/norm[:, None, None],
                             jacobian(k).swapaxes(1, 2))
        return 2*norm, np.sum(projected**2, axis=-1)

    grid = np.linspace(-np.pi, np.pi, 64, endpoint=False)
    x, y = np.meshgrid(grid, grid, indexing='ij')
    samples = []
    for q in [-w/2, w/2]:
        cz = 2 - np.cos(x) - np.cos(y) - 5*q
        ok = np.abs(cz) < 1
        for sign in [-1, 1]:
            samples.append(np.column_stack((x[ok], y[ok], sign*np.arccos(cz[ok]))))
    shell = np.vstack(samples)
    gap, v2 = gap_and_velocity_squared(shell)
    gap_near, v2_near = gap_and_velocity_squared(near)
    np.testing.assert_allclose(gap, w, atol=1e-14, rtol=0)
    assert np.max(v2) < 1e-18 and v2_near[0, 0] > 0
    return {
        "a": a, "b": b, "node_separation": float(np.pi),
        "node_det_finite_difference": det.tolist(),
        "max_gap": float(2*np.linalg.norm(d(np.full((1, 3), np.pi)))),
        "gap_upper_bound_inside_bump": float(gap_bound),
        "omega": w, "shell_samples": len(shell),
        "max_shell_gap_error": float(np.max(np.abs(gap-w))),
        "max_shell_interband_v_squared_by_axis": np.max(v2, axis=0).tolist(),
        "inside_bump_control": {"gap": float(gap_near[0]),
                                "interband_vx_squared": float(v2_near[0, 0])},
    }


def weyl_vs_trivial_theorem_b():
    """Restricted Theorem 4. The old Gaussian samples are finite-grid checks
    only. The lattice shell integral is evaluated separately at eta=0."""
    w1 = 0.25
    def sig_xx_3d(m0, scale, eta, nk):
        # Even in each k component, use the positive octant of a shifted grid.
        kh = (np.arange(nk//2) + 0.5) * (2*np.pi/nk)
        x, y, z = np.meshgrid(kh, kh, kh, indexing="ij", sparse=True)
        dx = scale * np.sin(x)
        dy = scale * np.sin(y)
        dz = scale * (m0 - np.cos(x) - np.cos(y) - np.cos(z))
        E = np.sqrt(dx**2 + dy**2 + dz**2)
        D = 2.0 * E
        dvx = dx * (scale * np.cos(x)) + dz * (scale * np.sin(x))
        vvc2 = scale**2 - (dvx / E)**2
        delta_w = np.exp(-0.5 * ((D - w1)/eta)**2) / (np.sqrt(2*np.pi)*eta)
        return float((np.pi/w1) * np.mean(vvc2 * delta_w))

    rows = {}
    for label, m0, sc, nk in [
        ("Weyl_SM_m2_scale1", 2.0, 1.0, 128),
        ("Trivial_m4_scale1", 4.0, 1.0, 64),
        ("Narrow_Weyl_SM_m2_scale0.02", 2.0, 0.02, 64),
    ]:
        rows[label] = {
            "nk": nk, "m": m0, "scale": sc,
            "gap_min_exact": 2*sc*max(m0-3, 0), "gap_max_exact": 2*sc*(m0+3),
            "Re_sigma_xx_w0.25": {f"eta_{eta}": sig_xx_3d(m0, sc, eta, nk)
                                   for eta in [0.05, 0.03, 0.02]},
        }
    shell = {str(n): weyl_shell_xx(w1, n) for n in (4, 8, 16, 32)}
    # On |u_x|<=1/2 the matrix element is bounded below and the Jacobian
    # is at most one. The area of the spherical strip is 2*pi.
    r = w1/2
    lower = float(np.pi*r**2/(w1*(2*np.pi)**3) * (2*np.pi)*(1-((1+r)/2)**2))
    assert abs(shell["16"] - shell["32"]) < 1e-13 and shell["32"] >= lower > 0
    return {
        "w1": w1, "units": "e=hbar=a=1",
        "gaussian_samples_on_fixed_grids": rows,
        "weyl_bright_shell_xx_by_polar_order": shell,
        "weyl_bright_shell_xx_analytic_lower_bound": lower,
        "continuum_2nodes_leading_term": float(w1/(12*np.pi)),
        "weyl_dark_shell": dark_weyl_check(w1),
    }


def paired_qwz_closed_form(x, y, pairing, omega):
    """Independent sector trace and continuum bound in Section 7.3.

    The Pauli charge vertices flip the eigenvalue of tau_x sigma_x.
    The two cross-sector transitions have the same denominator and their
    equal numerators cancel the Nambu factor 1/2. This computation needs
    neither a choice of eigenvectors nor a numerical momentum derivative.
    """
    sx, sy, cx, cy = np.sin(x), np.sin(y), np.cos(x), np.cos(y)
    mass = 1 - cx - cy
    def energy_and_projection(p):
        m = mass + p
        energy = np.sqrt(sx**2 + sy**2 + m**2)
        dot = -sx**2*cy - sy**2*cx + m*cx*cy  # d . (d_x cross d_y)
        return energy, dot/energy

    ep, vp = energy_and_projection(pairing)
    em, vm = energy_and_projection(-pairing)
    value = float(2*np.pi*np.mean((vp+vm)/((ep+em)**2 - omega**2)))
    a = abs(pairing)
    d0 = 4 - omega**2
    assert a < 1 and 0 < omega < 2*(1-a)
    change = float(2*np.pi*(2*a/((1-a)*d0) + 8*a**2/d0**2))
    normal_error = float(np.pi*omega**2/d0)  # Theorem 3, V=1 and Delta0=2
    return value, change, normal_error + change


def paired_qwz_hall(nk, pairing, omega=0.02):
    """QWZ, chemical potential 0, onsite singlet pairing i*pairing*sigma_y.

    H(k,A) = [[h(k+A), i p sy],[-i p sy, -h^T(-k+A)]].
    The electrical vertex d_A H and the Berry derivative d_k H have opposite
    signs in the hole block. Charge response also needs the Nambu factor 1/2.
    """
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    x, y = np.meshgrid(ks, ks, indexing="ij")
    def pauli(dx, dy, dz):
        return np.stack([dz, dx - 1j*dy, dx + 1j*dy, -dz],
                        axis=-1).reshape(x.shape + (2, 2))

    def blocks(x, y):
        values = qwz(1.0)(x, y)
        return [pauli(*values[j:j+3]) for j in (0, 3, 6)]

    def nambu(particle, hole, sign=-1):
        mat = np.zeros(x.shape + (4, 4), dtype=complex)
        mat[..., :2, :2] = particle
        mat[..., 2:, 2:] = sign * hole.swapaxes(-1, -2)
        return mat

    h, vx, vy = blocks(x, y)
    hminus, vxminus, vyminus = blocks(-x, -y)
    H = nambu(h, hminus)
    P = pairing * np.array([[0., 1.], [-1., 0.]])
    H[..., :2, 2:], H[..., 2:, :2] = P, P.T
    E, U = np.linalg.eigh(H)
    occ, emp = U[..., :, :2], U[..., :, 2:]
    D = E[..., None, 2:] - E[..., :2, None]
    assert np.min(D) >= 2*(1-abs(pairing)) - 1e-12 > omega

    def offdiag(v):
        return occ.conj().swapaxes(-1, -2) @ v @ emp

    def response(hole_sign, w):
        X = offdiag(nambu(vx, vxminus, sign=hole_sign))
        Y = offdiag(nambu(vy, vyminus, sign=hole_sign))
        terms = -2*np.imag(X * Y.conj()) / (D**2 - w**2)
        return float(2*np.pi * np.mean(terms.sum(axis=(-2, -1))))

    sigma = 0.5 * response(-1, omega)
    chern = response(+1, 0.)
    closed, change, rounding_error = paired_qwz_closed_form(x, y, pairing, omega)
    assert abs(closed - sigma) < 1e-12
    assert abs(sigma + 1) < rounding_error < 0.5
    if pairing == 0:
        normal_sigma = kubo_sigma_xy_2band(qwz(1.0), omega, nk)[1]
        assert abs(sigma - normal_sigma) < 1e-12
    assert abs(chern + 2) < 1e-6 and round(sigma) == -1
    return {"nk": nk, "pairing": pairing, "omega": omega,
            "min_transition_sampled": float(np.min(D)),
            "min_transition_lower_bound": 2*(1-abs(pairing)),
            "C_BdG_Kubo_convention": chern,
            "Re_sigma_xy_e2_over_h": sigma, "rounded": round(sigma),
            "sector_trace_sigma": closed,
            "matrix_vs_sector_abs_diff": abs(closed - sigma),
            "hall_change_upper_bound": change,
            "abs_error_from_minus_one_upper_bound": rounding_error}


def main():
    print("=== 1. Theorem 3 (weak-field Re sigma_xy(w1) -> exact C) ===")
    # Analytic (gap lower, velocity upper) bounds, derived in Section 7.1.
    models_a = {
        "QWZ_m3_C0": (qwz(3.0), 2., 1.),
        "QWZ_m1_absC1": (qwz(1.0), 2., 1.),
        "Doubled_QWZ_absC2": (doubled_qwz(), 2., 2.),
        "MultiWeyl_H2_slice_m1_absC2": (chern2_slice(1.0), 1.29, np.sqrt(2.)),
    }
    w_test = 0.02
    thm_a = {}
    for name, (fn, gap, velocity) in models_a.items():
        C_k, sig, D_min, V_max = kubo_sigma_xy_2band(fn, w_test, nk=96)
        bound = float(4*np.pi*(velocity/gap)**2 * w_test**2/(gap**2 - w_test**2))
        C_fhs = fhs_chern(lambda x, y: fn(x, y)[:3], nk=96)
        assert abs(C_k + C_fhs) < 1e-10
        assert D_min >= gap-1e-13 and V_max <= velocity+1e-13
        err = abs(sig - round(C_k))
        assert err <= bound < 0.5
        thm_a[name] = {
            "C_kubo": C_k, "Re_sigma_xy": sig, "rounded": int(round(sig)),
            "abs_err": err, "explicit_bound": bound,
            "bound_holds": bool(err <= bound),
            "D_min_sampled": D_min, "V_max_sampled": V_max, "omega": w_test,
            "gap_lower_bound": gap, "velocity_upper_bound": float(velocity),
            "nk": 96, "C_fhs": C_fhs,
        }
        print(f"  {name:26s}: C={C_k:+.6f}, sig_xy={sig:+.6f}, err={err:.3e} <= bound={bound:.3e} ({err <= bound})")

    print("\n=== 2. Counterexample A1: C=0 skyrmion-antiskyrmion Berry dipole ===")
    ce_a1 = skyrmion_dipole_counterexample(w1=0.2, Delta0=1.0)
    print(json.dumps(ce_a1, indent=2))

    print("\n=== 3. Counterexample A2: 3-site flux-threaded molecules (two frequencies) ===")
    ce_a2 = triangle_molecule_demo()
    print(json.dumps(ce_a2, indent=2))

    print("\n=== 4. Theorem 4 with an optically active patch and counterexamples ===")
    thm_b = weyl_vs_trivial_theorem_b()
    print(json.dumps(thm_b, indent=2))

    print("\n=== 5. Weakly paired QWZ, charge Hall vs BdG Chern number ===")
    paired = [paired_qwz_hall(n, p) for n in (32, 64, 96) for p in (0., 0.05)]
    print(json.dumps(paired, indent=2))

    out = {
        "theorem_A": thm_a,
        "counterexample_A1_berry_dipole": ce_a1,
        "counterexample_A2_triangle_molecule": ce_a2,
        "theorem_B_and_narrow_weyl": thm_b,
        "weakly_paired_QWZ": paired,
    }
    with open("positive_theorems_data.json", "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Saved positive_theorems_data.json")


if __name__ == "__main__":
    main()

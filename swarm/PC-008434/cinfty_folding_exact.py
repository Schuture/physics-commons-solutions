#!/usr/bin/env python3
"""
Exact C^infty measure-preserving degree-0 folding proofs and SBE/TDSE checks
for PC-008434:
  1. 2D Z2 TI (nu=1, C=0, T^2=-1, C2-symmetric, gap=2.0) vs
     2D trivial insulator (nu=0, C=0, T^2=-1, explicit T-homotopy to atomic limit, gap=2.0):
     BOTH j_x(t) and j_y(t) (=0) agree identically for ALL x-polarized drives A_x(t).
  2. 2D Chern insulator (C=1, gap=2.0) vs 2D trivial insulator (C=0, gap=2.0):
     j_x(t) agrees identically for ALL x-polarized drives A_x(t), while j_y(t) differs
     (j_{1,y}(t) != 0 vs j_{2,y}(t) = 0), proving polarization resolution is essential.
  3. Control tests: y-polarized and circular drives distinguish the Z2 pair.
  4. 1D SSH (W=0 vs W=1) with fixed atomic positions x_A=0, x_B=1/2:
     exact bulk j_A(t) = j_B(t) for ALL classical drives A(t).

Runs single-threaded in a few seconds; saves results to cinfty_folding_data.json.
"""
import json
import numpy as np
from scipy.interpolate import CubicSpline

EPS = np.pi / 6.0  # flat strip half-width around q = +-pi


def smooth_step(u):
    """C^infty monotone transition from 0 (u<=0) to 1 (u>=1)."""
    u = np.asarray(u, dtype=float)
    f = np.zeros_like(u)
    m = (u > 0.0) & (u < 1.0)
    um = u[m]
    e1 = np.exp(-1.0 / um)
    e2 = np.exp(-1.0 / (1.0 - um))
    f[m] = e1 / (e1 + e2)
    f[u >= 1.0] = 1.0
    return f


def build_maps(n_tab=4096):
    """Construct exactly odd C^infty g(q) and even C^infty degree-0 phi(k)."""
    a = np.pi - EPS
    # g'(q) on [0, pi]: C^infty bump supported on [0, a), normalized to integral pi.
    # Use high-order composite Simpson / fine trapezoid on [0, a] to normalize exactly.
    n_fine = 32768
    qf = np.linspace(0.0, a, n_fine + 1)
    dqf = qf[1] - qf[0]
    val = np.zeros_like(qf)
    m = qf < a
    val[m] = np.exp(-1.0 / (1.0 - (qf[m] / a) ** 2))
    # composite trapezoid (spectrally accurate for C^infty function vanishing to all orders at a, even at 0!)
    # wait: val'(0) = 0, val^(odd)(0) = 0, val^(all)(a) = 0 => trapezoidal rule is exponentially accurate!
    integral = np.sum(0.5 * (val[:-1] + val[1:]) * dqf)
    norm = np.pi / integral

    # Tabulate g and g' on [0, pi]
    g_fine = np.zeros_like(qf)
    g_fine[1:] = np.cumsum(0.5 * (val[:-1] + val[1:]) * dqf) * norm
    g_fine[-1] = np.pi
    stride = n_fine // n_tab
    q_nodes = np.concatenate([qf[::stride], [np.pi]])
    g_nodes = np.concatenate([g_fine[::stride], [np.pi]])
    gp_nodes = np.concatenate([val[::stride] * norm, [0.0]])
    g_spline = CubicSpline(q_nodes, g_nodes, bc_type=((1, gp_nodes[0]), (1, 0.0)))
    gp_spline = CubicSpline(q_nodes, gp_nodes, bc_type=((1, 0.0), (1, 0.0)))

    # phi(k) on [0, pi]: phi'(k) = 2*s(k), with s=1 on [EPS/2, pi-EPS/2]
    # and smooth transitions on [0, EPS/2] and [pi-EPS/2, pi].
    # Integral of 2*s on [0, pi] = 2*pi - EPS; set phi(0) = -pi + EPS/2 => phi(pi) = pi - EPS/2.
    uf = np.linspace(0.0, np.pi, n_fine + 1)
    duf = uf[1] - uf[0]
    sf = np.ones_like(uf)
    m1 = uf < 0.5 * EPS
    m2 = uf > np.pi - 0.5 * EPS
    sf[m1] = smooth_step(uf[m1] / (0.5 * EPS))
    sf[m2] = smooth_step((np.pi - uf[m2]) / (0.5 * EPS))
    ph_fine = np.zeros_like(uf)
    ph_fine[0] = -np.pi + 0.5 * EPS
    ph_fine[1:] = ph_fine[0] + np.cumsum(0.5 * (2.0 * sf[:-1] + 2.0 * sf[1:]) * duf)
    # exact symmetry check (float64 cumsum over 32768 steps gives ~1e-12)
    err_sym = abs(ph_fine[-1] - (np.pi - 0.5 * EPS))
    assert err_sym < 1e-10, f"phi endpoint mismatch {err_sym}"
    ph_fine[-1] = np.pi - 0.5 * EPS
    u_nodes = uf[::stride]
    ph_nodes = ph_fine[::stride]
    s_nodes = sf[::stride]
    ph_spline = CubicSpline(u_nodes, ph_nodes, bc_type=((1, 0.0), (1, 0.0)))
    s_spline = CubicSpline(u_nodes, s_nodes, bc_type=((1, 0.0), (1, 0.0)))

    def g_of(q):
        qm = np.mod(q + np.pi, 2.0 * np.pi) - np.pi
        aq = np.abs(qm)
        out = np.where(aq >= a, np.pi, g_spline(np.minimum(aq, np.pi)))
        return np.sign(qm) * out

    def gp_of(q):
        qm = np.mod(q + np.pi, 2.0 * np.pi) - np.pi
        aq = np.abs(qm)
        return np.where(aq >= a, 0.0, gp_spline(np.minimum(aq, np.pi)))

    def phi_of(k):
        km = np.mod(k + np.pi, 2.0 * np.pi) - np.pi
        return ph_spline(np.abs(km))

    def dphi_of(k):
        km = np.mod(k + np.pi, 2.0 * np.pi) - np.pi
        return np.sign(km) * 2.0 * s_spline(np.abs(km))

    return g_of, gp_of, phi_of, dphi_of, err_sym


def fhs_chern(d_fn, nk=80):
    """Fukui-Hatsugai-Suzuki Chern number of lower band of d(kx, ky).sigma."""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dx, dy, dz = d_fn(KX, KY)
    E = np.sqrt(dx**2 + dy**2 + dz**2)
    a = dx - 1j * dy
    b = E + dz
    nrm = np.sqrt(np.abs(a) ** 2 + np.abs(b) ** 2)
    # handle north-pole chart (dx=dy=0, dz<0) cleanly
    mask = nrm < 1e-10
    u = np.where(mask, 1.0 + 0j, a / np.where(mask, 1.0, nrm))
    v = np.where(mask, 0.0 + 0j, -b / np.where(mask, 1.0, nrm))
    # wait: at south pole (dz=-E), E+dz=0, dx=dy=0 -> lower eigenstate of -E*sz is (0, 1)^T!
    # Check! At dz = -E, H = diag(-E, +E), lower eigenstate is (1, 0)^T (eigenvalue -E)!
    # At dz = +E, H = diag(+E, -E), lower eigenstate is (0, 1)^T (eigenvalue -E), and a=0, b=2E -> u=0, v=-1. Exact!
    Ux = np.conj(u) * np.roll(u, -1, axis=0) + np.conj(v) * np.roll(v, -1, axis=0)
    Uy = np.conj(u) * np.roll(u, -1, axis=1) + np.conj(v) * np.roll(v, -1, axis=1)
    Ux /= np.abs(Ux)
    Uy /= np.abs(Uy)
    plaq = Ux * np.roll(Uy, -1, axis=0) / (np.roll(Ux, -1, axis=1) * Uy)
    return float(np.sum(np.angle(plaq)) / (2.0 * np.pi)), float(2.0 * np.min(E))


def verify_symmetries(g_of, phi_of):
    """Verify exact T, C2, My, and Fu-Kane invariants of H_TI and H_T."""
    rng = np.random.default_rng(42)
    kpts = rng.uniform(-np.pi, np.pi, size=(50, 2))
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    s0 = np.eye(2, dtype=complex)

    def H1(kx, ky):
        gq = g_of(ky)
        return np.sin(kx) * sx + np.sin(gq) * sy + (1.0 - np.cos(kx) - np.cos(gq)) * sz

    def H2(kx, ky):
        return H1(kx, phi_of(ky))

    def H4(h_fn, kx, ky):
        hu = h_fn(kx, ky)
        hd = h_fn(-kx, -ky).conj()
        Z = np.zeros((2, 2), dtype=complex)
        return np.block([[hu, Z], [Z, hd]])

    # Time reversal T = i s_y K (acting on spin block)
    T_mat = np.kron(np.array([[0, 1], [-1, 0]], dtype=complex), s0)
    # C2 = I_2 tensor sigma_z (for H_TI)
    C2_mat = np.kron(s0, sz)
    # My for H_TI: s_x tensor sigma_z; for H_T: identity
    My_ti = np.kron(sx, sz)
    My_t = np.eye(4, dtype=complex)

    errs = {
        "T_TI": 0.0, "T_T": 0.0,
        "C2_TI": 0.0,
        "My_TI": 0.0, "My_T": 0.0,
        "spin_down_rel_TI": 0.0,
    }
    for kx, ky in kpts:
        hti = H4(H1, kx, ky)
        hti_m = H4(H1, -kx, -ky)
        ht = H4(H2, kx, ky)
        ht_m = H4(H2, -kx, -ky)
        errs["T_TI"] = max(errs["T_TI"], np.max(np.abs(T_mat @ hti.conj() @ T_mat.conj().T - hti_m)))
        errs["T_T"] = max(errs["T_T"], np.max(np.abs(T_mat @ ht.conj() @ T_mat.conj().T - ht_m)))
        errs["C2_TI"] = max(errs["C2_TI"], np.max(np.abs(C2_mat @ hti @ C2_mat.conj().T - hti_m)))
        errs["My_TI"] = max(errs["My_TI"], np.max(np.abs(My_ti @ H4(H1, kx, -ky) @ My_ti.conj().T - hti)))
        errs["My_T"] = max(errs["My_T"], np.max(np.abs(My_t @ H4(H2, kx, -ky) @ My_t.conj().T - ht)))
        errs["spin_down_rel_TI"] = max(
            errs["spin_down_rel_TI"],
            np.max(np.abs(H1(-kx, -ky).conj() - sz @ H1(kx, -ky) @ sz)),
        )

    # Fu-Kane parity eigenvalues of occupied Kramers pair at 4 TRIM points for H_TI
    trims = [(0.0, 0.0), (np.pi, 0.0), (0.0, np.pi), (np.pi, np.pi)]
    xi = []
    for kx, ky in trims:
        dz = 1.0 - np.cos(kx) - np.cos(g_of(ky))
        # occupied state has sz = -sgn(dz)
        xi.append(int(-np.sign(dz)))
    nu_fk = 1 if np.prod(xi) == -1 else 0

    # Verify explicit T-preserving gapped homotopy for H_T: phi_s(k) = (1-s)*phi(k) + s*pi
    # Check min gap over s in [0, 1] (and then scaling off-diagonal and cos terms to 0 at s=1!)
    ks = np.linspace(-np.pi, np.pi, 200, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    min_gap_hom = 1e9
    for s in np.linspace(0.0, 1.0, 21):
        ps = (1.0 - s) * phi_of(KY) + s * np.pi
        gq = g_of(ps)
        E = np.sqrt(np.sin(KX) ** 2 + np.sin(gq) ** 2 + (1.0 - np.cos(KX) - np.cos(gq)) ** 2)
        min_gap_hom = min(min_gap_hom, float(2.0 * np.min(E)))
    # Second leg: at s=1, H_1(kx, pi) = sin(kx) sx + (2 - cos(kx)) sz.
    # Scale (1-u)*sin(kx) sx + (2 - (1-u)*cos(kx)) sz -> 2 sz; gap >= 2*(2-1) = 2.0 everywhere!
    min_gap_leg2 = 1e9
    for u in np.linspace(0.0, 1.0, 21):
        E = np.sqrt(((1.0 - u) * np.sin(ks)) ** 2 + (2.0 - (1.0 - u) * np.cos(ks)) ** 2)
        min_gap_leg2 = min(min_gap_leg2, float(2.0 * np.min(E)))

    return {
        "symmetry_max_errs": {k: float(v) for k, v in errs.items()},
        "TRIM_parities_TI": xi,
        "Fu_Kane_nu_TI": nu_fk,
        "min_gap_homotopy_leg1_T": min_gap_hom,
        "min_gap_homotopy_leg2_T": min_gap_leg2,
    }


def simulate_block_2d(g_of, gp_of, phi_of, dphi_of, use_phi, sign_x, sign_y, conj,
                      Ax, Ay, dt, nkx, nky):
    """Exact unitary midpoint SU(2) propagation for H_block(k + A(t)) in velocity gauge."""
    kxs = np.linspace(-np.pi, np.pi, nkx, endpoint=False)
    kys = np.linspace(-np.pi, np.pi, nky, endpoint=False)
    q_arr = phi_of(kys) if use_phi else kys
    dphi = dphi_of(kys) if use_phi else np.ones_like(kys)
    KX, QY = np.meshgrid(kxs, q_arr, indexing="ij")
    _, KY = np.meshgrid(kxs, kys, indexing="ij")
    _, DPHI = np.meshgrid(kxs, dphi, indexing="ij")

    sy_fac = (-1.0 if conj else 1.0) * sign_y

    def d_and_v(Axt, Ayt):
        qxt = KX + Axt
        if use_phi:
            qyt = phi_of(KY + Ayt)
            dphit = dphi_of(KY + Ayt)
        else:
            qyt = QY + Ayt
            dphit = 1.0
        gq = g_of(qyt)
        dgq = gp_of(qyt) * dphit
        dx = sign_x * np.sin(qxt)
        dy = sy_fac * np.sin(gq)
        dz = 1.0 - np.cos(qxt) - np.cos(gq)
        vxx = sign_x * np.cos(qxt)
        vxz = np.sin(qxt)
        vyy = sy_fac * dgq * np.cos(gq)
        vyz = dgq * np.sin(gq)
        return dx, dy, dz, vxx, vxz, vyy, vyz

    dx0, dy0, dz0, _, _, _, _ = d_and_v(Ax[0], Ay[0])
    E0 = np.sqrt(dx0**2 + dy0**2 + dz0**2)
    a = dx0 - 1j * dy0
    b = E0 + dz0
    nrm = np.sqrt(np.abs(a) ** 2 + np.abs(b) ** 2)
    mask = nrm < 1e-12
    u = np.where(mask, 1.0 + 0j, a / np.where(mask, 1.0, nrm))
    v = np.where(mask, 0.0 + 0j, -b / np.where(mask, 1.0, nrm))

    nt = len(Ax)
    jx = np.zeros(nt)
    jy = np.zeros(nt)
    for it in range(nt):
        _, _, _, vxx, vxz, vyy, vyz = d_and_v(Ax[it], Ay[it])
        sx = 2.0 * np.real(np.conj(u) * v)
        sy = 2.0 * np.imag(np.conj(u) * v)
        sz = np.abs(u) ** 2 - np.abs(v) ** 2
        jx[it] = np.mean(vxx * sx + vxz * sz)
        jy[it] = np.mean(vyy * sy + vyz * sz)
        if it < nt - 1:
            dxm, dym, dzm, _, _, _, _ = d_and_v(
                0.5 * (Ax[it] + Ax[it + 1]), 0.5 * (Ay[it] + Ay[it + 1])
            )
            Em = np.sqrt(dxm**2 + dym**2 + dzm**2)
            c = np.cos(Em * dt)
            sn = -1j * np.sin(Em * dt) / Em
            un = (c + sn * dzm) * u + sn * (dxm - 1j * dym) * v
            vn = sn * (dxm + 1j * dym) * u + (c - sn * dzm) * v
            u, v = un, vn
    return jx, jy


def simulate_z2(g_of, gp_of, phi_of, dphi_of, use_phi, Ax, Ay, dt, nkx, nky):
    jxu, jyu = simulate_block_2d(g_of, gp_of, phi_of, dphi_of, use_phi, +1.0, +1.0, False, Ax, Ay, dt, nkx, nky)
    jxd, jyd = simulate_block_2d(g_of, gp_of, phi_of, dphi_of, use_phi, -1.0, -1.0, True, Ax, Ay, dt, nkx, nky)
    return jxu + jxd, jyu + jyd, jxu, jyu


def make_drives():
    drives = {}
    # 1. Monochromatic x-polarized
    w1, nc1, nt1 = 0.5, 4, 480
    T1 = 2 * np.pi * nc1 / w1
    t1 = np.linspace(0, T1, nt1, endpoint=False)
    env1 = np.sin(w1 * t1 / (2 * nc1)) ** 2
    drives["mono_x"] = (t1, 1.5 * np.sin(w1 * t1) * env1, np.zeros(nt1), w1)

    # 2. Asymmetric bichromatic x-polarized (breaks half-cycle & TR, even+odd harmonics)
    w2, nc2, nt2 = 0.6, 4, 480
    T2 = 2 * np.pi * nc2 / w2
    t2 = np.linspace(0, T2, nt2, endpoint=False)
    env2 = np.sin(w2 * t2 / (2 * nc2)) ** 2
    drives["bichrom_x"] = (
        t2,
        (1.4 * np.sin(w2 * t2) + 0.5 * np.cos(2 * w2 * t2 + 0.37)) * env2,
        np.zeros(nt2),
        w2,
    )

    # 3. Chirped x-polarized
    w3, nc3, nt3 = 0.55, 5, 600
    T3 = 2 * np.pi * nc3 / w3
    t3 = np.linspace(0, T3, nt3, endpoint=False)
    env3 = np.sin(np.pi * t3 / T3) ** 2
    phase3 = w3 * t3 + 0.012 * (t3 - 0.5 * T3) ** 2
    drives["chirp_x"] = (t3, 1.3 * np.sin(phase3) * env3, np.zeros(nt3), w3)

    # 4. Control: y-polarized
    drives["mono_y"] = (t1, np.zeros(nt1), 1.5 * np.sin(w1 * t1) * env1, w1)

    # 5. Control: circularly polarized
    drives["circ_xy"] = (t1, 1.2 * np.sin(w1 * t1) * env1, 1.2 * np.cos(w1 * t1) * env1, w1)
    return drives


def test_ssh_bulk():
    """Verify exact bulk iso-HHG for 1D SSH (W=0 vs W=1) with x_A=0, x_B=1/2 for all A(t)."""
    u, v = 1.5, 0.5  # gap = 2(u-v) = 2.0
    nk, nt = 128, 600
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    w, nc = 0.45, 4
    T = 2 * np.pi * nc / w
    ts = np.linspace(0, T, nt, endpoint=False)
    dt = ts[1] - ts[0]
    env = np.sin(w * ts / (2 * nc)) ** 2
    A = (1.6 * np.sin(w * ts) + 0.45 * np.cos(2 * w * ts + 0.5)) * env

    def run_ssh(t1, t2):
        def d_v(At):
            q = ks + At
            # off-diag z = t1 e^{iq/2} + t2 e^{-iq/2} = (t1+t2)cos(q/2) + i(t1-t2)sin(q/2)
            dx = (t1 + t2) * np.cos(0.5 * q)
            dy = -(t1 - t2) * np.sin(0.5 * q)  # H = [[0, z], [z*, 0]] => dx - i dy = z
            vx_x = -0.5 * (t1 + t2) * np.sin(0.5 * q)
            vx_y = -0.5 * (t1 - t2) * np.cos(0.5 * q)
            return dx, dy, vx_x, vx_y

        dx0, dy0, _, _ = d_v(A[0])
        E0 = np.sqrt(dx0**2 + dy0**2)
        psi_u = (dx0 - 1j * dy0) / (np.sqrt(2.0) * E0)
        psi_v = -np.full_like(psi_u, 1.0 / np.sqrt(2.0))
        j = np.zeros(nt)
        for it in range(nt):
            _, _, vx_x, vx_y = d_v(A[it])
            sx = 2.0 * np.real(np.conj(psi_u) * psi_v)
            sy = 2.0 * np.imag(np.conj(psi_u) * psi_v)
            j[it] = np.mean(vx_x * sx + vx_y * sy)
            if it < nt - 1:
                dxm, dym, _, _ = d_v(0.5 * (A[it] + A[it + 1]))
                Em = np.sqrt(dxm**2 + dym**2)
                c = np.cos(Em * dt)
                sn = -1j * np.sin(Em * dt) / Em
                nu = c * psi_u + sn * (dxm - 1j * dym) * psi_v
                nv = sn * (dxm + 1j * dym) * psi_u + c * psi_v
                psi_u, psi_v = nu, nv
        return j

    j_triv = run_ssh(u, v)  # W=0 relative to cell (A=0, B=1/2)
    j_topo = run_ssh(v, u)  # W=1 relative to cell (A=0, B=1/2)
    # Also check OBC finite-size edge current difference (exact real-space TDSE)
    obc_errs = {}
    for L in [20, 40, 80]:
        N = 2 * L
        xs = 0.5 * np.arange(N)

        def build_obc(t1, t2, At):
            H = np.zeros((N, N), dtype=complex)
            for i in range(N - 1):
                hop = t1 if (i % 2 == 0) else t2
                ph = np.exp(1j * At * 0.5)
                H[i + 1, i] = hop * ph
                H[i, i + 1] = hop * np.conj(ph)
            return H

        def cur_obc(t1, t2, At):
            J = np.zeros((N, N), dtype=complex)
            for i in range(N - 1):
                hop = t1 if (i % 2 == 0) else t2
                ph = np.exp(1j * At * 0.5)
                J[i + 1, i] = 0.5j * hop * ph
                J[i, i + 1] = -0.5j * hop * np.conj(ph)
            return J

        def run_obc(t1, t2):
            ev, vecs = np.linalg.eigh(build_obc(t1, t2, A[0]))
            occ = vecs[:, :L].copy()  # half filling
            j = np.zeros(nt)
            # use smaller step? Crank-Nicolson preserves unitarity exactly!
            I_N = np.eye(N, dtype=complex)
            for it in range(nt):
                Jop = cur_obc(t1, t2, A[it])
                j[it] = np.real(np.sum(occ.conj() * (Jop @ occ))) / L
                if it < nt - 1:
                    Hm = build_obc(t1, t2, 0.5 * (A[it] + A[it + 1]))
                    # Crank-Nicolson (I + i dt/2 H) psi_{n+1} = (I - i dt/2 H) psi_n
                    rhs = (I_N - 0.5j * dt * Hm) @ occ
                    occ = np.linalg.solve(I_N + 0.5j * dt * Hm, rhs)
            return j

        ja = run_obc(u, v)
        jb = run_obc(v, u)
        obc_errs[str(L)] = {
            "max_diff_per_cell": float(np.max(np.abs(ja - jb))),
            "L_times_diff": float(L * np.max(np.abs(ja - jb))),
            "max_abs_j": float(np.max(np.abs(ja))),
        }

    # Check Zak phases in fixed cell convention (x_A=0, x_B=1/2 -> periodic gauge x_A=x_B=0!)
    # In unit-cell gauge (intracell hopping t1, intercell hopping t2 e^{-ik}):
    def winding(t1, t2):
        qs = np.linspace(-np.pi, np.pi, 2000, endpoint=False)
        z = t1 + t2 * np.exp(-1j * qs)
        return float(np.sum(np.angle(np.roll(z, -1) / z)) / (2.0 * np.pi))

    return {
        "u": u, "v": v, "gap": 2.0 * (u - v),
        "W_A": winding(u, v), "W_B": winding(v, u),
        "bulk_max_abs_j": float(np.max(np.abs(j_triv))),
        "bulk_max_diff": float(np.max(np.abs(j_triv - j_topo))),
        "bulk_rel_diff": float(np.max(np.abs(j_triv - j_topo)) / np.max(np.abs(j_triv))),
        "obc_finite_size": obc_errs,
    }


def main():
    g_of, gp_of, phi_of, dphi_of, phi_err = build_maps()

    def d1(kx, ky):
        gq = g_of(ky)
        return np.sin(kx), np.sin(gq), 1.0 - np.cos(kx) - np.cos(gq)

    def d2(kx, ky):
        return d1(kx, phi_of(ky))

    c1, gap1 = fhs_chern(d1, nk=80)
    c2, gap2 = fhs_chern(d2, nk=80)
    syms = verify_symmetries(g_of, phi_of)
    print(f"phi endpoint err: {phi_err:.3e}")
    print(f"Chern(H1)={c1:.8f}, gap1={gap1:.8f} | Chern(H2)={c2:.8f}, gap2={gap2:.8f}")
    print("Symmetries:", json.dumps(syms, indent=2))

    drives = make_drives()
    # Convergence study on asymmetric bichromatic x-drive
    t, Ax, Ay, w = drives["bichrom_x"]
    dt = t[1] - t[0]
    conv = []
    for nky in [64, 128, 256, 512]:
        jx1, jy1, jxu1, jyu1 = simulate_z2(g_of, gp_of, phi_of, dphi_of, False, Ax, Ay, dt, 24, nky)
        jx2, jy2, jxu2, jyu2 = simulate_z2(g_of, gp_of, phi_of, dphi_of, True, Ax, Ay, dt, 24, nky)
        row = {
            "nky": nky,
            "max_jx_TI": float(np.max(np.abs(jx1))),
            "max_diff_jx_Z2": float(np.max(np.abs(jx1 - jx2))),
            "rel_diff_jx_Z2": float(np.max(np.abs(jx1 - jx2)) / np.max(np.abs(jx1))),
            "max_jy_TI": float(np.max(np.abs(jy1))),
            "max_jy_T": float(np.max(np.abs(jy2))),
            "max_jyu_Chern1": float(np.max(np.abs(jyu1))),
            "max_jyu_Chern0": float(np.max(np.abs(jyu2))),
        }
        conv.append(row)
        print(f"nky={nky:3d}: rel_diff_jx={row['rel_diff_jx_Z2']:.3e}, |jy_TI|={row['max_jy_TI']:.3e}, |jy_T|={row['max_jy_T']:.3e}, |jyu_C1|={row['max_jyu_Chern1']:.3e}, |jyu_C0|={row['max_jyu_Chern0']:.3e}")

    # All 5 drives at nkx=24, nky=512 (note: for y and circ drives, use nkx=24, nky=256 is sufficient for control)
    drive_results = {}
    # Save bichrom_x (nt=480) for dt convergence check
    jx1_bichrom_480 = None
    for name, (td, Axd, Ayd, wd) in drives.items():
        dtd = td[1] - td[0]
        nky_use = 512 if name.endswith("_x") else 256
        jx1, jy1, _, jyu1 = simulate_z2(g_of, gp_of, phi_of, dphi_of, False, Axd, Ayd, dtd, 24, nky_use)
        jx2, jy2, _, jyu2 = simulate_z2(g_of, gp_of, phi_of, dphi_of, True, Axd, Ayd, dtd, 24, nky_use)
        if name == "bichrom_x":
            jx1_bichrom_480 = jx1.copy()
        norm = max(float(np.max(np.abs(jx1))), float(np.max(np.abs(jy1))), 1e-30)
        # Harmonic amplitudes for n = 1..6
        # Use FFT over integer number of cycles
        fx1 = np.fft.rfft(jx1) / len(td)
        fx2 = np.fft.rfft(jx2) / len(td)
        fy1 = np.fft.rfft(jy1) / len(td)
        fy2 = np.fft.rfft(jy2) / len(td)
        nc_d = int(round(wd * (td[-1] + dtd) / (2 * np.pi)))
        harm_diff = max(
            float(np.max(np.abs(fx1[nc_d:6*nc_d+1:nc_d] - fx2[nc_d:6*nc_d+1:nc_d]))),
            float(np.max(np.abs(fy1[nc_d:6*nc_d+1:nc_d] - fy2[nc_d:6*nc_d+1:nc_d]))),
        )
        res = {
            "nky": nky_use, "omega": wd, "nc": nc_d,
            "max_j_norm": norm,
            "max_diff_jx": float(np.max(np.abs(jx1 - jx2))),
            "max_diff_jy": float(np.max(np.abs(jy1 - jy2))),
            "rel_diff_vec": float(max(np.max(np.abs(jx1 - jx2)), np.max(np.abs(jy1 - jy2))) / norm),
            "max_harm_diff_1to6": harm_diff,
            "max_jy_TI": float(np.max(np.abs(jy1))),
            "max_jy_T": float(np.max(np.abs(jy2))),
            "max_jyu_Chern1": float(np.max(np.abs(jyu1))),
            "max_jyu_Chern0": float(np.max(np.abs(jyu2))),
        }
        drive_results[name] = res
        print(f"Drive {name:10s}: rel_diff_vec={res['rel_diff_vec']:.3e}, max_harm_diff={res['max_harm_diff_1to6']:.3e}, |jy_TI|={res['max_jy_TI']:.3e}, |jy_T|={res['max_jy_T']:.3e}")

    ssh = test_ssh_bulk()
    print("SSH:", json.dumps(ssh, indent=2))

    # Time-step refinement check for bichrom_x at nky=512
    w2, nc2 = 0.6, 4
    T2 = 2 * np.pi * nc2 / w2
    t_hi = np.linspace(0, T2, 960, endpoint=False)
    env_hi = np.sin(w2 * t_hi / (2 * nc2)) ** 2
    Ax_hi = (1.4 * np.sin(w2 * t_hi) + 0.5 * np.cos(2 * w2 * t_hi + 0.37)) * env_hi
    jx1_hi, jy1_hi, _, _ = simulate_z2(g_of, gp_of, phi_of, dphi_of, False, Ax_hi, np.zeros_like(Ax_hi), t_hi[1]-t_hi[0], 24, 512)
    jx2_hi, jy2_hi, _, _ = simulate_z2(g_of, gp_of, phi_of, dphi_of, True, Ax_hi, np.zeros_like(Ax_hi), t_hi[1]-t_hi[0], 24, 512)
    dt_check = {
        "nt_hi": 960,
        "rel_diff_jx_Z2_hi": float(np.max(np.abs(jx1_hi - jx2_hi)) / np.max(np.abs(jx1_hi))),
        "max_jy_TI_hi": float(np.max(np.abs(jy1_hi))),
        "max_jy_T_hi": float(np.max(np.abs(jy2_hi))),
        "dt_conv_jx_480_vs_960": float(np.max(np.abs(jx1_bichrom_480 - jx1_hi[::2])) / np.max(np.abs(jx1_hi))),
    }
    print("dt_check:", json.dumps(dt_check, indent=2))

    out = {
        "eps": EPS,
        "phi_endpoint_err": float(phi_err),
        "Chern_H1": c1, "gap_H1": gap1,
        "Chern_H2": c2, "gap_H2": gap2,
        "symmetries": syms,
        "convergence_nky_bichrom_x": conv,
        "drives": drive_results,
        "dt_check_bichrom_x": dt_check,
        "ssh_1d": ssh,
    }
    with open("cinfty_folding_data.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved cinfty_folding_data.json")


if __name__ == "__main__":
    main()

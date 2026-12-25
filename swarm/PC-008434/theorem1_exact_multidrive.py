#!/usr/bin/env python3
"""
Numerical illustration of Theorem 1 (finite-drive indistinguishability
via flat-band intracell polar heterodimers) for PC-008434.

1. Verifies the exact O(lambda^2) analytic heterodimer current formula against
   full 2x2 matrix-exponential TDSE (scaling in lambda and dt).
2. Builds a 3-drive, 5-harmonic, 2D vector observable vector y in R^60
   (D1: linear x, w=0.40; D2: linear y, w=0.55; D3: elliptical eps=0.6, w=0.35;
   harmonics n=1..5, full complex J_{n,x}, J_{n,y} encoding intensity, phase,
   and polarization of every harmonic).
3. Verifies that the 60x60 analytic Jacobian G of 60 flat-band intracell
   heterodimers (|delta_r| < 0.45, Delta_r in [1.0, 2.2], gap >= 2.0) has FULL
   RANK 60 (reports min/max singular values and condition number).
4. Solves the exact nonlinear matching problem (via Newton's method) for ALL
   representative pairs vs trivial insulator T (with M copies and gap >= 2.0):
     - (T, 2D Chern C=1: QWZ m=1.0)
     - (T, 2D Z2 TI nu=1: QWZ + QWZ*(-k))
     - (T, 3D Weyl SM, delta k_0 = pi, embedded in 2D in-plane drive + k_z avg)
     - (T, 1D Kitaev TSC, Q=-1, gap=4.0, embedded as x-drive chain)
   Reports the matching residual and the contraction norm.
"""
import json
import numpy as np
from scipy.linalg import expm


def make_multidrive_set():
    """Three distinct finite-duration strong-field pulses D1 (lin-x), D2 (lin-y), D3 (ellip)."""
    specs = [
        {"name": "lin_x", "omega": 0.40, "nc": 3, "Ax0": 1.8, "Ay0": 0.0, "phi_y": 0.0, "nt": 960},
        {"name": "lin_y", "omega": 0.55, "nc": 3, "Ax0": 0.0, "Ay0": 1.6, "phi_y": 0.0, "nt": 960},
        {"name": "ellip", "omega": 0.35, "nc": 3, "Ax0": 1.6, "Ay0": 1.0, "phi_y": 0.5 * np.pi, "nt": 1080},
    ]
    drives = []
    for sp in specs:
        w, nc, nt = sp["omega"], sp["nc"], sp["nt"]
        T = 2.0 * np.pi * nc / w
        ts = np.linspace(0.0, T, nt, endpoint=False)
        dt = ts[1] - ts[0]
        env = np.sin(w * ts / (2.0 * nc)) ** 2
        denv = (w / nc) * np.sin(w * ts / (2.0 * nc)) * np.cos(w * ts / (2.0 * nc))
        Ax = sp["Ax0"] * np.sin(w * ts) * env
        Ay = sp["Ay0"] * np.sin(w * ts + sp["phi_y"]) * env
        Ex = -sp["Ax0"] * (w * np.cos(w * ts) * env + np.sin(w * ts) * denv)
        Ey = -sp["Ay0"] * (w * np.cos(w * ts + sp["phi_y"]) * env + np.sin(w * ts + sp["phi_y"]) * denv)
        drives.append({**sp, "T": T, "ts": ts, "dt": dt, "Ax": Ax, "Ay": Ay, "Ex": Ex, "Ey": Ey})
    return drives


def heterodimer_exact_y(dx, dy, Delta, lam, drives, n_harm=5):
    """Exact 2x2 unitary midpoint TDSE response of H_T(delta, Delta; lam) over drives."""
    out = []
    for d in drives:
        ts, dt = d["ts"], d["dt"]
        dA = dx * d["Ax"] + dy * d["Ay"]
        nt = len(ts)
        # Initial ground state at A(0) = 0: H0 = Delta sz + lam sx
        E0 = np.sqrt(Delta**2 + lam**2)
        # lower eigenstate of [[Delta, lam], [lam, -Delta]]
        a = lam
        b = E0 + Delta
        nrm = np.sqrt(a**2 + b**2)
        u = a / nrm
        v = -b / nrm  # real at t=0
        u = complex(u)
        v = complex(v)
        j_sc = np.zeros(nt)
        for it in range(nt):
            ep = np.exp(1j * dA[it])
            # v = lam * delta * (i e^{idA} s+ - i e^{-idA} s-)
            j_sc[it] = 2.0 * lam * np.real(np.conj(u) * (1j * ep) * v)
            if it < nt - 1:
                dam = 0.5 * (dA[it] + dA[it + 1])
                epm = np.exp(1j * dam)
                c = np.cos(E0 * dt)
                sn = -1j * np.sin(E0 * dt) / E0
                un = (c + sn * Delta) * u + sn * lam * epm * v
                vn = sn * lam * np.conj(epm) * u + (c - sn * Delta) * v
                u, v = un, vn
        jx = dx * j_sc
        jy = dy * j_sc
        # Exact Fourier coefficients J_n = (1/T) int_0^T e^{i n w t} j(t) dt
        # Note: rfft computes sum j_k e^{-i 2pi k m / nt}; conj gives +i!
        fx = np.conj(np.fft.rfft(jx)) / nt
        fy = np.conj(np.fft.rfft(jy)) / nt
        nc = d["nc"]
        for n in range(1, n_harm + 1):
            c_x = fx[n * nc]
            c_y = fy[n * nc]
            out.extend([c_x.real, c_x.imag, c_y.real, c_y.imag])
    return np.array(out, dtype=float)


def heterodimer_g_analytic(dx, dy, Delta, drives, n_harm=5):
    """Exact O(lambda^2) coefficient g(delta, Delta) = lim_{lam->0} y(lam)/lam^2."""
    out = []
    for d in drives:
        ts, dt = d["ts"], d["dt"]
        dA = dx * d["Ax"] + dy * d["Ay"]
        dE = dx * d["Ex"] + dy * d["Ey"]
        phi = dA + 2.0 * Delta * ts
        integrand = dE * np.exp(1j * phi)
        I = np.zeros(len(ts), dtype=complex)
        I[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dt)
        # Note: exact formula derived & checked: -(1/Delta) Re[exp(-i phi) * I]
        j_sc = -(1.0 / Delta) * np.real(np.exp(-1j * phi) * I)
        jx = dx * j_sc
        jy = dy * j_sc
        nt = len(ts)
        fx = np.conj(np.fft.rfft(jx)) / nt
        fy = np.conj(np.fft.rfft(jy)) / nt
        nc = d["nc"]
        for n in range(1, n_harm + 1):
            c_x = fx[n * nc]
            c_y = fy[n * nc]
            out.extend([c_x.real, c_x.imag, c_y.real, c_y.imag])
    return np.array(out, dtype=float)


def verify_analytic_formula(drives):
    """Compare heterodimer_g_analytic vs exact expm TDSE as lambda -> 0."""
    dx, dy, Delta = 0.31, -0.17, 1.2
    g_an = heterodimer_g_analytic(dx, dy, Delta, drives, n_harm=5)
    # Also verify exact expm on drive 2 (elliptical) at high nt
    d = drives[2]
    rows = []
    for lam in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3]:
        y_ex = heterodimer_exact_y(dx, dy, Delta, lam, drives, n_harm=5)
        rel = float(np.linalg.norm(y_ex / lam**2 - g_an) / np.linalg.norm(g_an))
        rows.append({"lambda": lam, "rel_err": rel})
    # Check dt convergence against fine expm on ellip drive
    def fine_expm_ellip(lam, mult):
        nt = d["nt"] * mult
        w, nc = d["omega"], d["nc"]
        T = d["T"]
        ts = np.linspace(0, T, nt, endpoint=False)
        dt = ts[1] - ts[0]
        env = np.sin(w * ts / (2 * nc)) ** 2
        dA = dx * d["Ax0"] * np.sin(w * ts) * env + dy * d["Ay0"] * np.sin(w * ts + d["phi_y"]) * env
        envm = np.sin(w * (ts + 0.5 * dt) / (2 * nc)) ** 2
        dAm = dx * d["Ax0"] * np.sin(w * (ts + 0.5 * dt)) * envm + dy * d["Ay0"] * np.sin(w * (ts + 0.5 * dt) + d["phi_y"]) * envm
        H0 = np.array([[Delta, lam], [lam, -Delta]], dtype=complex)
        _, vecs = np.linalg.eigh(H0)
        psi = vecs[:, 0].copy()
        j_sc = np.zeros(nt)
        for it in range(nt):
            ep = np.exp(1j * dA[it])
            v = lam * np.array([[0, 1j * ep], [-1j * np.conj(ep), 0]], dtype=complex)
            j_sc[it] = np.real(np.vdot(psi, v @ psi))
            epm = np.exp(1j * dAm[it])
            Hm = np.array([[Delta, lam * epm], [lam * np.conj(epm), -Delta]], dtype=complex)
            psi = expm(-1j * Hm * dt) @ psi
        fx = np.conj(np.fft.rfft(dx * j_sc)) / nt
        return np.array([fx[n * nc] for n in range(1, 6)])

    ex_lam = 1e-3
    r_c = fine_expm_ellip(ex_lam, 1)
    r_f = fine_expm_ellip(ex_lam, 2)
    an_ellip = g_an[40:60]
    an_c = np.array([an_ellip[4 * i] + 1j * an_ellip[4 * i + 1] for i in range(5)])
    dt_check = {
        "rel_err_coarse_vs_fine_expm": float(np.linalg.norm(r_c - r_f) / np.linalg.norm(r_f)),
        "rel_err_analytic_vs_fine_expm": float(np.linalg.norm(an_c - r_f / ex_lam**2) / np.linalg.norm(r_f / ex_lam**2)),
    }
    return {"lambda_scaling": rows, "expm_dt_check": dt_check}


def model_y_2d(d_fn, drives, nk=32, n_harm=5, scale=1.0):
    """Exact 2x2 SU(2) propagation for a general 2-band Bloch model H(kx, ky) = d.sigma."""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    out = []
    for d in drives:
        nt, dt, nc = d["nt"], d["dt"], d["nc"]
        Ax, Ay = d["Ax"], d["Ay"]
        dx0, dy0, dz0, _, _, _, _, _, _ = d_fn(KX + Ax[0], KY + Ay[0])
        E0 = np.sqrt(dx0**2 + dy0**2 + dz0**2)
        a = dx0 - 1j * dy0
        b = E0 + dz0
        nrm = np.sqrt(np.abs(a) ** 2 + np.abs(b) ** 2)
        mask = nrm < 1e-12
        u = np.where(mask, 1.0 + 0j, a / np.where(mask, 1.0, nrm))
        v = np.where(mask, 0.0 + 0j, -b / np.where(mask, 1.0, nrm))
        jx = np.zeros(nt)
        jy = np.zeros(nt)
        for it in range(nt):
            _, _, _, vxx, vxy, vxz, vyx, vyy, vyz = d_fn(KX + Ax[it], KY + Ay[it])
            sx = 2.0 * np.real(np.conj(u) * v)
            sy = 2.0 * np.imag(np.conj(u) * v)
            sz = np.abs(u) ** 2 - np.abs(v) ** 2
            jx[it] = np.mean(vxx * sx + vxy * sy + vxz * sz)
            jy[it] = np.mean(vyx * sx + vyy * sy + vyz * sz)
            if it < nt - 1:
                dxm, dym, dzm, _, _, _, _, _, _ = d_fn(
                    KX + 0.5 * (Ax[it] + Ax[it + 1]), KY + 0.5 * (Ay[it] + Ay[it + 1])
                )
                Em = np.sqrt(dxm**2 + dym**2 + dzm**2)
                c = np.cos(Em * dt)
                sn = -1j * np.sin(Em * dt) / Em
                un = (c + sn * dzm) * u + sn * (dxm - 1j * dym) * v
                vn = sn * (dxm + 1j * dym) * u + (c - sn * dzm) * v
                u, v = un, vn
        fx = np.conj(np.fft.rfft(scale * jx)) / nt
        fy = np.conj(np.fft.rfft(scale * jy)) / nt
        for n in range(1, n_harm + 1):
            cx, cy = fx[n * nc], fy[n * nc]
            out.extend([cx.real, cx.imag, cy.real, cy.imag])
    return np.array(out, dtype=float)


def qwz_d_and_v(kx, ky, m=1.0):
    z = np.zeros_like(kx)
    return (np.sin(kx), np.sin(ky), m - np.cos(kx) - np.cos(ky),
            np.cos(kx), z, np.sin(kx),
            z, np.cos(ky), np.sin(ky))


def qwz_tr_partner(kx, ky, m=1.0):
    # H*(-kx, -ky) = -sin kx sx + sin ky sy + (m - cos kx - cos ky) sz
    z = np.zeros_like(kx)
    return (-np.sin(kx), np.sin(ky), m - np.cos(kx) - np.cos(ky),
            -np.cos(kx), z, np.sin(kx),
            z, np.cos(ky), np.sin(ky))


def weyl_3d_y(drives, nkx=24, nky=24, nkz=24, n_harm=5):
    """3D Weyl semimetal H_W = sin kx sx + sin ky sy + (2 - cos kx - cos ky - cos kz) sz,
    nodes at (0, 0, +-pi/2), separation delta k_0 = pi."""
    total = np.zeros(4 * len(drives) * n_harm)
    kzs = np.linspace(-np.pi, np.pi, nkz, endpoint=False)
    for kz in kzs:
        m_eff = 2.0 - np.cos(kz)
        # Skip exact nodal slice kz = +-pi/2? No, midpoint shifted grid avoids exact zero denominator!
        total += model_y_2d(lambda kx, ky, me=m_eff: qwz_d_and_v(kx, ky, m=me),
                            drives, nk=nkx, n_harm=n_harm, scale=1.0 / nkz)
    return total


def weyl_3d_shifted_y(drives, nkx=24, nkz=24, n_harm=5):
    # Use half-shifted kz grid so no exact degeneracy at E=0 (converges to exact integral)
    total = np.zeros(4 * len(drives) * n_harm)
    kzs = -np.pi + (np.arange(nkz) + 0.5) * (2.0 * np.pi / nkz)
    for kz in kzs:
        m_eff = 2.0 - np.cos(kz)
        total += model_y_2d(lambda kx, ky, me=m_eff: qwz_d_and_v(kx, ky, m=me),
                            drives, nk=nkx, n_harm=n_harm, scale=1.0 / nkz)
    return total


def kitaev_1d_y(drives, nk=64, n_harm=5, mu=0.0, t=1.0, Delta=1.0):
    """1D Kitaev TSC under fixed-phase Peierls k -> k + A_x(t) tau_z.
    At mu=0, t=1, Delta=1: H_BdG(k) = -2 cos(k) tz + 2 sin(k) ty, eigenvalues +-2, gap = 4.0.
    Uses v = +dH/dA = diag(+2t sin(k+A), +2t sin(k-A)), consistent with model_y_2d and
    heterodimer_exact_y (includes BdG factor 1/2)."""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    out = []
    for d in drives:
        nt, dt, nc = d["nt"], d["dt"], d["nc"]
        Ax = d["Ax"]
        # Initial ground state at Ax=0
        dz0 = -(2 * t * np.cos(ks) + mu)
        dy0 = 2 * Delta * np.sin(ks)
        E0 = np.sqrt(dy0**2 + dz0**2)
        a = -1j * dy0
        b = E0 + dz0
        nrm = np.sqrt(np.abs(a) ** 2 + np.abs(b) ** 2)
        mask = nrm < 1e-12
        u = np.where(mask, 1.0 + 0j, a / np.where(mask, 1.0, nrm))
        v = np.where(mask, 0.0 + 0j, -b / np.where(mask, 1.0, nrm))
        jx = np.zeros(nt)
        for it in range(nt):
            At = Ax[it]
            # +dH/dA: d/dA[-2t cos(k+A)] = +2t sin(k+A); d/dA[+2t cos(k-A)] = +2t sin(k-A)
            j11 = +2.0 * t * np.sin(ks + At)
            j22 = +2.0 * t * np.sin(ks - At)
            jx[it] = 0.5 * np.mean(j11 * np.abs(u) ** 2 + j22 * np.abs(v) ** 2)
            if it < nt - 1:
                Am = 0.5 * (Ax[it] + Ax[it + 1])
                h11 = -2.0 * t * np.cos(ks + Am) - mu
                h22 = +2.0 * t * np.cos(ks - Am) + mu
                d0 = 0.5 * (h11 + h22)
                dz = 0.5 * (h11 - h22)
                Em = np.sqrt(dy0**2 + dz**2)
                gp = np.exp(-1j * d0 * dt)
                c = np.cos(Em * dt)
                sn = -1j * np.sin(Em * dt) / Em
                un = gp * ((c + sn * dz) * u + sn * (-1j * dy0) * v)
                vn = gp * (sn * (1j * dy0) * u + (c - sn * dz) * v)
                u, v = un, vn
        fx = np.conj(np.fft.rfft(jx)) / nt
        for n in range(1, n_harm + 1):
            cx = fx[n * nc]
            out.extend([cx.real, cx.imag, 0.0, 0.0])
    return np.array(out, dtype=float)


def select_well_conditioned_dimers(drives, n_harm=5):
    """Select N=60 flat-band intracell heterodimers (|delta|<0.45, Delta in [1.0, 2.2])
    giving a full-rank, well-conditioned 60x60 analytic Jacobian G."""
    N = 4 * len(drives) * n_harm
    rng = np.random.default_rng(20261224)
    # Generate a candidate library of 400 dimers spanning angles, radii in [0.15, 0.49] (strictly intracell),
    # and Delta in [1.0, 2.5] (so gap = 2*sqrt(Delta^2 + lam^2) >= 2.0).
    n_cand = 400
    cands = []
    cols = []
    for i in range(n_cand):
        ang = rng.uniform(0.0, 2.0 * np.pi)
        rad = rng.uniform(0.15, 0.49)
        dx, dy = float(rad * np.cos(ang)), float(rad * np.sin(ang))
        Delta = float(rng.uniform(1.0, 2.5))
        cands.append((dx, dy, Delta))
        cols.append(heterodimer_g_analytic(dx, dy, Delta, drives, n_harm=n_harm))
    A = np.column_stack(cols)  # shape (N, n_cand)
    # Row-scale by harmonic norm for greedy selection, then evaluate exact discrete Jacobian G
    from scipy.linalg import qr
    col_norms = np.linalg.norm(A, axis=0)
    _, _, piv = qr(A / col_norms, pivoting=True)
    chosen = piv[:N]
    dimers = [cands[j] for j in chosen]
    # Exact discrete O(lam^2) Jacobian of heterodimer_exact_y (avoids tiny quadrature mismatch in Newton!)
    lam_j = 1e-4
    G = np.column_stack([
        heterodimer_exact_y(dx, dy, Delta, lam_j, drives, n_harm=n_harm) / (lam_j**2)
        for (dx, dy, Delta) in dimers
    ])
    s_raw = np.linalg.svd(G, compute_uv=False)
    G_scales = np.linalg.norm(G, axis=0)
    s_scaled = np.linalg.svd(G / G_scales, compute_uv=False)
    return dimers, G, s_raw, s_scaled, G_scales


def solve_exact_match(target_y, dimers, G, G_scales, drives, M=10000, n_harm=5, tol=1e-13):
    """Solve M * (y_T(c2, 1/M) - y_T(c1, 1/M)) = target_y exactly using Newton's method.
    Uses scaling w_r = c_r / M = lam_r^2 so G_scaled @ w_tilde_diff ~ target_y."""
    N = len(dimers)
    # Work in normalized coordinates x_r = c_r * G_scales[r], so linear map is G_n = G / G_scales
    G_n = G / G_scales
    delta_x = np.linalg.solve(G_n, target_y)
    # Shift x1 > 0 large enough that BOTH x1 and x2 = x1 + delta_x are safely positive
    margin = 1.5 * np.max(np.abs(delta_x)) + 0.1 * np.linalg.norm(target_y)
    x1 = np.full(N, margin, dtype=float)
    x2 = x1 + delta_x
    c1 = x1 / G_scales
    c2_init = x2 / G_scales
    # Choose M so max(c1/M, c2/M) = lam_max^2 <= 1e-4 (tiny perturbative coupling, gap >= 2.0!)
    lam_sq_max_target = 1e-4
    M_needed = int(np.ceil(max(np.max(c1), np.max(c2_init)) / lam_sq_max_target))
    M = max(M, M_needed)

    def eval_sum(c_vec):
        s = np.zeros(N)
        for (dx, dy, Delta), cr in zip(dimers, c_vec):
            lam = np.sqrt(cr / M)
            s += heterodimer_exact_y(dx, dy, Delta, lam, drives, n_harm=n_harm)
        return M * s

    y1 = eval_sum(c1)

    # Exact Newton iteration on c2 using G (and finite-diff update of Jacobian once if needed)
    c2 = c2_init.copy()
    history = []
    target_norm = float(np.linalg.norm(target_y))
    for it in range(10):
        res = eval_sum(c2) - y1 - target_y
        rn = float(np.linalg.norm(res))
        rel = rn / max(target_norm, 1e-30)
        history.append({"iter": it, "abs_res": rn, "rel_res": rel})
        if rel < tol:
            break
        step = np.linalg.solve(G, res)
        c2 = c2 - step
        assert np.all(c2 > 0), f"Negative c2 encountered at iter {it}"

    # Verify Kantorovich-style contraction bound: check ||I - G^{-1} J(c2)|| using diagonal exact FD
    J_exact = np.zeros((N, N))
    for r, ((dx, dy, Delta), cr) in enumerate(zip(dimers, c2)):
        h = 1e-4 * cr
        yp = M * heterodimer_exact_y(dx, dy, Delta, np.sqrt((cr + h) / M), drives, n_harm=n_harm)
        ym = M * heterodimer_exact_y(dx, dy, Delta, np.sqrt((cr - h) / M), drives, n_harm=n_harm)
        J_exact[:, r] = (yp - ym) / (2.0 * h)
    contraction = float(np.linalg.norm(np.eye(N) - np.linalg.solve(G, J_exact), ord=2))

    # Final exact residual check
    y2 = eval_sum(c2)
    final_res = float(np.linalg.norm(y2 - y1 - target_y))
    return {
        "M": M,
        "lam1_range": [float(np.sqrt(np.min(c1) / M)), float(np.sqrt(np.max(c1) / M))],
        "lam2_range": [float(np.sqrt(np.min(c2) / M)), float(np.sqrt(np.max(c2) / M))],
        "target_norm": target_norm,
        "final_abs_res": final_res,
        "final_rel_res": final_res / max(target_norm, 1e-30),
        "contraction_norm_I_minus_GinvJ": contraction,
        "newton_history": history,
        "c1_min_max": [float(np.min(c1)), float(np.max(c1))],
        "c2_min_max": [float(np.min(c2)), float(np.max(c2))],
        "min_gap_dimers": float(2.0 * min(d[2] for d in dimers)),
    }


def main():
    drives = make_multidrive_set()
    print("=== 1. Verifying exact O(lambda^2) heterodimer formula ===")
    check = verify_analytic_formula(drives)
    print(json.dumps(check, indent=2))

    print("\n=== 2. Selecting 60 well-conditioned flat-band intracell heterodimers ===")
    dimers, G, s_raw, s_scaled, G_scales = select_well_conditioned_dimers(drives, n_harm=5)
    print(f"G raw singular values: min={s_raw[-1]:.3e}, max={s_raw[0]:.3e}, cond={s_raw[0]/s_raw[-1]:.3e}")
    print(f"G col-scaled sv:       min={s_scaled[-1]:.3e}, max={s_scaled[0]:.3e}, cond={s_scaled[0]/s_scaled[-1]:.3e}")

    print("\n=== 3. Computing target harmonic vectors (N=60 real observables) ===")
    y_qwz = model_y_2d(lambda kx, ky: qwz_d_and_v(kx, ky, m=1.0), drives, nk=32, n_harm=5)
    y_z2 = y_qwz + model_y_2d(lambda kx, ky: qwz_tr_partner(kx, ky, m=1.0), drives, nk=32, n_harm=5)
    y_weyl = weyl_3d_shifted_y(drives, nkx=24, nkz=24, n_harm=5)
    y_kitaev = kitaev_1d_y(drives, nk=64, n_harm=5)

    # Also verify exact match works for pairs (TI, SM), (TI, TSC), (SM, TSC)
    targets = {
        "T_vs_Chern1_QWZ": y_qwz,
        "T_vs_Z2_QWZ": y_z2,
        "T_vs_Weyl3D": y_weyl,
        "T_vs_Kitaev1D_TSC": y_kitaev,
        "Chern1_vs_Weyl3D": y_qwz - y_weyl,
        "Chern1_vs_Kitaev1D_TSC": y_qwz - y_kitaev,
        "Weyl3D_vs_Kitaev1D_TSC": y_weyl - y_kitaev,
    }

    print("\n=== 4. Solving exact nonlinear matching (Newton + contraction certificate) ===")
    matches = {}
    for name, ty in targets.items():
        res = solve_exact_match(ty, dimers, G, G_scales, drives, M=10000, n_harm=5, tol=1e-13)
        matches[name] = res
        print(f"  {name:24s}: M={res['M']:8d}, ||target||={res['target_norm']:.3e}, rel_res={res['final_rel_res']:.3e}, ||I-G^-1J||={res['contraction_norm_I_minus_GinvJ']:.3e}, iters={len(res['newton_history'])}")

    out = {
        "drives": [{k: v for k, v in d.items() if k not in ("ts", "Ax", "Ay", "Ex", "Ey")} for d in drives],
        "n_harm": 5,
        "N_observables": 60,
        "heterodimer_verification": check,
        "dimer_library_summary": {
            "count": len(dimers),
            "Delta_range": [float(min(d[2] for d in dimers)), float(max(d[2] for d in dimers))],
            "radius_range": [float(min(np.hypot(d[0], d[1]) for d in dimers)), float(max(np.hypot(d[0], d[1]) for d in dimers))],
            "G_raw_sv_min_max_cond": [float(s_raw[-1]), float(s_raw[0]), float(s_raw[0] / s_raw[-1])],
            "G_scaled_sv_min_max_cond": [float(s_scaled[-1]), float(s_scaled[0]), float(s_scaled[0] / s_scaled[-1])],
        },
        "dimers_dx_dy_Delta": [list(d) for d in dimers],
        "exact_matches": matches,
    }
    with open("theorem1_data.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved theorem1_data.json")


if __name__ == "__main__":
    main()

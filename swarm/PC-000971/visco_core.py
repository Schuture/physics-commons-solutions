"""
Core exact Re=0 spectral viscoelastic solver library for PC-000971:
  - Straight planar channel (full y in [-1,1] and half-channel y in [0,1] varicose/sinuous)
  - Circular pipe (odd sinh-stretched doubled-grid Chebyshev with exact spin-weighted cylindrical
    pole regularity for arbitrary azimuthal wavenumber m >= 0)
  - Constitutive models: Oldroyd-B, sPTT, FENE-P, Giesekus (plus optional stress diffusion kappa)
  - Weakly nonlinear 3rd-order Stuart-Landau bifurcation analysis
  - Full nonlinear harmonic-balance Newton-Raphson + pseudo-arclength continuation for:
      * Axisymmetric (m=0) pipe centre-mode travelling waves (narwhals)
      * 2D planar channel centre-mode travelling waves (narwhals)
  - Exact 3D Floquet secondary stability around converged nonlinear travelling waves:
      * Circular pipe: azimuthal wavenumbers m = 0, 1, 2, 3, 4 (fundamental & subharmonic)
      * Planar channel: spanwise wavenumbers kz > 0 (varicose & sinuous symmetries)
  - Perturbation polymer-stretch / elastic-stress coupling energy budget decomposition.
"""
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as spla
from scipy.optimize import brentq


# ==============================================================================
# 1. SPECTRAL GRIDS & DIFFERENTIATION MATRICES
# ==============================================================================
def cheb_diff(N):
    """Chebyshev Gauss-Lobatto nodes x in [-1, 1] (decreasing) and D1, D2 of size (N+1)x(N+1)."""
    k = np.arange(N + 1)
    x = np.cos(np.pi * k / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D, D @ D


def cheb_clenshaw_curtis_weights(N):
    """Exact Clenshaw-Curtis quadrature weights on [-1, 1] for Chebyshev Gauss-Lobatto nodes."""
    theta = np.pi * np.arange(N + 1) / N
    w = np.zeros(N + 1)
    ii = np.arange(1, N)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = 1.0 / (N**2 - 1.0)
        w[N] = w[0]
        for k in range(1, N // 2):
            v -= 2.0 * np.cos(2.0 * k * theta[ii]) / (4.0 * k**2 - 1.0)
        v -= np.cos(N * theta[ii]) / (N**2 - 1.0)
    else:
        w[0] = 1.0 / (N**2)
        w[N] = w[0]
        for k in range(1, (N + 1) // 2):
            v -= 2.0 * np.cos(2.0 * k * theta[ii]) / (4.0 * k**2 - 1.0)
    w[ii] = 2.0 * v / N
    return w


def pipe_grid(Nr, gamma=2.2):
    """
    Doubled-grid Chebyshev on s in [-1, 1] with N_tot = 2*Nr - 1 (odd, no node at r=0),
    mapped by the exact odd analytic stretching r(s) = sinh(gamma*s)/sinh(gamma) to cluster
    nodes near both r=0 and r=1 while preserving exact even/odd parity f(-r) = +-f(r).
    Returns dict with r (on (0,1]), D1e, D1o, D2e, D2o, and cylindrical quadrature weights w_r (for int_0^1 f(r) r dr).
    """
    N_tot = 2 * Nr - 1
    s_full, D1s, D2s = cheb_diff(N_tot)
    w_full = cheb_clenshaw_curtis_weights(N_tot)
    s = s_full[:Nr]
    if gamma == 0.0:
        r = s.copy()
        rp = np.ones_like(s)
        rpp = np.zeros_like(s)
    else:
        sh = np.sinh(gamma)
        r = np.sinh(gamma * s) / sh
        rp = gamma * np.cosh(gamma * s) / sh
        rpp = (gamma**2) * np.sinh(gamma * s) / sh
    D1e_s = D1s[:Nr, :Nr] + D1s[:Nr, Nr:][:, ::-1]
    D1o_s = D1s[:Nr, :Nr] - D1s[:Nr, Nr:][:, ::-1]
    D2e_s = D2s[:Nr, :Nr] + D2s[:Nr, Nr:][:, ::-1]
    D2o_s = D2s[:Nr, :Nr] - D2s[:Nr, Nr:][:, ::-1]
    inv_rp = (1.0 / rp)[:, None]
    inv_rp2 = (1.0 / rp**2)[:, None]
    c2 = (-rpp / rp**3)[:, None]
    D1e = inv_rp * D1e_s
    D1o = inv_rp * D1o_s
    D2e = inv_rp2 * D2e_s + c2 * D1e_s
    D2o = inv_rp2 * D2o_s + c2 * D1o_s
    # Quadrature for int_0^1 g(r) r dr = 0.5 * int_{-1}^1 g(|r(s)|) |r(s)| rp(s) ds = sum_{j=0}^{Nr-1} w_full[j]*r[j]*rp[j]*g(r_j)
    w_rdr = w_full[:Nr] * r * rp
    return dict(Nr=Nr, gamma=gamma, r=r, rp=rp, D1e=D1e, D1o=D1o, D2e=D2e, D2o=D2o, w_rdr=w_rdr)


def channel_half_grid(N):
    """Chebyshev grid on half-channel y in [0, 1] (y[0]=1 wall, y[-1]=0 centreline)."""
    x, D1x, D2x = cheb_diff(N)
    w_x = cheb_clenshaw_curtis_weights(N)
    y = 0.5 * (x + 1.0)
    return dict(N=N, M=N + 1, y=y, D1=2.0 * D1x, D2=4.0 * D2x, w_y=0.5 * w_x)


# ==============================================================================
# 2. EXACT LAMINAR BASE FLOWS (CHANNEL & PIPE SHARE IDENTICAL STRESS BALANCE)
# ==============================================================================
def laminar_base(eta, Wi, beta, model='sPTT', eps=0.0, alpha_G=0.0, L2=None, D1_for_U=None):
    """
    Exact steady unidirectional laminar base flow for channel (eta=y, dp=2) and pipe (eta=r, dp=4).
    Returns dict with U, Up, Cxx, Cxy, Cyy, Czz, f0 (and L2/alpha_G if applicable).
    """
    eta = np.asarray(eta, dtype=float)
    if model == 'Oldroyd-B' or (model == 'sPTT' and eps == 0.0) or (model == 'Giesekus' and alpha_G == 0.0):
        U = 1.0 - eta**2
        Up = -2.0 * eta
        Cxy = Wi * Up
        Cxx = 1.0 + 2.0 * Cxy**2
        Cyy = np.ones_like(eta)
        Czz = np.ones_like(eta)
        return dict(U=U, Up=Up, Cxx=Cxx, Cxy=Cxy, Cyy=Cyy, Czz=Czz, f0=np.ones_like(eta))

    elif model == 'sPTT':
        arg = 3.0 * Wi * eta * np.sqrt(6.0 * eps * beta)
        Cxy = -np.sqrt(2.0 / (3.0 * eps * beta)) * np.sinh(np.arcsinh(arg) / 3.0)
        Cxx = 1.0 + 2.0 * Cxy**2
        Cyy = np.ones_like(eta)
        Czz = np.ones_like(eta)
        Up = (Cxy / Wi) * (1.0 + 2.0 * eps * Cxy**2)
        s1 = -np.sqrt(2.0 / (3.0 * eps * beta)) * np.sinh(np.arcsinh(3.0 * Wi * np.sqrt(6.0 * eps * beta)) / 3.0)
        G = lambda s: s**4 * (1.0 + 4.0 * eps * beta * s**2)
        U = 1.0 - eta**2 + eps * (1.0 - beta) / (4.0 * Wi**2) * (G(s1) - G(Cxy))
        f0 = 1.0 + eps * (Cxx - 1.0)
        return dict(U=U, Up=Up, Cxx=Cxx, Cxy=Cxy, Cyy=Cyy, Czz=Czz, f0=f0)

    elif model == 'FENE-P':
        eps_eff = 1.0 / L2 if L2 is not None else eps
        arg = 3.0 * Wi * eta * np.sqrt(6.0 * eps_eff * beta)
        s = -np.sqrt(2.0 / (3.0 * eps_eff * beta)) * np.sinh(np.arcsinh(arg) / 3.0)
        f0 = 1.0 + 2.0 * eps_eff * s**2
        Cxy = s / f0
        Cyy = 1.0 / f0
        Czz = 1.0 / f0
        Cxx = (1.0 + 2.0 * s**2) / f0
        Up = (s / Wi) * f0
        s1 = -np.sqrt(2.0 / (3.0 * eps_eff * beta)) * np.sinh(np.arcsinh(3.0 * Wi * np.sqrt(6.0 * eps_eff * beta)) / 3.0)
        G = lambda sv: sv**4 * (1.0 + 4.0 * eps_eff * beta * sv**2)
        U = 1.0 - eta**2 + eps_eff * (1.0 - beta) / (4.0 * Wi**2) * (G(s1) - G(s))
        return dict(U=U, Up=Up, Cxx=Cxx, Cxy=Cxy, Cyy=Cyy, Czz=Czz, f0=f0, L2=1.0 / eps_eff)

    elif model == 'Giesekus':
        n = len(eta)
        a = alpha_G
        x = np.zeros(n); s = np.zeros(n); y = np.zeros(n); u_p = np.zeros(n)
        n_steps = max(5, int(np.ceil(np.log2(max(2.0, Wi * np.sqrt(a) * 4.0)))))
        for step in range(1, n_steps + 1):
            W = Wi * (step / n_steps)**2
            if step == 1:
                u_p = -2.0 * eta
                s = W * u_p
                y = -a * s**2 / (1.0 + a * s**2)
                x = 2.0 * s**2 / (1.0 + 2.0 * a * s**2)
            for _ in range(30):
                r0 = beta * u_p + (1.0 - beta) * (s / W) + 2.0 * eta
                r1 = y + a * (y**2 + s**2)
                r2 = s + a * s * (x + y) - W * u_p * (1.0 + y)
                r3 = x + a * (x**2 + s**2) - 2.0 * W * u_p * s
                rel_res = max(np.max(np.abs(r0)), np.max(np.abs(r1)), np.max(np.abs(r2)), np.max(np.abs(r3))) / (1.0 + np.max(np.abs(x)))
                if rel_res < 1e-13:
                    break
                J = np.zeros((n, 4, 4))
                J[:, 0, 0] = beta; J[:, 0, 2] = (1.0 - beta) / W
                J[:, 1, 2] = 2.0 * a * s; J[:, 1, 3] = 1.0 + 2.0 * a * y
                J[:, 2, 0] = -W * (1.0 + y); J[:, 2, 1] = a * s; J[:, 2, 2] = 1.0 + a * (x + y); J[:, 2, 3] = a * s - W * u_p
                J[:, 3, 0] = -2.0 * W * s; J[:, 3, 1] = 1.0 + 2.0 * a * x; J[:, 3, 2] = 2.0 * a * s - 2.0 * W * u_p
                rhs = -np.stack([r0, r1, r2, r3], axis=-1)[..., None]
                delta = np.linalg.solve(J, rhs)[..., 0]
                u_p += delta[:, 0]; x += delta[:, 1]; s += delta[:, 2]; y += delta[:, 3]
        assert rel_res < 1e-11, f"Giesekus Newton failed: {rel_res}"
        U = None
        if D1_for_U is not None:
            A_u = D1_for_U.copy(); A_u[0, :] = 0.0; A_u[0, 0] = 1.0
            rhs_u = u_p.copy(); rhs_u[0] = 0.0
            U = la.solve(A_u, rhs_u)
        return dict(U=U, Up=u_p, Cxx=1.0 + x, Cxy=s, Cyy=1.0 + y, Czz=np.ones(n), f0=np.ones(n), alpha_G=a)
    else:
        raise ValueError(f"Unknown model {model}")


# ==============================================================================
# 3. SPIN-WEIGHTED CYLINDRICAL TRANSFORM MATRICES (PIPE 3D)
# ==============================================================================
M_S2P = np.array([
    [1, 0,    0,     0,    0,     0],
    [0, 0,  0.5,   0.5,    0,     0],
    [0, 0, -0.5j, 0.5j,    0,     0],
    [0, 1,    0,     0,  0.5,   0.5],
    [0, 0,    0,     0, -0.5j, 0.5j],
    [0, 1,    0,     0, -0.5,  -0.5],
], dtype=complex)

M_P2S = np.array([
    [1, 0,  0,    0,   0,    0],
    [0, 0,  0,  0.5,   0,  0.5],
    [0, 1, 1j,    0,   0,    0],
    [0, 1,-1j,    0,   0,    0],
    [0, 0,  0,  0.5,  1j, -0.5],
    [0, 0,  0,  0.5, -1j, -0.5],
], dtype=complex)


# ==============================================================================
# 4. PIPE AXISYMMETRIC (m=0) STOKES, LINEAR, NONLINEAR & EXACT JACOBIAN
# ==============================================================================
def pipe_axi_stokes(pg, kx_n, Wi, beta):
    """Exact Re=0 m=0 Stokes map: [cxx, cxr, crr, ctt] (4N) -> (Ur_map, Ux_map) (each N x 4N)."""
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    N = pg['Nr']
    inv_r = np.diag(1.0 / r)
    inv_r2 = np.diag(1.0 / r**2)
    I = np.eye(N, dtype=complex)
    fac = -(1.0 - beta) / Wi

    if abs(kx_n) < 1e-14:
        S_x = beta * (D2e + inv_r @ D1e)
        S_x[0, :] = 0.0; S_x[0, 0] = 1.0
        RHS_x = np.zeros((N, 4 * N), dtype=complex)
        RHS_x[:, N:2*N] = fac * (D1o + inv_r)
        RHS_x[0, :] = 0.0
        return np.zeros((N, 4 * N), dtype=complex), la.solve(S_x, RHS_x)

    ikx = 1j * kx_n * I
    S = np.zeros((3 * N, 3 * N), dtype=complex)
    S[0:N, 0:N] = beta * (D2o + inv_r @ D1o - inv_r2 - (kx_n**2) * I)
    S[0:N, 2*N:3*N] = -D1e
    S[N:2*N, N:2*N] = beta * (D2e + inv_r @ D1e - (kx_n**2) * I)
    S[N:2*N, 2*N:3*N] = -ikx
    S[2*N:3*N, 0:N] = D1o + inv_r
    S[2*N:3*N, N:2*N] = ikx
    S[0, :] = 0.0; S[0, 0] = 1.0
    S[N, :] = 0.0; S[N, N] = 1.0

    Div = np.zeros((3 * N, 4 * N), dtype=complex)
    Div[0:N, N:2*N] = fac * ikx
    Div[0:N, 2*N:3*N] = fac * (D1e + inv_r)
    Div[0:N, 3*N:4*N] = -fac * inv_r
    Div[N:2*N, 0:N] = fac * ikx
    Div[N:2*N, N:2*N] = fac * (D1o + inv_r)
    Div[0, :] = 0.0; Div[N, :] = 0.0
    sol = la.solve(S, Div)
    return sol[0:N, :], sol[N:2*N, :]


def pipe_axi_linear(pg, kx_n, Wi, beta, model='sPTT', eps=1e-3, alpha_G=0.0, base=None, kappa=0.0):
    """Exact 4N x 4N m=0 pipe linear operator L(kx_n) on [cxx, cxr, crr, ctt] (optional stress diffusion kappa)."""
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    N = pg['Nr']
    if base is None:
        base = laminar_base(r, Wi, beta, model=model, eps=eps, alpha_G=alpha_G, D1_for_U=D1e)
    Ur_map, Ux_map = pipe_axi_stokes(pg, kx_n, Wi, beta)
    inv_r = np.diag(1.0 / r)
    inv_r2 = np.diag(1.0 / r**2)
    I = np.eye(N, dtype=complex)
    ikx = 1j * kx_n * I
    U, Up = base['U'], base['Up']
    Cxx, Cxr, Crr, Ctt = base['Cxx'], base['Cxy'], base['Cyy'], base['Czz']
    dCxx, dCxr, dCrr, dCtt = D1e @ Cxx, D1o @ Cxr, D1e @ Crr, D1e @ Ctt

    A = np.zeros((4 * N, 4 * N), dtype=complex)
    for j in range(4):
        A[j*N:(j+1)*N, j*N:(j+1)*N] = np.diag(-1j * kx_n * U)
    if kappa > 0.0:
        Lap0 = D2e + inv_r @ D1e - (kx_n**2) * I
        Lap1 = D2o + inv_r @ D1o - inv_r2 - (kx_n**2) * I
        A[0:N, 0:N] += kappa * Lap0
        A[N:2*N, N:2*N] += kappa * Lap1
        A[2*N:3*N, 2*N:3*N] += kappa * (Lap0 - 2.0 * inv_r2)
        A[2*N:3*N, 3*N:4*N] += kappa * (2.0 * inv_r2)
        A[3*N:4*N, 2*N:3*N] += kappa * (2.0 * inv_r2)
        A[3*N:4*N, 3*N:4*N] += kappa * (Lap0 - 2.0 * inv_r2)
    A[0:N, N:2*N] += np.diag(2.0 * Up)
    A[N:2*N, 2*N:3*N] += np.diag(Up)
    if model == 'sPTT':
        f0 = base['f0']
        for j in range(4):
            A[j*N:(j+1)*N, j*N:(j+1)*N] -= np.diag(f0 / Wi)
        CmI = [Cxx - 1.0, Cxr, Crr - 1.0, Ctt - 1.0]
        for j in range(4):
            for ti in (0, 2, 3):
                if np.any(CmI[j] != 0.0):
                    A[j*N:(j+1)*N, ti*N:(ti+1)*N] -= np.diag((eps / Wi) * CmI[j])
    elif model == 'Giesekus':
        Bxx, Bxr, Brr, Btt = Cxx - 1.0, Cxr, Crr - 1.0, Ctt - 1.0
        for j in range(4):
            A[j*N:(j+1)*N, j*N:(j+1)*N] -= (1.0 / Wi) * I
        cg = -alpha_G / Wi
        A[0:N, 0:N] += np.diag(cg * 2 * Bxx); A[0:N, N:2*N] += np.diag(cg * 2 * Bxr)
        A[N:2*N, 0:N] += np.diag(cg * Bxr); A[N:2*N, N:2*N] += np.diag(cg * (Bxx + Brr)); A[N:2*N, 2*N:3*N] += np.diag(cg * Bxr)
        A[2*N:3*N, N:2*N] += np.diag(cg * 2 * Bxr); A[2*N:3*N, 2*N:3*N] += np.diag(cg * 2 * Brr)
        A[3*N:4*N, 3*N:4*N] += np.diag(cg * 2 * Btt)

    Grr = D1o @ Ur_map; Grx = D1e @ Ux_map; Gtt = inv_r @ Ur_map
    Gxr = ikx @ Ur_map; Gxx = ikx @ Ux_map
    A[0:N, :] += -dCxx[:, None] * Ur_map + 2.0 * (Cxx[:, None] * Gxx + Cxr[:, None] * Grx)
    A[N:2*N, :] += -dCxr[:, None] * Ur_map + Cxx[:, None] * Gxr + Cxr[:, None] * (Gxx + Grr) + Crr[:, None] * Grx
    A[2*N:3*N, :] += -dCrr[:, None] * Ur_map + 2.0 * (Cxr[:, None] * Gxr + Crr[:, None] * Grr)
    A[3*N:4*N, :] += -dCtt[:, None] * Ur_map + 2.0 * (Ctt[:, None] * Gtt)
    return A, (Ur_map, Ux_map), base


def pipe_axi_quad_N(qa, kxa, qb, kxb, ur_a, ux_a, pg, Wi, eps):
    """Exact axisymmetric sPTT quadratic operator N(q_a, q_b) at mode kxa + kxb."""
    r, D1e, D1o = pg['r'], pg['D1e'], pg['D1o']
    N = pg['Nr']
    qxx_a, qxr_a, qrr_a, qtt_a = qa[0:N], qa[N:2*N], qa[2*N:3*N], qa[3*N:4*N]
    qxx_b, qxr_b, qrr_b, qtt_b = qb[0:N], qb[N:2*N], qb[2*N:3*N], qb[3*N:4*N]
    Grr = D1o @ ur_a; Grx = D1e @ ux_a; Gtt = ur_a / r
    Gxr = 1j * kxa * ur_a; Gxx = 1j * kxa * ux_a
    tr_fac = -(eps / Wi) * (qxx_a + qrr_a + qtt_a)
    out_xx = -(ur_a * (D1e @ qxx_b) + 1j * kxb * ux_a * qxx_b) + 2.0 * (qxx_b * Gxx + qxr_b * Grx) + tr_fac * qxx_b
    out_xr = -(ur_a * (D1o @ qxr_b) + 1j * kxb * ux_a * qxr_b) + qxx_b * Gxr + qxr_b * (Gxx + Grr) + qrr_b * Grx + tr_fac * qxr_b
    out_rr = -(ur_a * (D1e @ qrr_b) + 1j * kxb * ux_a * qrr_b) + 2.0 * (qxr_b * Gxr + qrr_b * Grr) + tr_fac * qrr_b
    out_tt = -(ur_a * (D1e @ qtt_b) + 1j * kxb * ux_a * qtt_b) + 2.0 * (qtt_b * Gtt) + tr_fac * qtt_b
    return np.concatenate([out_xx, out_xr, out_rr, out_tt])


def pipe_axi_dN_block(Qd, kxd, Ud_r, Ud_x, k_pert, Ur_k_map, Ux_k_map, pg, Wi, eps):
    """
    Exact 4N x 4N Jacobian block M(d, k) mapping perturbation delta_q_k (at mode k_pert)
    to N(Qd, delta_q_k) + N(delta_q_k, Qd) (at mode kxd + k_pert) for axisymmetric sPTT.
    """
    r, D1e, D1o = pg['r'], pg['D1e'], pg['D1o']
    N = pg['Nr']
    inv_r = np.diag(1.0 / r)
    Qxx, Qxr, Qrr, Qtt = Qd[0:N], Qd[N:2*N], Qd[2*N:3*N], Qd[3*N:4*N]
    dQxx, dQxr, dQrr, dQtt = D1e @ Qxx, D1o @ Qxr, D1e @ Qrr, D1e @ Qtt
    # Wave velocity gradients (mode kxd)
    Gr_d = D1o @ Ud_r; Grx_d = D1e @ Ud_x; Gtt_d = Ud_r / r
    Gxr_d = 1j * kxd * Ud_r; Gxx_d = 1j * kxd * Ud_x
    trQd = Qxx + Qrr + Qtt

    M = np.zeros((4 * N, 4 * N), dtype=complex)
    # Part 1: N(Qd, dq_k) - acts directly on dq_k
    # Advection -Ud_r * D1 - i*k_pert * Ud_x
    adv_e = -(Ud_r[:, None] * D1e) - np.diag(1j * k_pert * Ud_x)
    adv_o = -(Ud_r[:, None] * D1o) - np.diag(1j * k_pert * Ud_x)
    M[0:N, 0:N] += adv_e + np.diag(2.0 * Gxx_d - (eps / Wi) * trQd)
    M[0:N, N:2*N] += np.diag(2.0 * Grx_d)
    M[N:2*N, 0:N] += np.diag(Gxr_d)
    M[N:2*N, N:2*N] += adv_o + np.diag(Gxx_d + Gr_d - (eps / Wi) * trQd)
    M[N:2*N, 2*N:3*N] += np.diag(Grx_d)
    M[2*N:3*N, N:2*N] += np.diag(2.0 * Gxr_d)
    M[2*N:3*N, 2*N:3*N] += adv_e + np.diag(2.0 * Gr_d - (eps / Wi) * trQd)
    M[3*N:4*N, 3*N:4*N] += adv_e + np.diag(2.0 * Gtt_d - (eps / Wi) * trQd)

    # Part 2: N(dq_k, Qd) - acts on du_k = (Ur_k_map, Ux_k_map) @ dq_k AND Tr(dq_k)
    Grr_k = D1o @ Ur_k_map
    Grx_k = D1e @ Ux_k_map
    Gtt_k = inv_r @ Ur_k_map
    Gxr_k = 1j * k_pert * Ur_k_map
    Gxx_k = 1j * k_pert * Ux_k_map

    M[0:N, :] += -(dQxx[:, None] * Ur_k_map + (1j * kxd * Qxx)[:, None] * Ux_k_map) + 2.0 * (Qxx[:, None] * Gxx_k + Qxr[:, None] * Grx_k)
    M[N:2*N, :] += -(dQxr[:, None] * Ur_k_map + (1j * kxd * Qxr)[:, None] * Ux_k_map) + Qxx[:, None] * Gxr_k + Qxr[:, None] * (Gxx_k + Grr_k) + Qrr[:, None] * Grx_k
    M[2*N:3*N, :] += -(dQrr[:, None] * Ur_k_map + (1j * kxd * Qrr)[:, None] * Ux_k_map) + 2.0 * (Qxr[:, None] * Gxr_k + Qrr[:, None] * Grr_k)
    M[3*N:4*N, :] += -(dQtt[:, None] * Ur_k_map + (1j * kxd * Qtt)[:, None] * Ux_k_map) + 2.0 * (Qtt[:, None] * Gtt_k)

    # -(eps/Wi) * Tr(dq_k) * Qd
    Qlist = [Qxx, Qxr, Qrr, Qtt]
    for j in range(4):
        for ti in (0, 2, 3):
            M[j*N:(j+1)*N, ti*N:(ti+1)*N] -= np.diag((eps / Wi) * Qlist[j])
    return M


class PipeAxiTWSolver:
    """
    Exact harmonic-balance Newton-Raphson + pseudo-arclength continuation solver for
    axisymmetric (m=0) nonlinear centre-mode travelling waves in Re=0 sPTT circular pipe flow.
    """
    def __init__(self, Nr, Mx, kx, beta, eps=1e-3, gamma=2.2, kappa=0.0):
        self.pg = pipe_grid(Nr, gamma=gamma)
        self.Nr = Nr
        self.Mx = Mx
        self.kx = kx
        self.beta = beta
        self.eps = eps
        self.kappa = kappa
        self.N4 = 4 * Nr
        # Unknown real vector X: [q0 (N4), Re q1 (N4), Im q1 (N4), ..., Re q_Mx, Im q_Mx, c (1)]
        self.D_field = self.N4 * (2 * Mx + 1)
        self.D = self.D_field + 1
        self._cache_Wi = None

    def _ensure_linear_cache(self, Wi):
        if self._cache_Wi is not None and abs(Wi - self._cache_Wi) < 1e-15:
            return
        self._cache_Wi = Wi
        self.L_ops = {}
        self.U_maps = {}
        base = laminar_base(self.pg['r'], Wi, self.beta, model='sPTT', eps=self.eps)
        self.base = base
        for n in range(0, self.Mx + 1):
            Ln, umap_n, _ = pipe_axi_linear(self.pg, n * self.kx, Wi, self.beta, model='sPTT', eps=self.eps, base=base, kappa=self.kappa)
            self.L_ops[n] = Ln
            self.U_maps[n] = umap_n
            if n > 0:
                self.U_maps[-n] = (np.conj(umap_n[0]), np.conj(umap_n[1]))

    def unpack(self, X):
        """Return dict Qhat[n] for n in -Mx..Mx and scalar wave speed c."""
        N4 = self.N4
        Qhat = {}
        Qhat[0] = X[0:N4].astype(complex)
        for n in range(1, self.Mx + 1):
            i0 = N4 * (2 * n - 1)
            qn = X[i0:i0 + N4] + 1j * X[i0 + N4:i0 + 2 * N4]
            Qhat[n] = qn
            Qhat[-n] = np.conj(qn)
        c = X[-1]
        return Qhat, c

    def pack(self, Qhat, c):
        X = np.zeros(self.D, dtype=float)
        N4 = self.N4
        X[0:N4] = Qhat[0].real
        for n in range(1, self.Mx + 1):
            i0 = N4 * (2 * n - 1)
            X[i0:i0 + N4] = Qhat[n].real
            X[i0 + N4:i0 + 2 * N4] = Qhat[n].imag
        X[-1] = c
        return X

    def residual_and_jacobian(self, X, Wi, pin_vec, compute_jac=True):
        """
        Compute exact residual R(X; Wi) in R^D and exact analytical Jacobian dR/dX in R^{D x D}.
        Phase pinning equation: Im(vdot(pin_vec, Qhat[1])) = 0 (last row).
        """
        self._ensure_linear_cache(Wi)
        Qhat, c = self.unpack(X)
        N4 = self.N4
        Mx = self.Mx
        kx = self.kx

        # Precompute harmonic velocities Uhat[n] = (ur_n, ux_n) for n in -Mx..Mx
        Uhat = {}
        for n in range(0, Mx + 1):
            Ur_m, Ux_m = self.U_maps[n]
            ur_n = Ur_m @ Qhat[n]
            ux_n = Ux_m @ Qhat[n]
            Uhat[n] = (ur_n, ux_n)
            if n > 0:
                Uhat[-n] = (np.conj(ur_n), np.conj(ux_n))

        # Residual R_hat[n] for n = 0..Mx
        Rhat = {}
        D1_wall = [self.pg['D1e'][0, :], self.pg['D1o'][0, :], self.pg['D1e'][0, :], self.pg['D1e'][0, :]]
        for n in range(0, Mx + 1):
            Rn = (self.L_ops[n] + 1j * n * kx * c * np.eye(N4)) @ Qhat[n]
            for p in range(-Mx, Mx + 1):
                q = n - p
                if -Mx <= q <= Mx:
                    Rn += pipe_axi_quad_N(Qhat[p], p * kx, Qhat[q], q * kx, Uhat[p][0], Uhat[p][1], self.pg, Wi, self.eps)
            if self.kappa > 0.0:
                for j in range(4):
                    Rn[j * self.Nr] = D1_wall[j] @ Qhat[n][j * self.Nr:(j + 1) * self.Nr]
            Rhat[n] = Rn

        R = np.zeros(self.D, dtype=float)
        R[0:N4] = Rhat[0].real
        for n in range(1, Mx + 1):
            i0 = N4 * (2 * n - 1)
            R[i0:i0 + N4] = Rhat[n].real
            R[i0 + N4:i0 + 2 * N4] = Rhat[n].imag
        # Phase pin: Im(<pin_vec, Qhat[1]>) = Re(-i * vdot(pin_vec, Qhat[1]))
        R[-1] = np.vdot(pin_vec, Qhat[1]).imag

        if not compute_jac:
            return R

        # Exact analytical Jacobian dR/dX!
        J = np.zeros((self.D, self.D), dtype=float)
        # Precompute dN_block(d, k) for all needed pairs (d, k) with |d|<=Mx, -Mx<=k<=Mx, 0<=d+k<=Mx
        # Even faster: loop over n=0..Mx and k=0..Mx!
        for n in range(0, Mx + 1):
            for k in range(0, Mx + 1):
                # Derivative wrt Qhat[+k] (d1 = n - k)
                d1 = n - k
                Jp = np.zeros((N4, N4), dtype=complex)
                if n == k:
                    Jp += self.L_ops[n] + 1j * n * kx * c * np.eye(N4)
                if -Mx <= d1 <= Mx:
                    Jp += pipe_axi_dN_block(Qhat[d1], d1 * kx, Uhat[d1][0], Uhat[d1][1],
                                            k * kx, self.U_maps[k][0], self.U_maps[k][1], self.pg, Wi, self.eps)
                if k == 0:
                    # Column k=0 is real (a_0 only)
                    if n == 0:
                        J[0:N4, 0:N4] = Jp.real
                    else:
                        rn = N4 * (2 * n - 1)
                        J[rn:rn + N4, 0:N4] = Jp.real
                        J[rn + N4:rn + 2 * N4, 0:N4] = Jp.imag
                else:
                    # Also derivative wrt Qhat[-k] = conj(Qhat[k]) (d2 = n + k)
                    d2 = n + k
                    Jm = np.zeros((N4, N4), dtype=complex)
                    if -Mx <= d2 <= Mx:
                        Jm += pipe_axi_dN_block(Qhat[d2], d2 * kx, Uhat[d2][0], Uhat[d2][1],
                                                -k * kx, self.U_maps[-k][0], self.U_maps[-k][1], self.pg, Wi, self.eps)
                    # dR_n / da_k = Jp + Jm; dR_n / db_k = i*(Jp - Jm)
                    Ja = Jp + Jm
                    Jb = 1j * (Jp - Jm)
                    ck = N4 * (2 * k - 1)
                    if n == 0:
                        J[0:N4, ck:ck + N4] = Ja.real
                        J[0:N4, ck + N4:ck + 2 * N4] = Jb.real
                    else:
                        rn = N4 * (2 * n - 1)
                        J[rn:rn + N4, ck:ck + N4] = Ja.real
                        J[rn:rn + N4, ck + N4:ck + 2 * N4] = Jb.real
                        J[rn + N4:rn + 2 * N4, ck:ck + N4] = Ja.imag
                        J[rn + N4:rn + 2 * N4, ck + N4:ck + 2 * N4] = Jb.imag

            # Column for c: d(Rhat[n])/dc = i*n*kx * Qhat[n]
            if n > 0:
                rn = N4 * (2 * n - 1)
                dRc = 1j * n * kx * Qhat[n]
                J[rn:rn + N4, -1] = dRc.real
                J[rn + N4:rn + 2 * N4, -1] = dRc.imag

        # Phase pin row: Im(sum conj(p_j) * (a_1j + i b_1j)) = sum (p_r * b_1 - p_i * a_1)
        c1 = N4  # k=1 real starts at N4, imag at 2*N4
        J[-1, c1:c1 + N4] = -pin_vec.imag
        J[-1, c1 + N4:c1 + 2 * N4] = pin_vec.real
        if self.kappa > 0.0:
            # Enforce exact Neumann wall BC rows in Jacobian: D1_j[0,:] @ q_n,j = 0
            for n in range(0, Mx + 1):
                for j in range(4):
                    if n == 0:
                        row = j * self.Nr
                        J[row, :] = 0.0
                        J[row, j * self.Nr:(j + 1) * self.Nr] = D1_wall[j]
                    else:
                        rn = N4 * (2 * n - 1)
                        row_r = rn + j * self.Nr
                        row_i = rn + N4 + j * self.Nr
                        J[row_r, :] = 0.0
                        J[row_r, rn + j * self.Nr:rn + (j + 1) * self.Nr] = D1_wall[j]
                        J[row_i, :] = 0.0
                        J[row_i, rn + N4 + j * self.Nr:rn + N4 + (j + 1) * self.Nr] = D1_wall[j]
        return R, J

    def dR_dWi(self, X, Wi, pin_vec, dW=1e-4):
        Rp = self.residual_and_jacobian(X, Wi + dW, pin_vec, compute_jac=False)
        Rm = self.residual_and_jacobian(X, Wi - dW, pin_vec, compute_jac=False)
        return (Rp - Rm) / (2.0 * dW)

    def wave_observables(self, X, Wi):
        """Return physically meaningful amplitude metrics of the converged pipe travelling wave."""
        self._ensure_linear_cache(Wi)
        Qhat, c = self.unpack(X)
        N = self.Nr
        w = self.pg['w_rdr']
        # Fundamental axial velocity amplitude (max|2*ux_1|), total perturbation L2 energy, polymer stretch Tr(Q)
        ux1 = self.U_maps[1][1] @ Qhat[1]
        ur1 = self.U_maps[1][0] @ Qhat[1]
        # Total perturbation kinetic energy per unit length: E_u = sum_{n=-Mx}^{Mx} int_0^1 (|ur_n|^2 + |ux_n|^2) r dr / 0.5
        Eu = 0.0
        Ec = 0.0
        for n in range(0, self.Mx + 1):
            wt = 1.0 if n == 0 else 2.0
            ur_n = self.U_maps[n][0] @ Qhat[n]
            ux_n = self.U_maps[n][1] @ Qhat[n]
            Eu += wt * float(np.sum(w * (np.abs(ur_n)**2 + np.abs(ux_n)**2)))
            q = Qhat[n]
            Ec += wt * float(np.sum(w * (np.abs(q[0:N])**2 + 2.0*np.abs(q[N:2*N])**2 + np.abs(q[2*N:3*N])**2 + np.abs(q[3*N:4*N])**2)))
        # Mean flux change delta_Q / Q_lam
        ux0 = (self.U_maps[0][1] @ Qhat[0]).real
        dFlux = float(np.sum(w * ux0) / np.sum(w * self.base['U']))
        # Max |Tr(c_pert)| over (r, xi)
        n_xi = max(64, 4 * self.Mx)
        xi = np.linspace(0, 2 * np.pi, n_xi, endpoint=False)
        tr_pert = np.zeros((N, n_xi))
        tr_tot = (self.base['Cxx'] + self.base['Cyy'] + self.base['Czz'])[:, None] + np.zeros((1, n_xi))
        for n in range(0, self.Mx + 1):
            q = Qhat[n]
            trn = q[0:N] + q[2*N:3*N] + q[3*N:4*N]
            if n == 0:
                tr_pert += trn.real[:, None]
            else:
                tr_pert += 2.0 * np.real(trn[:, None] * np.exp(1j * n * xi[None, :]))
        tr_tot += tr_pert
        # Tail harmonic energy ratio (convergence indicator!)
        q_last = Qhat[self.Mx]
        E_last = 2.0 * float(np.sum(w * (np.abs(q_last[0:N])**2 + 2.0*np.abs(q_last[N:2*N])**2 + np.abs(q_last[2*N:3*N])**2 + np.abs(q_last[3*N:4*N])**2)))
        return dict(
            Wi=float(Wi), c=float(c), Umax_lam=float(self.base['U'][-1]),
            amp_ux1=float(2.0 * np.max(np.abs(ux1))),
            amp_ur1=float(2.0 * np.max(np.abs(ur1))),
            Eu_rms=float(np.sqrt(Eu)),
            Ec_rms=float(np.sqrt(Ec)),
            dFlux_rel=dFlux,
            max_tr_pert=float(np.max(np.abs(tr_pert))),
            min_tr_tot=float(np.min(tr_tot)),
            tail_ratio=float(np.sqrt(E_last / max(Ec, 1e-30))),
        )


# ==============================================================================
# 5. EXACT 3D FLOQUET SECONDARY STABILITY FOR AXISYMMETRIC PIPE TRAVELLING WAVE
# ==============================================================================
def pipe_3d_stokes_and_grads(pg, kx_val, m, Wi, beta):
    """
    Exact Re=0 3D spin-weighted Stokes operator for circular pipe at (kx_val, m).
    Returns stokes_map (4N x 6N: spin_dc -> [u+, u-, ux, p]), and physical velocity/gradient maps
    from spin_dc (each N x 6N).
    """
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    N = pg['Nr']
    inv_r = np.diag(1.0 / r)
    inv_r2 = np.diag(1.0 / r**2)
    I = np.eye(N, dtype=complex)
    ikx = 1j * kx_val * I

    def D1_s(s): return D1e if ((m + s) % 2 == 0) else D1o
    def D2_s(s): return D2e if ((m + s) % 2 == 0) else D2o
    def Lap_s(s): return D2_s(s) + inv_r @ D1_s(s) - ((m + s)**2) * inv_r2 - (kx_val**2) * I

    fac = -(1.0 - beta) / Wi
    if abs(kx_val) < 1e-14 and m == 0:
        # Axisymmetric mean perturbation (kx=0, m=0): ur=0, ut decoupled azimuthal shear, ux axial shear
        # u_+ = i*ut, u_- = -i*ut => (Lap_{+1} = Lap_{-1} = D2o + (1/r)D1o - 1/r^2)
        S_perp = beta * (D2o + inv_r @ D1o - inv_r2)
        S_perp[0, :] = 0.0; S_perp[0, 0] = 1.0
        # For m=0, kx=0: ur=0, ut satisfies beta*Lap_1*ut = fac*(D1e + 2/r)*c_rt
        # Note c_rt = -0.5j*(c++ - c--), and (div c)_t = (D1e + 2/r)*c_rt
        RHS_t = np.zeros((N, 6 * N), dtype=complex)
        RHS_t[:, 4*N:5*N] = fac * (D1e + 2.0 * inv_r) * (-0.5j)
        RHS_t[:, 5*N:6*N] = fac * (D1e + 2.0 * inv_r) * (+0.5j)
        RHS_t[0, :] = 0.0
        Ut_map = la.solve(S_perp, RHS_t)
        Ur_map = np.zeros((N, 6 * N), dtype=complex)
        S_x = beta * (D2e + inv_r @ D1e)
        S_x[0, :] = 0.0; S_x[0, 0] = 1.0
        RHS_x = np.zeros((N, 6 * N), dtype=complex)
        RHS_x[:, 2*N:3*N] = fac * 0.5 * (D1o + inv_r)
        RHS_x[:, 3*N:4*N] = fac * 0.5 * (D1o + inv_r)
        RHS_x[0, :] = 0.0
        Ux_map = la.solve(S_x, RHS_x)
        Up_map = 1j * Ut_map
        Um_map = -1j * Ut_map
    else:
        S = np.zeros((4 * N, 4 * N), dtype=complex)
        S[0:N, 0:N] = beta * Lap_s(+1); S[0:N, 3*N:4*N] = -(D1_s(0) - m * inv_r)
        S[N:2*N, N:2*N] = beta * Lap_s(-1); S[N:2*N, 3*N:4*N] = -(D1_s(0) + m * inv_r)
        S[2*N:3*N, 2*N:3*N] = beta * Lap_s(0); S[2*N:3*N, 3*N:4*N] = -ikx
        S[3*N:4*N, 0:N] = 0.5 * (D1_s(+1) + (m + 1) * inv_r)
        S[3*N:4*N, N:2*N] = 0.5 * (D1_s(-1) - (m - 1) * inv_r)
        S[3*N:4*N, 2*N:3*N] = ikx
        for comp in range(3):
            S[comp * N, :] = 0.0; S[comp * N, comp * N] = 1.0
        Div = np.zeros((4 * N, 6 * N), dtype=complex)
        Div[0:N, N:2*N] = fac * (D1_s(0) - m * inv_r)
        Div[0:N, 4*N:5*N] = fac * (D1_s(+2) + (m + 2) * inv_r)
        Div[0:N, 2*N:3*N] = fac * ikx
        Div[N:2*N, N:2*N] = fac * (D1_s(0) + m * inv_r)
        Div[N:2*N, 5*N:6*N] = fac * (D1_s(-2) - (m - 2) * inv_r)
        Div[N:2*N, 3*N:4*N] = fac * ikx
        Div[2*N:3*N, 2*N:3*N] = fac * 0.5 * (D1_s(+1) + (m + 1) * inv_r)
        Div[2*N:3*N, 3*N:4*N] = fac * 0.5 * (D1_s(-1) - (m - 1) * inv_r)
        Div[2*N:3*N, 0:N] = fac * ikx
        for comp in range(3):
            Div[comp * N, :] = 0.0
        sol = la.solve(S, Div)
        Up_map, Um_map, Ux_map = sol[0:N, :], sol[N:2*N, :], sol[2*N:3*N, :]
        Ur_map = 0.5 * (Up_map + Um_map)
        Ut_map = -0.5j * (Up_map - Um_map)

    D1_vp = D1_s(+1)
    D1_vx = D1_s(0)
    grads = dict(
        Ur=Ur_map, Ut=Ut_map, Ux=Ux_map, Up=Up_map, Um=Um_map,
        Grr=D1_vp @ Ur_map, Grt=D1_vp @ Ut_map, Grx=D1_vx @ Ux_map,
        Gtr=inv_r @ (1j * m * Ur_map - Ut_map),
        Gtt=inv_r @ (1j * m * Ut_map + Ur_map),
        Gtx=inv_r @ (1j * m * Ux_map),
        Gxr=ikx @ Ur_map, Gxt=ikx @ Ut_map, Gxx=ikx @ Ux_map,
    )
    return grads


def pipe_3d_floquet_block(pg, m, Qd, kxd, Ud_r, Ud_x, kx_k, grads_k, Wi, eps, is_total_mean=False, c_wave=0.0):
    """
    Build exact 6N x 6N 3D spin-weighted block mapping spin_dc_k (at mode kx_k, azimuthal m)
    to d(spin_dc_n)/dt via interaction with axisymmetric wave harmonic d (Qd, Ud_r, Ud_x at mode kxd).
    If is_total_mean=True (d=0), Qd is TOTAL mean conformation C_tot_0 = C_lam + Qhat_0 and
    Ud_x is TOTAL mean velocity U_tot_0 = U_lam + Uhat_0, and linear relaxation -(1/Wi)*I and
    moving-frame shift +i*kx_k*c_wave*I are included!
    """
    r, D1e, D1o = pg['r'], pg['D1e'], pg['D1o']
    N = pg['Nr']
    I = np.eye(N, dtype=complex)
    P_s2p = np.kron(M_S2P, I)
    P_p2s = np.kron(M_P2S, I)

    Qxx, Qxr, Qrr, Qtt = Qd[0:N], Qd[N:2*N], Qd[2*N:3*N], Qd[3*N:4*N]
    dQxx, dQxr, dQrr, dQtt = D1e @ Qxx, D1o @ Qxr, D1e @ Qrr, D1e @ Qtt
    # Axisymmetric wave velocity gradients (mode kxd, U_theta = 0):
    Grr_d = D1o @ Ud_r
    Grx_d = D1e @ Ud_x
    Gtt_d = Ud_r / r
    Gxr_d = 1j * kxd * Ud_r
    Gxx_d = 1j * kxd * Ud_x

    # Radial diff matrices for physical perturbation components (which match spin parities!):
    # cxx, crr, crt, ctt all have parity (-1)^m; cxr, cxt have parity (-1)^(m+1)!
    D1_m0 = D1e if (m % 2 == 0) else D1o
    D1_m1 = D1e if ((m + 1) % 2 == 0) else D1o

    # Part A: acts on physical perturbation dc_k = P_s2p @ spin_dc_k
    # Ordering of phys: 0:cxx, 1:cxr, 2:cxt, 3:crr, 4:crt, 5:ctt
    B_pp = np.zeros((6 * N, 6 * N), dtype=complex)
    # 1. Advection by axisymmetric wave -(Ud_r * d/dr + i*kx_k * Ud_x) (+ moving frame +i*kx_k*c_wave if d=0)
    u_shift = (Ud_x - c_wave) if is_total_mean else Ud_x
    adv_0 = -(Ud_r[:, None] * D1_m0) - np.diag(1j * kx_k * u_shift)
    adv_1 = -(Ud_r[:, None] * D1_m1) - np.diag(1j * kx_k * u_shift)
    for j in (0, 3, 4, 5):
        B_pp[j*N:(j+1)*N, j*N:(j+1)*N] += adv_0
    for j in (1, 2):
        B_pp[j*N:(j+1)*N, j*N:(j+1)*N] += adv_1

    # 2. Stretching of perturbation dc_k by axisymmetric wave velocity gradient (G_d^T dc + dc G_d):
    # Nonzero G_d: Gxx_d, Gxr_d, Grx_d, Grr_d, Gtt_d.
    # Let's write all 6 symmetric components explicitly:
    # xx: 2*(Gxx_d*dc_xx + Grx_d*dc_xr)
    B_pp[0:N, 0:N] += np.diag(2.0 * Gxx_d)
    B_pp[0:N, N:2*N] += np.diag(2.0 * Grx_d)
    # xr: Gxr_d*dc_xx + (Gxx_d + Grr_d)*dc_xr + Grx_d*dc_rr
    B_pp[N:2*N, 0:N] += np.diag(Gxr_d)
    B_pp[N:2*N, N:2*N] += np.diag(Gxx_d + Grr_d)
    B_pp[N:2*N, 3*N:4*N] += np.diag(Grx_d)
    # xt: (Gxx_d + Gtt_d)*dc_xt + Grx_d*dc_rt
    B_pp[2*N:3*N, 2*N:3*N] += np.diag(Gxx_d + Gtt_d)
    B_pp[2*N:3*N, 4*N:5*N] += np.diag(Grx_d)
    # rr: 2*(Gxr_d*dc_xr + Grr_d*dc_rr)
    B_pp[3*N:4*N, N:2*N] += np.diag(2.0 * Gxr_d)
    B_pp[3*N:4*N, 3*N:4*N] += np.diag(2.0 * Grr_d)
    # rt: Gxr_d*dc_xt + (Grr_d + Gtt_d)*dc_rt
    B_pp[4*N:5*N, 2*N:3*N] += np.diag(Gxr_d)
    B_pp[4*N:5*N, 4*N:5*N] += np.diag(Grr_d + Gtt_d)
    # tt: 2*Gtt_d*dc_tt
    B_pp[5*N:6*N, 5*N:6*N] += np.diag(2.0 * Gtt_d)

    # 3. sPTT relaxation linearized around Qd:
    # If is_total_mean: R_lin = -(1/Wi)*[1 + eps*Tr(Q_tot - I)]*dc - (eps/Wi)*Tr(dc)*(Q_tot - I)
    # Else (d != 0):    R_lin = -(eps/Wi)*[Tr(Qd)*dc + Tr(dc)*Qd]
    if is_total_mean:
        Q_mI = [Qxx - 1.0, Qxr, np.zeros(N), Qrr - 1.0, np.zeros(N), Qtt - 1.0]
        f_diag = (1.0 + eps * (Qxx + Qrr + Qtt - 3.0)) / Wi
    else:
        Q_mI = [Qxx, Qxr, np.zeros(N), Qrr, np.zeros(N), Qtt]
        f_diag = (eps * (Qxx + Qrr + Qtt)) / Wi
    for j in range(6):
        B_pp[j*N:(j+1)*N, j*N:(j+1)*N] -= np.diag(f_diag)
        if np.any(Q_mI[j] != 0.0):
            for ti in (0, 3, 5):
                B_pp[j*N:(j+1)*N, ti*N:(ti+1)*N] -= np.diag((eps / Wi) * Q_mI[j])

    A_phys = B_pp @ P_s2p

    # Part B: perturbation velocity advection & stretching of Qd:
    # -(du_r * dQ/dr + i*kxd * du_x * Q + (du_t / r) * R(Q)) + (G_k^T Q + Q G_k)
    # Remember exact cylindrical Christoffel R(Q) for axisymmetric Q (Q_rt=Q_xt=0, Q_rr != Q_tt):
    #   R_xt = +Qxr,  R_rt = Qrr - Qtt,  all others 0!
    Ur = grads_k['Ur']; Ut = grads_k['Ut']; Ux = grads_k['Ux']
    Grr = grads_k['Grr']; Grt = grads_k['Grt']; Grx = grads_k['Grx']
    Gtr = grads_k['Gtr']; Gtt = grads_k['Gtt']; Gtx = grads_k['Gtx']
    Gxr = grads_k['Gxr']; Gxt = grads_k['Gxt']; Gxx = grads_k['Gxx']

    # xx: -ur*dQxx - i*kxd*ux*Qxx + 2*(Qxx*Gxx + Qxr*Grx)
    A_phys[0:N, :] += -(dQxx[:, None] * Ur + (1j * kxd * Qxx)[:, None] * Ux) + 2.0 * (Qxx[:, None] * Gxx + Qxr[:, None] * Grx)
    # xr: -ur*dQxr - i*kxd*ux*Qxr + Qxx*Gxr + Qxr*(Gxx + Grr) + Qrr*Grx
    A_phys[N:2*N, :] += -(dQxr[:, None] * Ur + (1j * kxd * Qxr)[:, None] * Ux) + Qxx[:, None] * Gxr + Qxr[:, None] * (Gxx + Grr) + Qrr[:, None] * Grx
    # xt: -(ut/r)*Qxr + Qxx*Gxt + Qxr*Grt + Qtt*Gtx
    A_phys[2*N:3*N, :] += -((Qxr / r)[:, None] * Ut) + Qxx[:, None] * Gxt + Qxr[:, None] * Grt + Qtt[:, None] * Gtx
    # rr: -ur*dQrr - i*kxd*ux*Qrr + 2*(Qxr*Gxr + Qrr*Grr)
    A_phys[3*N:4*N, :] += -(dQrr[:, None] * Ur + (1j * kxd * Qrr)[:, None] * Ux) + 2.0 * (Qxr[:, None] * Gxr + Qrr[:, None] * Grr)
    # rt: -(ut/r)*(Qrr - Qtt) + Qxr*Gxt + Qrr*Grt + Qtt*Gtr
    A_phys[4*N:5*N, :] += -(((Qrr - Qtt) / r)[:, None] * Ut) + Qxr[:, None] * Gxt + Qrr[:, None] * Grt + Qtt[:, None] * Gtr
    # tt: -ur*dQtt - i*kxd*ux*Qtt + 2*Qtt*Gtt
    A_phys[5*N:6*N, :] += -(dQtt[:, None] * Ur + (1j * kxd * Qtt)[:, None] * Ux) + 2.0 * (Qtt[:, None] * Gtt)

    return P_p2s @ A_phys


def build_pipe_floquet_matrix(tw_solver, X, Wi, m, gamma_fl=0.0, M_F=None, kappa=None):
    """
    Assemble the exact 3D Floquet secondary stability matrix A_F around converged axisymmetric pipe
    travelling wave (X, Wi) for azimuthal wavenumber m and Floquet detuning gamma_fl in [0, 0.5].
    If kappa > 0 (default tw_solver.kappa), adds exact spin-weighted cylindrical Laplacian kappa*Lap
    and enforces exact Neumann wall BC (d/dr = 0 at r=1) by interior-node elimination, returning
    the reduced matrix A_F (size 6*(Nr-1)*(2*M_F+1)) plus prolongation operator P_bc mapping
    reduced eigenvectors back to full 6*Nr*(2*M_F+1) spin vectors (or None when kappa=0).
    """
    tw_solver._ensure_linear_cache(Wi)
    Qhat, c_wave = tw_solver.unpack(X)
    pg = tw_solver.pg
    N = pg['Nr']
    N6 = 6 * N
    Mx = tw_solver.Mx
    kx = tw_solver.kx
    if M_F is None:
        M_F = Mx
    if kappa is None:
        kappa = getattr(tw_solver, 'kappa', 0.0)

    # Compute total mean wave fields (d=0) and harmonic velocities Uhat[d]
    base = tw_solver.base
    Q0_tot = np.concatenate([base['Cxx'], base['Cxy'], base['Cyy'], base['Czz']]).astype(complex) + Qhat[0]
    U0_r = (tw_solver.U_maps[0][0] @ Qhat[0])
    U0_x = base['U'].astype(complex) + (tw_solver.U_maps[0][1] @ Qhat[0])

    Uhat = {0: (U0_r, U0_x)}
    Q_eff = {0: Q0_tot}
    for d in range(1, Mx + 1):
        ur_d = tw_solver.U_maps[d][0] @ Qhat[d]
        ux_d = tw_solver.U_maps[d][1] @ Qhat[d]
        Uhat[d] = (ur_d, ux_d)
        Uhat[-d] = (np.conj(ur_d), np.conj(ux_d))
        Q_eff[d] = Qhat[d]
        Q_eff[-d] = Qhat[-d]

    modes = list(range(-M_F, M_F + 1))
    n_modes = len(modes)
    grads_list = {}
    for k in modes:
        kx_k = (k + gamma_fl) * kx
        grads_list[k] = pipe_3d_stokes_and_grads(pg, kx_k, m, Wi, tw_solver.beta)

    A_F = np.zeros((n_modes * N6, n_modes * N6), dtype=complex)
    r, D1e, D1o, D2e, D2o = pg['r'], pg['D1e'], pg['D1o'], pg['D2e'], pg['D2o']
    inv_r = np.diag(1.0 / r)
    inv_r2 = np.diag(1.0 / r**2)
    I_N = np.eye(N, dtype=complex)
    spins = [0, 0, +1, -1, +2, -2]

    for i_n, n in enumerate(modes):
        for i_k, k in enumerate(modes):
            d = n - k
            if -Mx <= d <= Mx:
                kx_k = (k + gamma_fl) * kx
                blk = pipe_3d_floquet_block(
                    pg, m, Q_eff[d], d * kx, Uhat[d][0], Uhat[d][1],
                    kx_k, grads_list[k], Wi, tw_solver.eps,
                    is_total_mean=(d == 0), c_wave=c_wave
                )
                if d == 0 and kappa > 0.0:
                    for j, s in enumerate(spins):
                        D1s = D1e if ((m + s) % 2 == 0) else D1o
                        D2s = D2e if ((m + s) % 2 == 0) else D2o
                        Lap_s = D2s + inv_r @ D1s - ((m + s)**2) * inv_r2 - (kx_k**2) * I_N
                        blk[j*N:(j+1)*N, j*N:(j+1)*N] += kappa * Lap_s
                A_F[i_n * N6:(i_n + 1) * N6, i_k * N6:(i_k + 1) * N6] = blk

    if kappa > 0.0:
        Ni = N - 1
        N6i = 6 * Ni
        P_one = np.zeros((N6, N6i), dtype=complex)
        R_one = np.zeros((N6i, N6), dtype=complex)
        for j, s in enumerate(spins):
            D1s = D1e if ((m + s) % 2 == 0) else D1o
            P_one[j*N, j*Ni:(j+1)*Ni] = -D1s[0, 1:] / D1s[0, 0]
            P_one[j*N+1:(j+1)*N, j*Ni:(j+1)*Ni] = np.eye(Ni)
            R_one[j*Ni:(j+1)*Ni, j*N+1:(j+1)*N] = np.eye(Ni)
        # Apply block-diagonal R_one and P_one efficiently across harmonics
        A_red = np.zeros((n_modes * N6i, n_modes * N6i), dtype=complex)
        for i_n in range(n_modes):
            for i_k in range(n_modes):
                A_red[i_n*N6i:(i_n+1)*N6i, i_k*N6i:(i_k+1)*N6i] = R_one @ A_F[i_n*N6:(i_n+1)*N6, i_k*N6:(i_k+1)*N6] @ P_one
        return A_red, modes, grads_list, Q_eff, Uhat, c_wave, P_one
    return A_F, modes, grads_list, Q_eff, Uhat, c_wave, None

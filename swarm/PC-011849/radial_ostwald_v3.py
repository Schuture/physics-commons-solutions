"""
Clean radial Ostwald test:
1. Fix flat_kink_init bug (use exact brentq/ODE or clamp-free integration, check phi0[0] == p_in!).
2. Initialize with the EXACT asymptotic bulk profiles (delta_in, delta_out) to cut transients,
   AND verify convergence in t_fac = 2, 4, 8 AND dr = 0.5, 0.25, 0.125!
3. Check BOTH sig_flux and sig_Rdot and print flat(r*J_r) AND mu(R_max) - mu0_d!
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from scipy.sparse import diags
from scipy.linalg import solve_banded
from sharp_interface import compute_tensions, psi_and_deriv

def flat_kink_exact(r_grid, R, p1, p2, lam, nu, zeta, is_bubble=False):
    # Integrate dphi/dz directly on [p1, p2] using exact log-safe psi' and exact W(phi)
    # Wait: for p1_d, p2_d slightly shifted from continuum, ALWAYS build the kink from the
    # EXACT continuum (p1_c, p2_c) and just use it as initial guess!
    mu0 = -p1 + p1**3
    phis = np.linspace(p1 + 1e-7, p2 - 1e-7, 8000)
    b = 2.0 * lam + nu - zeta
    if abs(nu) < 1e-14:
        s = b
        # dpsi = exp(-s*(phi - phi_mid)) so never overflows/underflows!
        pmid = 0.5 * (p1 + p2)
        dpsi = np.exp(-s * (phis - pmid))
    else:
        y = 1.0 - nu * phis
        dpsi = y ** (b / nu)
    fp = (-phis + phis**3 - mu0) * dpsi
    # W(phi) = int_{p1}^{phi} (f'(s) - mu0) * psi'(s) ds
    W = np.zeros_like(phis)
    W[1:] = np.cumsum(0.5 * (fp[:-1] + fp[1:]) * np.diff(phis))
    W = np.maximum(W, 0.0)
    # Exclude tiny negative noise at endpoints: force quadratic behavior near endpoints
    K = 1.0 - nu * phis
    dphi_dz = np.sqrt(np.maximum(1e-30, 2.0 * W / (K * dpsi)))
    # Integrate z = int dphi / dphi_dz only on interior where W > 1e-14
    good = W > 1e-12 * np.max(W)
    pg = phis[good]; dg = dphi_dz[good]
    zg = np.zeros_like(pg)
    inv_d = 1.0 / dg
    zg[1:] = np.cumsum(0.5 * (inv_d[:-1] + inv_d[1:]) * np.diff(pg))
    zg -= zg[np.argmin(np.abs(pg - 0.5*(p1 + p2)))]
    z_q = (r_grid - R) if is_bubble else (R - r_grid)
    return np.interp(z_q, zg, pg, left=p1, right=p2)

def discrete_1d_binodals_clean(lam, nu, zeta, dr, p1_c, p2_c, L=64.0):
    N = int(round(L / dr))
    x = (np.arange(N) + 0.5) * dr
    phi = flat_kink_exact(x, 0.5 * L, p1_c, p2_c, lam, nu, zeta, is_bubble=False)
    inv_dr = 1.0 / dr; inv_dr2 = 1.0 / (dr * dr)
    c_l = np.full(N, inv_dr2); c_l[0] = 0.0
    c_r = np.full(N, inv_dr2); c_r[-1] = 0.0
    Lm = diags([c_l[1:], -(c_l + c_r), c_r[:-1]], [-1, 0, 1], shape=(N, N), format='csr')
    a_stab = 3.0; k_stab = 1.0 + abs(nu) * max(abs(p1_c), abs(p2_c))
    L_lin = a_stab * Lm - k_stab * (Lm @ Lm)
    dt = 0.2 if dr >= 0.25 else 0.1
    A = (-dt * L_lin).tocsr(); A.setdiag(A.diagonal() + 1.0)
    ab = np.zeros((5, N))
    for k in range(-2, 3):
        d = A.diagonal(k)
        if k >= 0: ab[2-k, k:] = d
        else: ab[2-k, :N+k] = d
    for step in range(40000):
        lap = Lm @ phi
        gf = np.zeros(N + 1); gf[1:N] = (phi[1:] - phi[:-1]) * inv_dr
        g2_c = 0.5 * (gf[:-1]**2 + gf[1:]**2)
        mu = -phi + phi**3 - lap + lam * g2_c
        if nu != 0.0: mu = mu + 0.5 * nu * (Lm @ (phi * phi))
        Jf = np.zeros(N + 1)
        Jf[1:N] = -(mu[1:] - mu[:-1]) * inv_dr + zeta * 0.5 * (lap[1:] + lap[:-1]) * gf[1:N]
        rhs = -(Jf[1:] - Jf[:-1]) * inv_dr
        phi += solve_banded((2, 2), ab, dt * rhs, check_finite=False)
        if step % 1000 == 999 and np.max(np.abs(rhs)) < 1e-13:
            break
    p2_d, p1_d = float(phi[0]), float(phi[-1])
    mu0_d = float(-p1_d + p1_d**3)
    return p1_d, p2_d, mu0_d, float(np.max(np.abs(Jf))), phi

def run_radial_clean(R, lam, nu, zeta, is_bub=False, dr=0.25, ratio=4.0, t_fac=4.0, dt=0.1, cache={}):
    inf = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1_c, p2_c = inf['p1'], inf['p2']
    key = (lam, nu, zeta, dr)
    if key not in cache:
        cache[key] = discrete_1d_binodals_clean(lam, nu, zeta, dr, p1_c, p2_c)
    p1_d, p2_d, mu0_d, j_res, _ = cache[key]
    p_out = p2_d if is_bub else p1_d
    p_in = p1_d if is_bub else p2_d
    dphi = p2_d - p1_d
    sig_th = inf['sigma_B'] if is_bub else inf['sigma_D']
    sig_in = inf['sigma_D'] if is_bub else inf['sigma_B']
    fpp_out = -1.0 + 3.0 * p_out**2
    fpp_in = -1.0 + 3.0 * p_in**2

    R_max = ratio * R
    N = int(round(R_max / dr))
    r = (np.arange(N) + 0.5) * dr
    rf = np.arange(N + 1) * dr
    inv_rdr = 1.0 / (r * dr)
    c_l = rf[:-1] / (r * dr * dr); c_r = rf[1:] / (r * dr * dr)
    sub = np.zeros(N); sup = np.zeros(N)
    sub[1:] = c_l[1:]; sup[:-1] = c_r[:-1]
    diag = -(c_l + c_r); diag[-1] = -(c_l[-1] + 2.0 * c_r[-1])
    rhs_bc = 2.0 * c_r[-1]
    Lm = diags([sub[1:], diag, sup[:-1]], [-1, 0, 1], shape=(N, N), format='csr')
    def apply_L(u, u_bc):
        out = Lm @ u; out[-1] += rhs_bc * u_bc; return out
    def compute_J_rhs(phi):
        lap = apply_L(phi, p_out)
        gf = np.zeros(N + 1); gf[1:N] = (phi[1:] - phi[:-1]) / dr; gf[N] = 2.0 * (p_out - phi[N - 1]) / dr
        g2_c = 0.5 * (gf[:-1]**2 + gf[1:]**2)
        mu = -phi + phi**3 - lap + lam * g2_c
        if nu != 0.0: mu = mu + 0.5 * nu * apply_L(phi * phi, p_out * p_out)
        Jf = np.zeros(N + 1)
        Jf[1:N] = -(mu[1:] - mu[:-1]) / dr + zeta * 0.5 * (lap[1:] + lap[:-1]) * gf[1:N]
        Jf[N] = -2.0 * (mu0_d - mu[N - 1]) / dr
        return Jf, -(rf[1:] * Jf[1:] - rf[:-1] * Jf[:-1]) * inv_rdr

    # Initialize from exact CONTINUUM kink, shifted smoothly to (p1_d, p2_d) + bulk delta_in / delta_out!
    phi = flat_kink_exact(r, R, p1_c, p2_c, lam, nu, zeta, is_bubble=is_bub)
    # Rescale linearly onto [p1_d, p2_d]
    w_in = (phi - p1_c) / (p2_c - p1_c)  # 1 inside droplet, 0 outside
    if is_bub: w_in = 1.0 - w_in         # 1 inside bubble, 0 outside
    sgn = -1.0 if is_bub else 1.0
    delta_in = sgn * sig_in / (R * dphi * fpp_in)
    delta_out = sgn * sig_th / (R * dphi * fpp_out)
    # Wait: verify signs!
    # Droplet (sgn=+1): p_in = p2 > p1, mu_in = mu0 + sig_B/(R*dphi) => delta_in > 0!
    #                   mu_out = mu0 + sig_D/(R*dphi) => delta_out > 0!
    # Bubble (sgn=-1):  p_in = p1 < p2, mu_in = mu0 - sig_D/(R*dphi) => delta_in < 0!
    #                   mu_out = mu0 - sig_B/(R*dphi) => delta_out < 0!
    log_prof = np.log(np.maximum(R_max / np.maximum(r, R), 1.0)) / np.log(R_max / R)
    phi = p_out + w_in * (p_in - p_out + delta_in) + (1.0 - w_in) * delta_out * log_prof

    a_stab = 3.0; k_stab = 1.0 + abs(nu) * max(abs(p1_d), abs(p2_d))
    L_lin = a_stab * Lm - k_stab * (Lm @ Lm)
    A = (-dt * L_lin).tocsr(); A.setdiag(A.diagonal() + 1.0)
    ab = np.zeros((5, N))
    for k in range(-2, 3):
        d = A.diagonal(k)
        if k >= 0: ab[2-k, k:] = d
        else: ab[2-k, :N+k] = d

    t_end = max(200.0, t_fac * R * R)
    nsteps = int(round(t_end / dt))
    pmid = 0.5 * (p1_d + p2_d)
    def get_R(phi):
        s = phi - pmid
        i0 = np.where(s[:-1] * s[1:] <= 0)[0][0]
        return r[i0] + (r[i0+1] - r[i0]) * (-s[i0]) / (s[i0+1] - s[i0])

    s_snap = int(0.8 * nsteps)
    Rc0 = None
    for step in range(nsteps):
        _, rhs = compute_J_rhs(phi)
        phi += solve_banded((2, 2), ab, dt * rhs, check_finite=False)
        if step == s_snap:
            Rc0 = get_R(phi); t0 = (step + 1) * dt
    Rc1 = get_R(phi)
    R_dot = (Rc1 - Rc0) / (t_end - t0)
    Rm = 0.5 * (Rc0 + Rc1)
    sig_Rdot = -sgn * (dphi**2) * R_dot * (Rm**2) * np.log(R_max / Rm)
    Jf, _ = compute_J_rhs(phi)
    rJ = rf * Jf
    m = (rf >= Rc1 + 0.4 * (R_max - Rc1)) & (rf <= R_max - 4 * dr)
    Cm = float(np.mean(rJ[m])); Cs = float(np.std(rJ[m]))
    sig_flux = sgn * dphi * Cm * Rc1 * np.log(R_max / Rc1)
    # Also compute implied discrete sigma_D shift: check delta_out(R) via extrapolation of phi - p_out vs ln(R_max/r)
    return dict(R=R, Rc=Rc1, sig_flux=sig_flux, sig_Rdot=sig_Rdot, sig_th=sig_th,
                flat=Cs / max(abs(Cm), 1e-15), p0=float(phi[0]), pin_th=p_in+delta_in, t_end=t_end)

if __name__ == "__main__":
    cache = {}
    print("=== Convergence check: t_fac=1, 2, 4 at R=24, dr=0.25 ===")
    for label, lam, nu, zeta, is_bub in [
        ("AMB  YMP l=2,x=0",     2.0, 0.0,  0.0, False),
        ("AMB+ YMP l=0,x=-3",    0.0, 0.0, -3.0, False),
        ("AMB+ BM  l=-1,z=1(B)",-1.0, 0.5,  1.0, True),
    ]:
        for tf in [1.0, 2.0, 4.0]:
            res = run_radial_clean(24, lam, nu, zeta, is_bub=is_bub, dr=0.25, t_fac=tf, dt=0.1, cache=cache)
            print(f"  {label:20s} tf={tf:.0f}: Rc={res['Rc']:5.2f} p0={res['p0']:+.5f}(th {res['pin_th']:+.5f}) sig_flux={res['sig_flux']:+.5f} sig_Rdot={res['sig_Rdot']:+.5f} th={res['sig_th']:+.5f} flat={res['flat']:.2e}")

    print("\n=== Large-R scaling (dr=0.25, t_fac=2.0, ratio=4.0) ===")
    for label, lam, nu, zeta, is_bub in [
        ("MB passive",           0.0, 0.0,  0.0, False),
        ("AMB  YMP l=1,x=0",     1.0, 0.0,  0.0, False),
        ("AMB  YMP l=2,x=0",     2.0, 0.0,  0.0, False),
        ("AMB+ YMP l=0,x=-1",    0.0, 0.0, -1.0, False),
        ("AMB+ YMP l=0,x=-2",    0.0, 0.0, -2.0, False),
        ("AMB+ YMP l=0,x=-3",    0.0, 0.0, -3.0, False),
        ("AMB+ YMP l=2,x=-2",    2.0, 0.0, -2.0, False),
        ("AMB  BM  l=2,nu=0.5",  2.0, 0.5,  0.0, False),
        ("AMB+ BM  l=-1,z=1(B)",-1.0, 0.5,  1.0, True),
    ]:
        print(f"\n--- {label} (bubble={is_bub}) ---")
        for R in [16, 24, 32, 48, 64]:
            res = run_radial_clean(R, lam, nu, zeta, is_bub=is_bub, dr=0.25, t_fac=2.0, dt=0.1, cache=cache)
            err = res['sig_flux'] - res['sig_th']
            print(f"  R={R:2d} (Rc={res['Rc']:5.2f}): sig_flux={res['sig_flux']:+.5f} sig_Rdot={res['sig_Rdot']:+.5f} th={res['sig_th']:+.5f} err={err:+.5f} err*R={err*R:+.3f} flat={res['flat']:.2e}")

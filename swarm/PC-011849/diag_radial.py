import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from radial_ostwald_v3 import flat_kink_exact as flat_kink_init, discrete_1d_binodals_clean as discrete_1d_binodals
from sharp_interface import compute_tensions

# 1. Check flat_kink_init midpoint and discrete_1d_binodals vs exact continuum!
for name, lam, nu, zeta, is_bub in [
    ("MB", 0, 0, 0, False),
    ("AMB l=2", 2, 0, 0, False),
    ("AMB+ l=0,x=-3", 0, 0, -3, False),
    ("AMB+ BM l=-1,z=1(B)", -1, 0.5, 1, True),
]:
    inf = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1_d, p2_d, mu0_d, j_res, _ = discrete_1d_binodals(lam, nu, zeta, 0.25, inf['p1'], inf['p2'])
    mu_err = abs((-p2_d + p2_d**3) - mu0_d)
    # Check flat_kink_init initial zero crossing at R=32
    r = (np.arange(512) + 0.5) * 0.25
    phi0 = flat_kink_init(r, 32.0, inf['p1'], inf['p2'], lam, nu, zeta, is_bubble=is_bub)
    pmid = 0.5 * (inf['p1'] + inf['p2'])
    i0 = np.where((phi0[:-1]-pmid)*(phi0[1:]-pmid) <= 0)[0][0]
    Rc_init = r[i0] + (r[i0+1]-r[i0])*(-(phi0[i0]-pmid))/(phi0[i0+1]-phi0[i0])
    # Check bulk chemical potential mu0_d vs exact mu0
    mu_exact = inf['mu0']
    print(f"{name:20s} | p1_c={inf['p1']:+.6f} p1_d={p1_d:+.6f} (diff={p1_d-inf['p1']:+.2e}) | p2_c={inf['p2']:+.6f} p2_d={p2_d:+.6f} | mu_err={mu_err:.2e} j_res={j_res:.2e} | Rc_init={Rc_init:.3f}")
    # Check exact discrete mu(r) in bulk of radial problem
    print(f"   f'(p1_d)={-p1_d+p1_d**3:+.8f}, f'(p2_d)={-p2_d+p2_d**3:+.8f}, mu_exact={mu_exact:+.8f}, df={(-p1_d+p1_d**3)-mu_exact:+.2e}")
    # Check flat_kink_init values inside/outside
    print(f"   phi0[0]={phi0[0]:+.5f}, phi0[-1]={phi0[-1]:+.5f}, phi0(R=32)={np.interp(32.0, r, phi0):+.5f}")
    # Wait: check sign of lam in flat_kink_init vs radial_ostwald_v2!
    # In flat_kink_init: dphi/dz = +sqrt(2W/(K*dpsi)), z = R - r (droplet) => phi increases with z => decreases with r.
    # CHECK W(phi) sign! And check if b = 2*lam + nu - zeta gives K*dpsi!
    # Check 1D ODE residual of phi0 directly!
    dr = 0.25
    lap = (phi0[2:] - 2*phi0[1:-1] + phi0[:-2]) / dr**2
    px = (phi0[2:] - phi0[:-2]) / (2*dr)
    # Wait: for flat 1D: mu = -phi + phi^3 - lap + lam*px^2 + (nu/2)*lap(phi^2) - (zeta/2)*px^2
    lap2 = (phi0[2:]**2 - 2*phi0[1:-1]**2 + phi0[:-2]**2) / dr**2
    mu_1d = -phi0[1:-1] + phi0[1:-1]**3 - lap + (lam - 0.5*zeta)*px**2 + 0.5*nu*lap2
    print(f"   max|mu_1d - mu_exact| across kink = {np.max(np.abs(mu_1d - mu_exact)):.3e}")

# 2. Check ACTUAL discrete_1d_binodals error in the steady-state residual on a 1D vs 2D radial kink!
# Print Rc(t) and r*J_r(r) for AMB l=2, R=32 and AMB+ l=0,x=-3, R=32 and AMB+ BM l=-1,z=1(B), R=32!
from scipy.sparse import diags
from scipy.linalg import solve_banded

def trace_radial(name, R, lam, nu, zeta, is_bub, dr=0.25, dt=0.05, t_end=100.0):
    inf = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1_d, p2_d, mu0_d, _, _ = discrete_1d_binodals(lam, nu, zeta, dr, inf['p1'], inf['p2'], L=128.0)
    p_out = p2_d if is_bub else p1_d
    dphi = p2_d - p1_d
    R_max = 4.0 * R
    N = int(round(R_max / dr))
    r = (np.arange(N) + 0.5) * dr
    rf = np.arange(N + 1) * dr
    inv_rdr = 1.0 / (r * dr)
    c_l = rf[:-1] / (r * dr * dr)
    c_r = rf[1:] / (r * dr * dr)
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
        if nu != 0.0: mu = mu + 0.5 * nu * apply_L(phi*phi, p_out*p_out)
        Jf = np.zeros(N + 1)
        Jf[1:N] = -(mu[1:] - mu[:-1]) / dr + zeta * 0.5 * (lap[1:] + lap[:-1]) * gf[1:N]
        Jf[N] = -2.0 * (mu0_d - mu[N - 1]) / dr
        return Jf, -(rf[1:] * Jf[1:] - rf[:-1] * Jf[:-1]) * inv_rdr
    phi = flat_kink_init(r, R, p1_d, p2_d, lam, nu, zeta, is_bubble=is_bub)
    a_stab = 3.0; k_stab = 1.0 + abs(nu)*max(abs(p1_d), abs(p2_d))
    L_lin = a_stab*Lm - k_stab*(Lm @ Lm)
    A = (-dt * L_lin).tocsr(); A.setdiag(A.diagonal() + 1.0)
    ab = np.zeros((5, N))
    for k in range(-2, 3):
        d = A.diagonal(k)
        if k >= 0: ab[2-k, k:] = d
        else: ab[2-k, :N+k] = d
    pmid = 0.5*(p1_d+p2_d)
    print(f"\n=== Trace {name} R={R} (p1_d={p1_d:.6f}, p2_d={p2_d:.6f}, p_out={p_out:.6f}, sig_th={inf['sigma_B'] if is_bub else inf['sigma_D']:.5f}) ===")
    nsteps = int(round(t_end / dt))
    for step in range(1, nsteps + 1):
        _, rhs = compute_J_rhs(phi)
        phi += solve_banded((2, 2), ab, dt * rhs, check_finite=False)
        if step in [1, 10, 100, nsteps//4, nsteps//2, nsteps]:
            Jf, _ = compute_J_rhs(phi)
            i0 = np.where((phi[:-1]-pmid)*(phi[1:]-pmid) <= 0)[0][0]
            Rc = r[i0] + (r[i0+1]-r[i0])*(-(phi[i0]-pmid))/(phi[i0+1]-phi[i0])
            rJ = rf * Jf
            # Print r*J_r at r = 0.5R, R+10, 2R, 3R, 3.8R
            pts = [0.5*R, R+10, 2*R, 3*R, 3.8*R]
            vals = [np.interp(p, rf, rJ) for p in pts]
            sgn = -1.0 if is_bub else 1.0
            sig_est = sgn * dphi * np.interp(2.5*R, rf, rJ) * Rc * np.log(R_max/Rc)
            print(f"  t={step*dt:7.2f} Rc={Rc:6.3f} phi[0]={phi[0]:+.5f} phi[-1]={phi[-1]:+.5f} rJ@{pts}={[f'{v:+.2e}' for v in vals]} sig@2.5R={sig_est:+.5f}")

trace_radial("AMB l=2", 32, 2.0, 0.0, 0.0, False, t_end=1500.0, dt=0.1)
trace_radial("AMB+ l=0,x=-3", 32, 0.0, 0.0, -3.0, False, t_end=1500.0, dt=0.1)
trace_radial("AMB+ BM l=-1,z=1(B)", 32, -1.0, 0.5, 1.0, True, t_end=1500.0, dt=0.1)

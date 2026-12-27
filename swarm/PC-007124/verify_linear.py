import subprocess, os
import numpy as np
from scipy.special import wofz, i0e
from scipy.optimize import root, curve_fit

def Z(z):
    return 1j * np.sqrt(np.pi) * wofz(z)

def exact_disp(z, kperp_rhoi, beta_ratio=1.0, tau=1.0, Zq=1.0):
    tau_bar_inv = (Zq / tau) * (1.0 - i0e(0.5 * kperp_rhoi**2))
    tau_bar = 1.0 / tau_bar_inv
    kperp_de = kperp_rhoi / np.sqrt(tau * beta_ratio)
    return (2*z**2 / kperp_de**2 - tau_bar) * (1.0 + z * Z(z)) - 1.0

def solve_exact(kperp_rhoi, beta_ratio=1.0, tau=1.0, Zq=1.0):
    tau_bar = 1.0 / ((Zq / tau) * (1.0 - i0e(0.5 * kperp_rhoi**2)))
    kde = kperp_rhoi / np.sqrt(tau * beta_ratio)
    g0 = (kperp_rhoi * np.sqrt(Zq / (2.0 * tau))) * np.sqrt((1.0 + tau_bar) / (1.0 + kde**2)) * np.sqrt(Zq / beta_ratio)
    sol = root(lambda x: [exact_disp(x[0]+1j*x[1], kperp_rhoi, beta_ratio, tau, Zq).real,
                          exact_disp(x[0]+1j*x[1], kperp_rhoi, beta_ratio, tau, Zq).imag],
               [g0, -0.1 * min(g0, kde**2 + 0.01)], tol=1e-13)
    return sol.x[0] + 1j * sol.x[1]

cases = [
    (1, 0, 1, 0.10, 1.0, 128, 1e-11, 2.0, 0.004),   # kp*rhoi = 0.6283, beta_ratio = 1
    (2, 0, 1, 0.10, 1.0, 128, 1e-11, 1.5, 0.004),   # kp*rhoi = 1.2566, beta_ratio = 1
    (3, 0, 1, 0.10, 1.0, 128, 1e-11, 1.2, 0.004),   # kp*rhoi = 1.8850, beta_ratio = 1
    (1, 0, 1, 0.04, 1.0, 128, 1e-11, 3.0, 0.004),   # kp*rhoi = 0.2513, beta_ratio = 1
    (2, 0, 1, 0.10, 16.0, 128, 1e-11, 1.5, 0.002),  # kp*rhoi = 1.2566, beta_ratio = 16
    (4, 0, 1, 0.10, 100.0, 128, 1e-11, 1.0, 0.001), # kp*rhoi = 2.5133, beta_ratio = 100
]

print(f"{'nx,ny,nz':>8} {'kp*rhoi':>8} {'beta/r':>7} {'w_exact':>10} {'w_num':>10} {'w_err':>9} {'g_exact':>10} {'g_num':>10} {'g_err':>9}")
max_rel_w = 0.0
max_rel_g = 0.0
for nx, ny, nz, rho_i, br, M, nuc, tend, dt in cases:
    out = f"lin_{nx}_{ny}_{nz}_r{rho_i}_{br}"
    cmd = ["./krehm", "--Nperp", "16", "--Nz", "8", "--M", str(M),
           "--rho_i", str(rho_i), "--beta_ratio", str(br),
           "--nu_perp", "0", "--nu_col", str(nuc), "--col_p", "6",
           "--dt", str(dt), "--t_end", str(tend), "--diag_every", str(dt * 2),
           "--test_mode", "1", "--lin_nx", str(nx), "--lin_ny", str(ny), "--lin_nz", str(nz),
           "--threads", "1", "--out", out]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    data = np.loadtxt(out + "_linear.csv", delimiter=",", skiprows=1)
    t = data[:, 0]
    y0 = data[:, 1] + 1j * data[:, 2]
    # Fit single damped exponential A * exp(-i*(w - i*g)*t) skipping initial transient
    # For kp*rhoi >= 0.6 at beta_ratio=1, fast transient dies within ~0.3 t_A; fit last 60% of window
    kp = 2 * np.pi * np.hypot(nx, ny)
    kpar_vthe = 2 * np.pi * abs(nz) * np.sqrt(br)
    z_ex = solve_exact(kp * rho_i, br)
    w_ex = z_ex.real * kpar_vthe
    g_ex = -z_ex.imag * kpar_vthe
    # Skip initial transient (after decay of opposing wave / initial mismatch)
    mask = t >= (0.35 * tend)
    tt = t[mask] - t[mask][0]
    yy = y0[mask] / np.max(np.abs(y0[mask]))
    # Complex least squares for two counter-propagating waves: A*exp((-g - i*w)*t) + B*exp((-g + i*w)*t)
    def resid(p):
        g, w = p
        Phi = np.column_stack([np.exp((-g - 1j*w)*tt), np.exp((-g + 1j*w)*tt)])
        c, *_ = np.linalg.lstsq(Phi, yy, rcond=None)
        r = Phi @ c - yy
        return np.concatenate([r.real, r.imag])
    from scipy.optimize import least_squares
    res = least_squares(resid, [g_ex * 0.95, w_ex * 1.01], xtol=1e-13, ftol=1e-13, gtol=1e-13)
    g_num, w_num = res.x
    rw = abs(w_num - w_ex) / w_ex
    rg = abs(g_num - g_ex) / g_ex
    max_rel_w = max(max_rel_w, rw)
    max_rel_g = max(max_rel_g, rg)
    print(f"{nx},{ny},{nz:>2d}   {kp*rho_i:8.4f} {br:7.1f} {w_ex:10.5f} {w_num:10.5f} {rw:9.2e} {g_ex:10.5f} {g_num:10.5f} {rg:9.2e}")
print(f"\nMAX rel err: omega = {max_rel_w:.2e}, gamma = {max_rel_g:.2e}")

"""Rigorous diagnostic of the cusp cutoff claimed in arXiv:2608.31163.

Tests three exact questions on the KT1 loop (alpha=0.5, phi=0) of 2608.31163:
1. Evaluate the linearized metric perturbation contraction -(1/2) h_{mu nu} V^mu V^nu / (G mu)
   near and along the cusp trajectory V^mu = (1, 0, 0, 1) (matching 2608.31163 Fig. 4).
   Verify convergence in worldsheet grid resolution M and offset distance eps.
2. Evaluate the flat-cone retarded GW spectrum dP_n/dOmega along n_hat = (0,0,1)
   when the loop is placed in a strictly FLAT spacetime with a constant coordinate-time
   rescaling t_tilde = (1 + eps) t (so g_{00} = -(1-2eps), |v_tilde| = 1/(1+eps) ~ 1 - eps),
   with ZERO physical self-force. Measure the cutoff n_c(eps) and fit the exponent
   n_c ~ eps^p, verifying convergence in quadrature grid M.
3. Also test the exact Drew-Rybak (2512.12258 Eq. 42) Airy prediction analytically
   for KT1, comparing with 2608.31163 Fig. 3.
"""
import json, math
import numpy as np
from scipy.special import airy

def kt1_AB(alpha=0.5, phi=0.0, L=1.0, M=20000):
    z = (np.arange(M) + 0.5) * (2.0 * math.pi / M)
    A = (L / (2*math.pi)) * np.stack([
        math.sin(phi)*np.cos(z),
        -math.cos(phi)*np.cos(z),
        np.sin(z)
    ], axis=1)
    Ap = np.stack([
        -math.sin(phi)*np.sin(z),
        math.cos(phi)*np.sin(z),
        np.cos(z)
    ], axis=1)
    s = math.sqrt(alpha*(1.0 - alpha))
    B = (L / (2*math.pi)) * np.stack([
        2*s*np.cos(z),
        -(1-alpha)*np.cos(z) - (alpha/3.0)*np.cos(3*z),
        (1-alpha)*np.sin(z) + (alpha/3.0)*np.sin(3*z)
    ], axis=1)
    Bp = np.stack([
        -2*s*np.sin(z),
        (1-alpha)*np.sin(z) + alpha*np.sin(3*z),
        (1-alpha)*np.cos(z) + alpha*np.cos(3*z)
    ], axis=1)
    return z, A, Ap, B, Bp

def hVV_at_point(X_t, X_3, V, M=256):
    _, _, _, Bg, Bpg = kt1_AB(0.5, 0.0, L=1.0, M=M)
    du = 1.0 / M
    u_vals = (np.arange(M) + 0.5) / M
    v_grid = np.linspace(-2.5, 0.5, 6*M + 1)
    zv = 2*math.pi * v_grid
    Av = (1/(2*math.pi)) * np.stack([np.zeros_like(zv), -np.cos(zv), np.sin(zv)], 1)
    tot = 0.0
    for j in range(M):
        u = u_vals[j]
        dt = X_t - 0.5 * (u + v_grid)
        dx = X_3 - 0.5 * (Av + Bg[j])
        l2 = -dt**2 + np.sum(dx**2, axis=1)
        mask = (dt[:-1] > 0) & (l2[:-1] * l2[1:] <= 0)
        for idx in np.where(mask)[0]:
            f0, f1 = l2[idx], l2[idx+1]
            # Bisection refinement (10 iterations) for high accuracy
            vlo, vhi = v_grid[idx], v_grid[idx+1]
            for _ in range(10):
                vm = 0.5*(vlo + vhi)
                zvm = 2*math.pi*vm
                Am = (1/(2*math.pi))*np.array([0.0, -math.cos(zvm), math.sin(zvm)])
                dtm = X_t - 0.5*(u + vm)
                dxm = X_3 - 0.5*(Am + Bg[j])
                fm = -dtm*dtm + np.dot(dxm, dxm)
                if (fm <= 0) == (f0 <= 0):
                    vlo, f0 = vm, fm
                else:
                    vhi, f1 = vm, fm
            v_r = 0.5*(vlo + vhi)
            zvr = 2*math.pi * v_r
            dt_r = X_t - 0.5 * (u + v_r)
            Ar = (1/(2*math.pi)) * np.array([0.0, -math.cos(zvr), math.sin(zvr)])
            Apr3 = np.array([0.0, math.sin(zvr), math.cos(zvr)])
            Bpr3 = Bpg[j]
            dx_r = X_3 - 0.5 * (Ar + Bg[j])
            dl2dv = abs(dt_r - np.dot(dx_r, Apr3))
            if dl2dv < 1e-10: continue
            VA = -V[0] + np.dot(V[1:], Apr3)
            VB = -V[0] + np.dot(V[1:], Bpr3)
            tot += 2.0 * du * (2.0 * VA * VB) / dl2dv
    return tot

def dP_dOmega_flatcone(z, A, Ap, B, Bp, n_hat, eps, ns):
    # Pure coordinate-time rescaling t_tilde = (1+eps)*t; |v_tilde| = 1/(1+eps).
    # Note: omega_n = 4pi n / L_tilde = 4pi n / ((1+eps)*L), so phase is n*(z - n_hat.A * 2pi/L / (1+eps)).
    # Also test without rescaling omega_n (using fixed unperturbed L): phase = n*((1+eps)*z - n_hat.A * 2pi/L).
    # Both give the SAME Airy cutoff because (1+eps)*z - n_hat.A ~ eps*z + (z - n_hat.A)!
    factor = 1.0 / (1.0 + eps)
    pA = z - factor * (A @ n_hat) * (2*math.pi)
    pB = z - factor * (B @ n_hat) * (2*math.pi)
    e1 = np.array([1.0, 0.0, 0.0]); e2 = np.array([0.0, 1.0, 0.0])
    Ap1, Ap2 = Ap @ e1, Ap @ e2
    Bp1, Bp2 = Bp @ e1, Bp @ e2
    M = len(z)
    out = np.zeros(len(ns))
    for k, n in enumerate(ns):
        phA = np.exp(1j * n * pA)
        phB = np.exp(1j * n * pB)
        Ix, Iy = np.dot(Ap1, phA)/M, np.dot(Ap2, phA)/M
        Jx, Jy = np.dot(Bp1, phB)/M, np.dot(Bp2, phB)/M
        out[k] = n*n * ((abs(Ix)**2+abs(Iy)**2)*(abs(Jx)**2+abs(Jy)**2) + 4.0*(Ix*np.conj(Iy)).imag*(Jx*np.conj(Jy)).imag)
    return out

def airy_analytic_ratio(eps, ns):
    # For KT1: |A''(0)| = 2pi/L, |B''(0)| = sqrt(5)*2pi/L.
    # Phase of I_pm: n * (z - (1/(1+eps)) sin(z)) ~ n * (eps/(1+eps) * z + (z^3)/6) for A,
    # and for B: z - (1/(1+eps)) * (0.5 sin(z) + (0.5/3) sin(3z)) ~ eps/(1+eps) * z + (0.5/6 + 0.5*27/18) z^3 = eps/(1+eps)*z + (5/6) z^3.
    # Check: d/dz (0.5 sin z + (1/6) sin 3z) = 0.5 cos z + 0.5 cos 3z = 1 - 0.5*z^2/2 - 0.5*9*z^2/2 = 1 - 2.5 z^2 -> int = z - (5/6) z^3! YES!
    # Integral int dz z exp(i n (d*z + c*z^3)) = 2pi i / (3c n)^(2/3) * Ai'( d * n^(2/3) / (3c)^(1/3) ).
    # Normalize by Ai'(0).
    d = eps / (1.0 + eps)
    cA, cB = 1.0/6.0, 5.0/6.0
    _, aip0, _, _ = airy(0.0)
    zA = d * ns**(2.0/3.0) / (3.0 * cA)**(1.0/3.0)
    zB = d * ns**(2.0/3.0) / (3.0 * cB)**(1.0/3.0)
    _, aipA, _, _ = airy(zA)
    _, aipB, _, _ = airy(zB)
    return (aipA / aip0)**2 * (aipB / aip0)**2

def fit_nc(ns, ratio, rmin=1e-5, rmax=0.1):
    # Fit log(ratio) = a - n / n_c on [rmin, rmax]
    m = (ratio >= rmin) & (ratio <= rmax)
    if np.sum(m) < 3:
        return float('nan'), float('nan')
    slope, intercept = np.polyfit(ns[m], np.log(ratio[m]), 1)
    return -1.0 / slope, intercept

res = {}
# 1. Convergence of -0.5 * h_VV / (G mu) at x_off = 0.005 L and 0.002 L, plus along cusp curve t/T in [-0.02, 0.02]
X_cusp = 0.5 * np.array([1.0/(2*math.pi), -(1.0 + 0.5 + 0.5/3)/(2*math.pi), 0.0])
V_cusp = np.array([1.0, 0.0, 0.0, 1.0])
print("=== 1. Metric-shift convergence (-0.5 * h_VV / Gmu) ===")
hvv_conv = []
for M in [128, 256, 512]:
    vals = {
        "M": M,
        "x0.005": -0.5 * hVV_at_point(0.0, X_cusp + np.array([0.005, 0, 0]), V_cusp, M=M),
        "x0.002": -0.5 * hVV_at_point(0.0, X_cusp + np.array([0.002, 0, 0]), V_cusp, M=M),
        "x0.001": -0.5 * hVV_at_point(0.0, X_cusp + np.array([0.001, 0, 0]), V_cusp, M=M),
    }
    hvv_conv.append(vals)
    print(f"  M={M:3d}: x=0.005 -> {vals['x0.005']:.5f}, x=0.002 -> {vals['x0.002']:.5f}, x=0.001 -> {vals['x0.001']:.5f}")
res["hvv_convergence"] = hvv_conv

# Also along cusp at M=256 for t/T = -0.02, -0.01, 0 (+offset), +0.01, +0.02
along = []
for tT in [-0.02, -0.01, 0.01, 0.02]:
    tl = 0.5 * tT
    zv = 2*math.pi * tl
    A_t = (1/(2*math.pi))*np.array([0.0, -math.cos(zv), math.sin(zv)])
    B_t = (1/(2*math.pi))*np.array([math.cos(zv), -0.5*math.cos(zv)-(0.5/3)*math.cos(3*zv), 0.5*math.sin(zv)+(0.5/3)*math.sin(3*zv)])
    Ap_t = np.array([0.0, math.sin(zv), math.cos(zv)])
    Bp_t = np.array([-math.sin(zv), 0.5*math.sin(zv)+0.5*math.sin(3*zv), 0.5*math.cos(zv)+0.5*math.cos(3*zv)])
    v_mid = 0.5*(Ap_t + Bp_t)
    V_t = np.array([1.0, *v_mid])
    val = -0.5 * hVV_at_point(tl, 0.5*(A_t + B_t), V_t, M=256)
    unpert_delta = np.linalg.norm(v_mid) - 1.0
    along.append({"t_over_T": tT, "unpert_delta": unpert_delta, "metric_shift_per_Gmu": val})
    print(f"  t/T={tT:+.3f}: unpert_delta={unpert_delta:.3e}, -0.5*hVV/Gmu={val:.4f}")
res["hvv_along_cusp"] = along

# 2. Check convergence in M of spectrum and exact n_c scaling!
print("\n=== 2. Flat-cone spectrum convergence & n_c(Gmu) scaling ===")
# Note: max mode n=100000 needs M >> 2*100000? Actually phase pA wraps smoothly, aliased only when d(n*pA)/dz ~ pi*M/pi = M!
# Max dpA/dz = 2, so Nyquist requires M > 2*n_max = 200000 (use M = 300000 and 500000 to verify convergence!).
ns = np.unique(np.round(np.geomspace(10, 100000, 60)).astype(int))
n_hat = np.array([0.0, 0.0, 1.0])
c_hvv = abs(hvv_conv[-1]["x0.001"]) # ~5.75
print(f"Using c_hvv = {c_hvv:.4f} (from -0.5*h_VV/(G*mu) at x=0.001L, M=512)")

for M in [250000, 400000]:
    z, A, Ap, B, Bp = kt1_AB(0.5, 0.0, L=1.0, M=M)
    dP0 = dP_dOmega_flatcone(z, A, Ap, B, Bp, n_hat, 0.0, ns)
    dP1 = dP_dOmega_flatcone(z, A, Ap, B, Bp, n_hat, c_hvv * 1e-4, ns)
    dP5 = dP_dOmega_flatcone(z, A, Ap, B, Bp, n_hat, c_hvv * 5e-4, ns)
    print(f"  M={M}: dP0[-1]*n^(2/3)={dP0[-1]*ns[-1]**(2/3):.6f}, r(1e-4,n=1e5)={dP1[-1]/dP0[-1]:.6e}, r(5e-4,n=3e4)={np.interp(3e4,ns,dP5/dP0):.6e}")

z, A, Ap, B, Bp = kt1_AB(0.5, 0.0, L=1.0, M=400000)
dP0 = dP_dOmega_flatcone(z, A, Ap, B, Bp, n_hat, 0.0, ns)
gmus = [1e-4, 2e-4, 3e-4, 4e-4, 5e-4]
nc_num, nc_airy = [], []
spec_table = []
for gmu in gmus:
    eps = c_hvv * gmu
    dP = dP_dOmega_flatcone(z, A, Ap, B, Bp, n_hat, eps, ns)
    r_num = dP / dP0
    r_air = airy_analytic_ratio(eps, ns)
    n1, _ = fit_nc(ns, r_num, 1e-4, 0.1)
    n2, _ = fit_nc(ns, r_air, 1e-4, 0.1)
    max_airy_err = np.max(np.abs(np.log(r_num[r_num > 1e-5]) - np.log(r_air[r_num > 1e-5])))
    nc_num.append(n1); nc_airy.append(n2)
    row = {"Gmu": gmu, "eps": eps, "nc_num": float(n1), "nc_airy": float(n2), "max_log_err_num_vs_airy": float(max_airy_err),
           "r_at_1e4": float(np.interp(1e4, ns, r_num)), "r_at_3e4": float(np.interp(3e4, ns, r_num)), "r_at_1e5": float(r_num[-1])}
    spec_table.append(row)
    print(f"  Gmu={gmu:.0e}: eps={eps:.4e} nc_num={n1:8.1f} nc_airy={n2:8.1f} max|dlog r|={max_airy_err:.3f} r(1e4)={row['r_at_1e4']:.3e} r(1e5)={row['r_at_1e5']:.3e}")

slope_fit, int_fit = np.polyfit(np.log(gmus), np.log(nc_num), 1)
print(f"Power-law fit: n_c = {math.exp(int_fit):.4f} * (Gmu)^({slope_fit:.4f})  (expected exponent: -1.5000)")
res["spectrum_table"] = spec_table
res["nc_fit"] = {"prefactor": float(math.exp(int_fit)), "exponent": float(slope_fit)}
res["c_hvv"] = float(c_hvv)
with open(".tmp/PC-002468/check_2608_results.json", "w") as f:
    json.dump(res, f, indent=2)
print("Saved .tmp/PC-002468/check_2608_results.json")

"""Fast multigrid 2D axisymmetric (rho, w) solver for charge-m (m=1, 2) isolated monopoles in R^3."""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.interpolate import RegularGridInterpolator


def make_grid(R_max, N, r_core=3.5, frac=0.55):
    def f(c): return np.sinh(c * frac) / np.sinh(c) - r_core / R_max
    c = brentq(f, 1e-4, 20.0)
    return R_max * np.sinh(c * np.linspace(0.0, 1.0, N)) / np.sinh(c)


def prolong(rho_c, w_c, fields_c, rho_f, w_f):
    Rf, Wf = np.meshgrid(rho_f, w_f, indexing='ij')
    pts = np.stack([np.clip(Rf, rho_c[0], rho_c[-1]), np.clip(Wf, w_c[0], w_c[-1])], axis=-1)
    out = []
    for arr in fields_c:
        itp = RegularGridInterpolator((rho_c, w_c), arr, method='linear', bounds_error=False, fill_value=None)
        out.append(itp(pts))
    return tuple(out)


def solve_r3_cyl(m, beta, R_max=30.0, Nr=110, Nw=110, maxiter=4000, gtol=1e-5, init_state=None):
    rho = make_grid(R_max, Nr, r_core=3.5, frac=0.55)
    w   = make_grid(R_max, Nw, r_core=3.5, frac=0.55)
    dr = np.diff(rho)[:, None]
    dw = np.diff(w)[None, :]
    rc = 0.5 * (rho[:-1] + rho[1:])[:, None]
    dr_t = np.zeros((Nr, 1)); dr_t[0,0]=0.5*dr[0,0]; dr_t[1:-1,0]=0.5*(dr[:-1,0]+dr[1:,0]); dr_t[-1,0]=0.5*dr[-1,0]
    dw_t = np.zeros((1, Nw)); dw_t[0,0]=0.5*dw[0,0]; dw_t[0,1:-1]=0.5*(dw[0,:-1]+dw[0,1:]); dw_t[0,-1]=0.5*dw[0,-1]

    if init_state is not None:
        rho_c, w_c, fields_c = init_state
        p1, p2, a1, a2, Aw, Ar = prolong(rho_c, w_c, fields_c, rho, w)
    else:
        R, W = np.meshgrid(rho, w, indexing='ij')
        r = np.sqrt(R**2 + W**2 + 1e-30)
        xs = np.maximum(r, 1e-4)
        H = np.where(r < 1e-4, r / 3.0, 1.0 / np.tanh(xs) - 1.0 / xs)
        if beta > 1.5: H = np.tanh(0.55 * beta * r)
        K = np.where(r < 1e-4, 1.0 - r**2 / 6.0, xs / np.sinh(np.minimum(xs, 50.0)))
        th = np.arctan2(R, W)
        if m == 1:
            p1 = H * np.cos(th); p2 = H * np.sin(th)
            a1 = np.cos(th)**2 + K * np.sin(th)**2
            a2 = (1.0 - K) * np.sin(th) * np.cos(th)
            Aw = R * (1.0 - K) / (r**2 + 1e-12); Ar = -W * (1.0 - K) / (r**2 + 1e-12)
        else:
            th2 = np.arctan2(R**2, W * np.sqrt(R**2 + 0.5))
            p1 = H * np.cos(th2); p2 = H * np.sin(th2)
            K2 = xs / np.sinh(np.minimum(xs / 1.4, 50.0))
            a1 = m * (np.cos(th2)**2 + K2 * np.sin(th2)**2)
            a2 = m * (1.0 - K2) * np.sin(th2) * np.cos(th2)
            Aw = -(1.0 - K2) * np.gradient(th2, w, axis=1)
            Ar = -(1.0 - K2) * np.gradient(th2, rho, axis=0)

    rho_n = rho[:, None]
    W_r = 2.0 * np.pi * rc * dr * dw_t; W_ar = W_r / (rc**2)
    W_w = 2.0 * np.pi * rho_n * dr_t * dw
    W_aw = np.where(rho_n > 0, W_w / np.maximum(rho_n**2, 1e-30), 0.0)
    W_pl = 2.0 * np.pi * rc * dr * dw
    W_n = 2.0 * np.pi * rho_n * dr_t * dw_t
    W_c = np.where(rho_n > 0, W_n / np.maximum(rho_n**2, 1e-30), 0.0)
    th_rm = np.arctan2(R_max, w); th_wm = np.arctan2(rho, R_max)

    def apply_bc(p1, p2, a1, a2, Aw, Ar):
        p2[0, :] = 0.0; p1[0, :] = p1[1, :]
        a1[0, :] = float(m); a2[0, :] = 0.0; Aw[0, :] = 0.0; Ar[0, :] = 0.0
        p1[:, 0] = 0.0; p2[:, 0] = p2[:, 1]
        a1[:, 0] = a1[:, 1]; a2[:, 0] = 0.0; Aw[:, 0] = Aw[:, 1]; Ar[:, 0] = 0.0
        p1[0, 0] = 0.0; p2[0, 0] = 0.0; a1[0, 0] = float(m); a2[0, 0] = 0.0; Aw[0, 0] = 0.0; Ar[0, 0] = 0.0
        p1[-1, :] = np.cos(th_rm); p2[-1, :] = np.sin(th_rm)
        a1[-1, :] = m * np.cos(th_rm)**2; a2[-1, :] = m * np.sin(th_rm) * np.cos(th_rm)
        Aw[-1, :] = R_max / (R_max**2 + w**2); Ar[-1, :] = -w / (R_max**2 + w**2)
        p1[:, -1] = np.cos(th_wm); p2[:, -1] = np.sin(th_wm)
        a1[:, -1] = m * np.cos(th_wm)**2; a2[:, -1] = m * np.sin(th_wm) * np.cos(th_wm)
        Aw[:, -1] = rho / (rho**2 + R_max**2); Ar[:, -1] = -R_max / (rho**2 + R_max**2)

    def energy_and_grad(p1, p2, a1, a2, Aw, Ar):
        tr = -Ar[:-1, :] * dr; ct, st = np.cos(tr), np.sin(tr)
        rp1 = p1[:-1, :]*ct - p2[:-1, :]*st; rp2 = p1[:-1, :]*st + p2[:-1, :]*ct
        dp1r = (p1[1:, :] - rp1) / dr; dp2r = (p2[1:, :] - rp2) / dr
        ra1 = a1[:-1, :]*ct - a2[:-1, :]*st; ra2 = a1[:-1, :]*st + a2[:-1, :]*ct
        da1r = (a1[1:, :] - ra1) / dr; da2r = (a2[1:, :] - ra2) / dr
        tw = -Aw[:, :-1] * dw; cw, sw = np.cos(tw), np.sin(tw)
        wp1 = p1[:, :-1]*cw - p2[:, :-1]*sw; wp2 = p1[:, :-1]*sw + p2[:, :-1]*cw
        dp1w = (p1[:, 1:] - wp1) / dw; dp2w = (p2[:, 1:] - wp2) / dw
        wa1 = a1[:, :-1]*cw - a2[:, :-1]*sw; wa2 = a1[:, :-1]*sw + a2[:, :-1]*cw
        da1w = (a1[:, 1:] - wa1) / dw; da2w = (a2[:, 1:] - wa2) / dw
        Fwr = (Ar[:-1, 1:] - Ar[:-1, :-1]) / dw - (Aw[1:, :-1] - Aw[:-1, :-1]) / dr
        cr = a1 * p2 - a2 * p1; p2m1 = p1**2 + p2**2 - 1.0
        E = (np.sum(W_r * (dp1r**2 + dp2r**2)) + np.sum(W_ar * (da1r**2 + da2r**2))
             + np.sum(W_w * (dp1w**2 + dp2w**2)) + np.sum(W_aw * (da1w**2 + da2w**2))
             + np.sum(W_pl * Fwr**2) + np.sum(W_c * cr**2) + np.sum(W_n * (0.25 * beta**2) * p2m1**2))
        gp1 = np.zeros_like(p1); gp2 = np.zeros_like(p2); ga1 = np.zeros_like(a1); ga2 = np.zeros_like(a2)
        gAw = np.zeros_like(Aw); gAr = np.zeros_like(Ar)
        c = 2.0 * W_r / dr; gp1[1:, :] += c*dp1r; gp2[1:, :] += c*dp2r
        gp1[:-1, :] -= c*(dp1r*ct + dp2r*st); gp2[:-1, :] -= c*(-dp1r*st + dp2r*ct)
        gAr[:-1, :] += 2.0*W_r*(-dp1r*rp2 + dp2r*rp1)
        c = 2.0 * W_ar / dr; ga1[1:, :] += c*da1r; ga2[1:, :] += c*da2r
        ga1[:-1, :] -= c*(da1r*ct + da2r*st); ga2[:-1, :] -= c*(-da1r*st + da2r*ct)
        gAr[:-1, :] += 2.0*W_ar*(-da1r*ra2 + da2r*ra1)
        c = 2.0 * W_w / dw; gp1[:, 1:] += c*dp1w; gp2[:, 1:] += c*dp2w
        gp1[:, :-1] -= c*(dp1w*cw + dp2w*sw); gp2[:, :-1] -= c*(-dp1w*sw + dp2w*cw)
        gAw[:, :-1] += 2.0*W_w*(-dp1w*wp2 + dp2w*wp1)
        c = 2.0 * W_aw / dw; ga1[:, 1:] += c*da1w; ga2[:, 1:] += c*da2w
        ga1[:, :-1] -= c*(da1w*cw + da2w*sw); ga2[:, :-1] -= c*(-da1w*sw + da2w*cw)
        gAw[:, :-1] += 2.0*W_aw*(-da1w*wa2 + da2w*wa1)
        cf = 2.0 * W_pl * Fwr
        gAr[:-1, 1:] += cf/dw; gAr[:-1, :-1] -= cf/dw; gAw[1:, :-1] -= cf/dr; gAw[:-1, :-1] += cf/dr
        cc = 2.0 * W_c * cr; gp2 += cc*a1; gp1 -= cc*a2; ga1 += cc*p2; ga2 -= cc*p1
        cv = W_n * (beta**2) * p2m1; gp1 += cv*p1; gp2 += cv*p2
        return E, (gp1, gp2, ga1, ga2, gAw, gAr)

    shape = (Nr, Nw); n_sz = Nr * Nw
    def pack(vs): return np.concatenate([v.ravel() for v in vs])
    def unpack(x): return tuple(x[k*n_sz:(k+1)*n_sz].reshape(shape) for k in range(6))

    def obj(x):
        vs = list(unpack(x)); apply_bc(*vs)
        E, gs = energy_and_grad(*vs)
        gp1, gp2, ga1, ga2, gAw, gAr = [g.copy() for g in gs]
        gp1[1, :] += gp1[0, :]; gp1[0, :] = 0.0; gp2[0, :] = 0.0
        ga1[0, :] = 0.0; ga2[0, :] = 0.0; gAw[0, :] = 0.0; gAr[0, :] = 0.0
        gp2[:, 1] += gp2[:, 0]; gp2[:, 0] = 0.0; gp1[:, 0] = 0.0
        ga1[:, 1] += ga1[:, 0]; ga1[:, 0] = 0.0; ga2[:, 0] = 0.0
        gAw[:, 1] += gAw[:, 0]; gAw[:, 0] = 0.0; gAr[:, 0] = 0.0
        for g in (gp1, gp2, ga1, ga2, gAw, gAr): g[-1, :] = 0.0; g[:, -1] = 0.0
        return E, pack((gp1, gp2, ga1, ga2, gAw, gAr))

    apply_bc(p1, p2, a1, a2, Aw, Ar)
    res = minimize(obj, pack((p1, p2, a1, a2, Aw, Ar)), method='L-BFGS-B', jac=True,
                   options={'maxiter': maxiter, 'ftol': 1e-13, 'gtol': gtol, 'maxcor': 20})
    fields = list(unpack(res.x)); apply_bc(*fields)
    ts = np.linspace(0.0, 0.5 * np.pi, 4000)
    r_b = R_max / np.maximum(np.sin(ts), np.cos(ts))
    E_tail = ((4.0 * np.pi) if beta == 0.0 else (2.0 * np.pi)) * (m**2) * np.trapezoid(np.sin(ts)/r_b, ts)
    return float((res.fun + E_tail)/(4.0*np.pi)), int(res.nit), float(np.max(np.abs(res.jac))), (rho, w, tuple(fields))


def solve_mg(m, beta, R_max=30.0, levels=(40, 75, 110), mis=(1500, 2500, 4000)):
    st = None
    for N, mi in zip(levels, mis):
        B, nit, ginf, st = solve_r3_cyl(m, beta, R_max=R_max, Nr=N, Nw=N, maxiter=mi, gtol=1e-5, init_state=st)
    return B, nit, ginf


if __name__ == "__main__":
    DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    with open(os.path.join(DATA, "b_curves.json")) as f:
        bc = json.load(f)
    b1_map = {r["beta"]: r["B1"] for r in bc["b1"]}

    print("=== Fast Multigrid 2D Cylindrical R^3 Cross-check (m=1 vs 1D ODE) ===")
    m1_rows = []
    for b in [0.0, 0.5, 1.0]:
        b1c, nit, ginf = solve_mg(1, b, R_max=30.0)
        diff = b1c - b1_map[b]
        m1_rows.append({"beta": float(b), "B1_2d": b1c, "B1_1d": b1_map[b], "diff": float(diff), "nit": nit, "grad_inf": ginf})
        print(f"  m=1 beta={b:3.1f}: 2D_mg={b1c:.6f} vs 1D={b1_map[b]:.6f} (diff={diff:+.6f}, nit={nit}, g={ginf:.1e})")
        sys.stdout.flush()

    print("\n=== Fast Multigrid Charge-2 Monopole B_2(beta) on R^3 ===")
    rows = []
    for b in [0.0, 0.25, 0.5, 1.0, 2.0, 4.0]:
        Rmax = 35.0 if b == 0.0 else 30.0
        b2c, nit, ginf = solve_mg(2, b, R_max=Rmax, levels=(40, 75, 115), mis=(1800, 2800, 4500))
        b1 = b1_map[b]
        ratio = b2c / (2.0 * b1)
        bar = 4.0 * np.pi * (0.5 * b2c - b1)
        rows.append({"beta": float(b), "B2": b2c, "B1": b1, "B2_over_2B1": float(ratio),
                     "barrier_tilde_mu": float(bar), "R_max": Rmax, "N": 115, "nit": nit, "grad_inf": ginf})
        print(f"  m=2 beta={b:4.2f} (R={Rmax:.0f}): B2={b2c:.6f}  B2/(2B1)={ratio:.6f}  Delta_mu_bar={bar:+.6f} (nit={nit}, g={ginf:.1e})")
        sys.stdout.flush()

    print("\n=== B_2 Convergence Check (beta=1.0, multigrid) ===")
    conv = []
    for (Rmax, N) in [(20.0, 70), (30.0, 100), (30.0, 140), (40.0, 140)]:
        lv = (40, N) if N <= 100 else (40, 80, N)
        mi = (1500, 3500) if N <= 100 else (1500, 2500, 4500)
        b2c, nit, ginf = solve_mg(2, 1.0, R_max=Rmax, levels=lv, mis=mi)
        conv.append({"R_max": Rmax, "N": N, "B2": b2c, "nit": nit, "grad_inf": ginf})
        print(f"  R_max={Rmax:4.1f}, N={N:3d}: B2={b2c:.6f} (nit={nit}, g={ginf:.1e})")
        sys.stdout.flush()

    bc["m1_2d_crosscheck"] = m1_rows
    bc["b2"] = rows
    bc["b2_conv"] = conv
    with open(os.path.join(DATA, "b_curves.json"), "w") as f:
        json.dump(bc, f, indent=2)
    print("B2 DONE")

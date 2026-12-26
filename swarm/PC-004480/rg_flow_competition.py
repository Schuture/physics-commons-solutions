"""RG flow competition in 6 < D < 8 (especially D = 7):
  1. 1-loop Bray-Roberts (1980) / Moore-Read (2018) ray scan and roots U, Z at D=7.
     Z in the output names the BR saddle, distinct from the T=0 fixed point.
  2. Truncated 2-loop minimal-subtraction RG (Charbonneau et al. 2019, arXiv:1808.02767 Eqs. 1-2,
     incl. all O(g^5) terms) at D = 6.005, 6.02, 6.05, 6.5, 7.0, 7.5 and angular scan.
  3. Illustrative bare r(0)_M using the leading Moore-Read criterion near six.
  4. Heuristic M-layer scale comparison T_cross(D, M) ~ M^{-theta/(8-D)}.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
    python3 rg_flow_competition.py [--outdir DIR]
"""
import argparse
import json
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root
from scipy.special import gamma


def br1_rhs(w1, w2, eps6=1.0):
    eta = (4.0*w1**2 - 16.0*w1*w2 + 11.0*w2**2) / 3.0
    dw1 = 0.5*(-eps6 - 3.0*eta)*w1 + 14.0*w1**3 - 36.0*w1**2*w2 + 18.0*w1*w2**2 + w2**3
    dw2 = 0.5*(-eps6 - 3.0*eta)*w2 + 24.0*w1**2*w2 - 60.0*w1*w2**2 + 34.0*w2**3
    return np.array([dw1, dw2])


def cy2_rhs(g1, g2, d=7.0, two_loop=True):
    """IR flow dg/dl = -beta(g) from arXiv:1808.02767 Eqs. (1)-(2) verbatim."""
    b1 = 0.5*(d - 6.0)*g1 - (57.0/16.0)*g1**3 + (13.0/2.0)*g1**2*g2 - (11.0/4.0)*g1*g2**2
    b2 = 0.5*(d - 6.0)*g2 - (1.0/8.0)*g1**3 - (25.0/16.0)*g1**2*g2 + (7.0/2.0)*g1*g2**2 - (3.0/2.0)*g2**3
    if two_loop:
        b1 += (-(42293.0/2304.0)*g1**5 + (35639.0/576.0)*g1**4*g2
               - (22265.0/288.0)*g1**3*g2**2 + (11987.0/288.0)*g1**2*g2**3
               - (1139.0/144.0)*g1*g2**4)
        b2 += (-(571.0/768.0)*g1**5 - (11153.0/2304.0)*g1**4*g2
               + (25615.0/1152.0)*g1**3*g2**2 - (35879.0/1152.0)*g1**2*g2**3
               + (5099.0/288.0)*g1*g2**4 - (1931.0/576.0)*g2**5)
    return np.array([-b1, -b2])


def flows_to_G(rhs, x0, tol=1e-4, blow=2.5, lmax=80.0):
    """Finite-time classifier only (see Section 4.2)."""
    def safe_rhs(t, y):
        if not np.all(np.isfinite(y)) or np.hypot(y[0], y[1]) > 10.0:
            return np.array([0.0, 0.0])
        return rhs(y[0], y[1])
    def hit_G(t, y): return np.hypot(y[0], y[1]) - tol
    hit_G.terminal = True; hit_G.direction = -1
    def hit_inf(t, y): return np.hypot(y[0], y[1]) - blow
    hit_inf.terminal = True; hit_inf.direction = 1
    sol = solve_ivp(safe_rhs, (0.0, lmax), x0, events=[hit_G, hit_inf], rtol=1e-6, atol=1e-8, method="RK45")
    if not sol.success:
        raise RuntimeError(sol.message)
    if sol.t_events[0].size > 0:
        return True
    if sol.t_events[1].size > 0:
        return False
    return np.hypot(sol.y[0, -1], sol.y[1, -1]) < 0.5 * np.hypot(x0[0], x0[1])


def radial_boundary(rhs, angles, r_lo=1e-3, r_hi=2.0, n_bis=22, lmax=80.0):
    """Bisect a single crossing when bracketed. An inward outer test gives no bound."""
    out = []
    for th in angles:
        d = np.array([np.cos(th), np.sin(th)])
        if flows_to_G(rhs, r_hi*d, lmax=lmax):
            out.append({"theta": float(th), "r": None, "inward_at_cap": True})
            continue
        a, b = r_lo, r_hi
        if not flows_to_G(rhs, a*d, lmax=lmax):
            out.append({"theta": float(th), "r": 0.0, "inward_at_cap": False})
            continue
        for _ in range(n_bis):
            m = 0.5*(a + b)
            if flows_to_G(rhs, m*d, lmax=lmax):
                a = m
            else:
                b = m
        r = 0.5*(a + b)
        out.append({"theta": float(th), "r": float(r), "w1": float(r*d[0]), "w2": float(r*d[1]), "inward_at_cap": False})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.dirname(os.path.abspath(__file__)))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    K7 = 2.0 / (gamma(3.5) * (4.0*np.pi)**3.5)
    K7_lat = K7 * (14.0**3.5)
    u_sol = root(lambda v: br1_rhs(v[0], v[1], 1.0), [1.0/np.sqrt(24.0), 0.0], tol=1e-13).x
    z_sol = root(lambda v: br1_rhs(v[0], v[1], 1.0), [0.01, 0.14], tol=1e-13).x
    h = 1e-7
    Jz = np.column_stack([(br1_rhs(z_sol[0]+h, z_sol[1], 1.0) - br1_rhs(z_sol[0]-h, z_sol[1], 1.0))/(2*h),
                          (br1_rhs(z_sol[0], z_sol[1]+h, 1.0) - br1_rhs(z_sol[0], z_sol[1]-h, 1.0))/(2*h)])
    z_eigs = sorted([float(np.real(e)) for e in np.linalg.eigvals(Jz)])
    print(f"K7={K7:.4e}, K7*(2D)^(D/2)={K7_lat:.5f}")
    print(f"1-loop BR (D=7): U={u_sol.round(6).tolist()}, Z={z_sol.round(6).tolist()}, Z IR eigs={[round(e, 5) for e in z_eigs]}")

    rays_br = [0.0, 0.1, 0.25, float(np.arctan(0.5)), 0.75, 1.0, float(np.pi/2), 2.0, 2.5, float(np.pi)]
    b_br = radial_boundary(lambda x, y: br1_rhs(x, y, 1.0), rays_br, r_lo=1e-3, r_hi=2.0, n_bis=26, lmax=80.0)
    print("1-loop BR D=7 ray scan:", [(round(r["theta"], 3), "cap" if r["inward_at_cap"] else round(r["r"], 5)) for r in b_br])

    cy2_out = {}
    for d in [6.005, 6.02, 6.05, 6.5, 7.0, 7.5]:
        rhs = lambda x, y, dd=d: cy2_rhs(x, y, dd, two_loop=True)
        lmax_d = max(40.0, 14.0/(d - 6.0))
        b = radial_boundary(rhs, [0.0, 0.2, float(np.arctan(0.5)), 0.8, float(np.pi/2), 2.2, float(np.pi)],
                            r_lo=1e-3, r_hi=2.0, n_bis=22, lmax=lmax_d)
        fps = []
        for g0 in [(0.3, 0.0), (0.0, 0.5), (0.03, 0.002), (0.0, 0.04)]:
            sol = root(lambda v: rhs(v[0], v[1]), g0, tol=1e-12)
            if sol.success and np.linalg.norm(sol.fun) < 1e-9 and np.hypot(*sol.x) > 1e-3:
                pt = sol.x
                if pt[0] < -1e-4 or (abs(pt[0]) <= 1e-4 and pt[1] < 0):
                    pt = -pt
                if all(np.linalg.norm(pt - q[0]) > 1e-3 for q in fps):
                    J = np.column_stack([(rhs(pt[0]+h, pt[1]) - rhs(pt[0]-h, pt[1]))/(2*h),
                                         (rhs(pt[0], pt[1]+h) - rhs(pt[0], pt[1]-h))/(2*h)])
                    fps.append((pt, [float(np.real(e)) for e in np.linalg.eigvals(J)]))
        print(f"2-loop CY D={d}: rays={[(round(r['theta'],2),'cap' if r['inward_at_cap'] else round(r['r'],4)) for r in b]}, FPs={[(np.round(p,5).tolist(), [round(e,4) for e in ev]) for p, ev in fps]}")
        cy2_out[str(d)] = {"lmax": lmax_d, "rays": b, "fps": [{"pt": p.tolist(), "eigs": sorted(ev)} for p, ev in fps]}

    wedge = {}
    angs = np.linspace(0.5, 1.3, 17)
    for d in [6.005, 6.02, 6.05]:
        rhs = lambda x, y, dd=d: cy2_rhs(x, y, dd, two_loop=True)
        bw = radial_boundary(rhs, angs, r_lo=1e-3, r_hi=2.0, n_bis=18, lmax=max(40.0, 14.0/(d-6.0)))
        at_cap = [round(float(r["theta"]), 2) for r in bw if r["inward_at_cap"]]
        rmax = max((r["r"] for r in bw if not r["inward_at_cap"]), default=0.0)
        wedge[str(d)] = {"angles_inward_at_cap": at_cap, "max_finite_r": float(rmax)}
        print(f"  Wedge D={d}: inward_at_cap={at_cap}, max_r={rmax:.4f}")

    mcp = []
    c_p = 1.0/24.0; exp_m = 2*c_p / (1 + 2*c_p); w0 = 1.0
    for eps6 in [0.1, 0.2, 0.5, 1.0, 1.5, 1.9]:
        z = brentq(lambda z: w0**2*z/(1 + (2*w0**2/eps6)*(1 - z)) - c_p*eps6, 1e-12, 1.0)
        lM = -np.log(z)/eps6; Delta = 0.5*np.log(1 + (2*w0**2/eps6)*(1 - z))
        r0_M = float(np.exp(-2*lM + (10.0/3.0)*Delta))
        r0_asymp = float(eps6**(-5/3) * exp_m**(2/eps6) * (2*(1 - exp_m))**(5/3))
        mcp.append({"D": 6.0 + eps6, "eps6": eps6, "lM": float(lM), "r0_M": r0_M, "r0_asymp": r0_asymp})

    tcross = []
    for D in [6.5, 7.0, 7.5, 7.9]:
        e = 8.0 - D; th = 2.0 - e/4.0
        tcross.append({"D": D, "eps": e, "theta_1l": th, "exp": -th/e,
                       "values": {str(M): float(M**(-th/e)) for M in [1, 10, 100, 1000]}})

    out_path = os.path.join(args.outdir, "results_rg_flow.json")
    with open(out_path, "w") as f:
        json.dump({"K7": float(K7), "K7_lat": float(K7_lat),
                   "U_D7": u_sol.tolist(), "Z_D7": z_sol.tolist(), "Z_D7_eigs": z_eigs,
                   "br1_D7_rays": b_br, "cy2": cy2_out, "cy2_wedge": wedge,
                   "mcp_1loop": mcp, "mlayer_Tcross": tcross}, f, indent=2, allow_nan=False)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()

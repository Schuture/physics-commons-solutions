#!/usr/bin/env python3
"""
Diagnostics responding to independent verifier-2 review of PC-010110:
1. Non-circular, unclipped modular Hamiltonian K_A test on a finite interval A=[20,31] (L=100)
   on the steep slope of a Gaussian hopping bump (verifies eigenvalue conditioning and compares
   K_nn / K0_nn directly against curved-CFT beta_cft(x~)*v_j / beta_flat(x) without circularity).
2. Logged Schwarzschild decomposition (N_only / O_only / both), early-time wp_y vs ode_y,
   central-difference sinc(k0*a) bias calibration, and weak-field finite-beam & b=10 ratio checks.
"""
import json, os, sys, time
import numpy as np
import scipy.sparse as sp
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_experiments as rx


def diag_unclipped_K_A():
    print("1. Non-circular, unclipped K_A test on A=[20,31] (L=100, steep bump slope)...")
    L = 100
    x = np.arange(L, dtype=float)
    v = 1.0 + 1.5 * np.exp(-((x - L / 2.0) / (L / 8.0)) ** 2)
    # Use bonds v[j] for j=0..L-2
    H = np.zeros((L, L))
    H0 = np.zeros((L, L))
    for j in range(L - 1):
        H[j, j + 1] = H[j + 1, j] = -0.5 * v[j]
        H0[j, j + 1] = H0[j + 1, j] = -0.5
    _, ec = np.linalg.eigh(H)
    _, ec0 = np.linalg.eigh(H0)
    C = ec[:, :L // 2] @ ec[:, :L // 2].T
    C0 = ec0[:, :L // 2] @ ec0[:, :L // 2].T

    # Steep slope interval A = [20, 31] (11 sites, sites 20..30)
    idxA = np.arange(20, 31)
    Csub = C[np.ix_(idxA, idxA)]
    C0sub = C0[np.ix_(idxA, idxA)]
    ev, u = np.linalg.eigh(Csub)
    ev0, u0 = np.linalg.eigh(C0sub)
    # NO clipping — verify eigenvalues strictly inside (0, 1) with wide margin!
    min_margin = float(min(np.min(ev), np.min(1.0 - ev), np.min(ev0), np.min(1.0 - ev0)))
    assert min_margin > 1e-9, f"unexpectedly small margin: {min_margin}"
    K = (u * np.log((1.0 - ev) / ev)) @ u.T
    K0 = (u0 * np.log((1.0 - ev0) / ev0)) @ u0.T

    # Exact curved-CFT entanglement weight on open chain [0, Lt] for interval [a~, b~]:
    # Cardy-Tonni (2016) image mapping w(z) = sin(pi z / Lt) (wait: on strip [0, Lt] with OBC):
    # conformal map from upper-half strip {Re(w) in [0, Lt]} to UHP is zeta = sin(pi w / (2 Lt))? No,
    # for [0, Lt] real interval at t=0, w = x~ + i tau, z = exp(i pi w / Lt) maps strip to UHP!
    # For interval [a, b] in (0, Lt), beta_OBC(x~) = (Lt/pi) * 2 * (cos(a') - cos(x'))*(cos(x') - cos(b')) / (sin(x') * (cos(a') - cos(b')))
    # where x' = pi x~ / Lt. Check a=0: (cos 0 - cos x')(cos x' - cos b') / (sin x'(1 - cos b')).
    # Wait: use exact local CFT conformal map f(x) = tan(pi x~ / (2 Lt))! Then for [a, b] on (0, inf):
    # f(x) maps (0, Lt) -> (0, inf); map to UHP with g(z) = (z^2 - fa^2)/(fb^2 - z^2) -> beta(x~) = 2 / |d_x~ ln g(f(x~))|
    # Check flat open chain: a=20, b=31, L=100!
    xt = np.zeros(L)
    for j in range(L - 1):
        xt[j + 1] = xt[j] + 1.0 / v[j]
    Lt = xt[-1]
    def beta_obc(xs, a_e, b_e, Ltot):
        f = np.tan(0.5 * np.pi * xs / Ltot)
        fp = (0.5 * np.pi / Ltot) / (np.cos(0.5 * np.pi * xs / Ltot) ** 2)
        fa = np.tan(0.5 * np.pi * a_e / Ltot)
        fb = np.tan(0.5 * np.pi * b_e / Ltot)
        # g(x) = (f^2 - fa^2)/(fb^2 - f^2), d/dx ln g = 2 f fp * (1/(f^2-fa^2) + 1/(fb^2-f^2))
        dln_g = 2.0 * f * fp * (1.0 / (f * f - fa * fa) + 1.0 / (fb * fb - f * f))
        return 1.0 / dln_g  # normalized so d(beta)/dx = +1 at x=a_e, -1 at x=b_e!
    # Check slope at endpoints: as f -> fa, dln_g -> 2 fa fp / (2 fa (f-fa)) = fp/(f-fa) = 1/(x-a_e) => beta -> x - a_e! EXACT!
    a_t, b_t = xt[20] - 0.5 / v[19], xt[30] + 0.5 / v[30]
    a_f, b_f = 19.5, 30.5
    rows = []
    for loc in range(len(idxA) - 1):
        j = int(idxA[loc])
        xmt = 0.5 * (xt[j] + xt[j + 1])
        xmf = j + 0.5
        bc = float(beta_obc(xmt, a_t, b_t, Lt) * v[j])
        bf = float(beta_obc(xmf, a_f, b_f, L - 1))
        kn = float(abs(K[loc, loc + 1]))
        k0n = float(abs(K0[loc, loc + 1]))
        rows.append({
            "bond_j": j, "v_j": float(v[j]),
            "K_nn": kn, "K0_nn": k0n,
            "ratio_K_over_K0": kn / k0n,
            "ratio_cft_pred": bc / bf,
            "K_over_pi_beta_cft_v": kn / (2.0 * np.pi * bc),  # near-cut slope should be ~1.0 (since H=-0.5 and 2pi T00)
            "K0_over_pi_beta_flat": k0n / (2.0 * np.pi * bf),
        })
        print(f"  j={j:2d} v={v[j]:.3f}: K={kn:.5f} K0={k0n:.5f} K/K0={kn/k0n:.5f} cft_pred={bc/bf:.5f} | K/(2pi*bc)={kn/(2*np.pi*bc):.4f} K0/(2pi*bf)={k0n/(2*np.pi*bf):.4f}")
    # Also check left-right asymmetry across the interval (bond j=20 vs bond j=29, symmetric w.r.t. endpoints!)
    asym_K = float(abs(K[9, 10]) / abs(K[0, 1]))
    asym_K0 = float(abs(K0[9, 10]) / abs(K0[0, 1]))
    asym_cft = float((beta_obc(0.5*(xt[29]+xt[30]), a_t, b_t, Lt)*v[29]) / (beta_obc(0.5*(xt[20]+xt[21]), a_t, b_t, Lt)*v[20]))
    print(f"  Asymmetry j=29/j=20: K={asym_K:.5f}, K0={asym_K0:.5f}, CFT={asym_cft:.5f} (v[29]/v[20]={v[29]/v[20]:.4f})")
    return {"L": L, "A": [20, 31], "min_eig_margin": min_margin, "rows": rows,
            "asym_j29_over_j20_K": asym_K, "asym_j29_over_j20_K0": asym_K0, "asym_j29_over_j20_cft": asym_cft}


def diag_schwarzschild_and_sinc():
    print("\n2. Schwarzschild decomposition, early-time wp_y, sinc bias, and weak-field checks...")
    rs = 0.16; eps_s = 0.16; box = 10.0; x0 = -3.0; b = 2.0; m0 = 0.5; k0 = 12.0; sig = 0.35; T_end = 6.5; N = 201
    a = box / (N - 1); dt = 0.22 * a
    re = lambda x, y: np.sqrt(x*x + y*y + eps_s*eps_s)
    Nf_s = lambda x, y: (1.0 - rs/(4*re(x,y))) / (1.0 + rs/(4*re(x,y)))
    def gNf_s(x, y):
        r=re(x,y); u=rs/(4*r); c=(-2/(1+u)**2)*(-rs/(4*r*r))/r; return (c*x, c*y)
    Of_s = lambda x, y: (1.0 + rs/(4*re(x,y)))**2
    def gOf_s(x, y):
        r=re(x,y); u=rs/(4*r); c=(2*(1+u))*(-rs/(4*r*r))/r; return (c*x, c*y)
    one = lambda x, y: np.ones_like(x) if isinstance(x, np.ndarray) else 1.0
    z2 = lambda x, y: (0.0, 0.0)

    decomp = {}
    for label, Nf, gNf, Of, gOf in [
        ("both", Nf_s, gNf_s, Of_s, gOf_s),
        ("N_only", Nf_s, gNf_s, one, z2),
        ("O_only", one, z2, Of_s, gOf_s),
    ]:
        wp = rx.evolve_2d_scalar_lensing(N, a, Nf, Of, m0, k0, x0, b, sig, T_end, dt)
        dc, xc, yc = rx.geodesic_2d_ode(Nf, gNf, Of, gOf, m0, k0, x0, b, T_end)
        dl = rx.geodesic_2d_lattice_ode(Nf, gNf, Of, gOf, m0, k0, a, x0, b, T_end)
        # Sinc-corrected momentum angle: dpx divides Px by sinc(k0*a) = sin(k0*a)/(k0*a)
        sinc_f = np.sin(k0 * a) / (k0 * a)
        th_sinc_corr = float(np.arctan(np.tan(wp["dtheta_rad"]) * sinc_f))
        decomp[label] = {
            "dtheta_wp_mom": wp["dtheta_rad"], "dtheta_wp_sinc_corr": th_sinc_corr,
            "dtheta_wp_traj": wp["dtheta_traj_rad"], "dtheta_lat": dl, "dtheta_cont": dc,
            "wp_end": [wp["x_end"], wp["y_end"]], "ode_end": [xc, yc],
        }
        print(f"  decomp {label:6s}: mom={wp['dtheta_rad']:+.5f} sinc_corr={th_sinc_corr:+.5f} traj={wp['dtheta_traj_rad']:+.5f} lat={dl:+.5f} cont={dc:+.5f}")
        if label == "N_only":
            ts = [u[0] for u in wp["traj_sample"]]
            def rhs(t, s):
                x, y, px, py = s; Nv = Nf(x, y); dNx, dNy = gNf(x, y)
                k2 = (4*np.sin(0.5*px*a)**2 + 4*np.sin(0.5*py*a)**2)/(a*a); R = np.sqrt(k2 + m0*m0)
                return [Nv*np.sin(px*a)/(a*R), Nv*np.sin(py*a)/(a*R), -dNx*R, -dNy*R]
            sol = solve_ivp(rhs, (0, T_end), [x0, b, k0, 0.0], t_eval=ts, rtol=1e-11, atol=1e-13)
            early = [{"t": u[0], "wp_x": u[1], "ode_x": float(sol.y[0,i]), "wp_y": u[2], "ode_y": float(sol.y[1,i]),
                      "dy_err": float(u[2] - sol.y[1,i])} for i, u in enumerate(wp["traj_sample"]) if u[0] <= 4.3]
            decomp["N_only_early_traj"] = early
            print(f"    N_only max|dy_err| for t<=4.2: {max(abs(r['dy_err']) for r in early):.4f}")

    # Direct sinc(k0*a) tilt calibration on flat space (theta_true = 0.10000 rad)
    th_true = 0.10
    kx_t, ky_t = k0 * np.cos(th_true), k0 * np.sin(th_true)
    xs = (np.arange(N) - (N - 1) / 2.0) * a
    X, Y = np.meshgrid(xs, xs, indexing='ij')
    psi = np.exp(-0.5 * (X*X + Y*Y) / (sig*sig)) * np.exp(1j * (kx_t * X + ky_t * Y))
    k1 = 2.0 * np.pi * np.fft.fftfreq(N, d=a); KX, KY = np.meshgrid(k1, k1, indexing='ij')
    om_k = np.sqrt((4*np.sin(0.5*KX*a)**2 + 4*np.sin(0.5*KY*a)**2)/(a*a) + m0*m0)
    phi = np.real(psi); pi2d = np.real(np.fft.ifft2(-1j * om_k * np.fft.fft2(psi)))
    dpx = np.zeros_like(phi); dpy = np.zeros_like(phi)
    dpx[1:-1, :] = (phi[2:, :] - phi[:-2, :]) / (2.0 * a)
    dpy[:, 1:-1] = (phi[:, 2:] - phi[:, :-2]) / (2.0 * a)
    th_meas = float(np.arctan2(-np.sum(pi2d * dpy), -np.sum(pi2d * dpx)))
    sinc_cal = {"th_true": th_true, "k0_a": k0 * a, "th_meas_central_diff": th_meas,
                "expected_atan_tan_over_sinc": float(np.arctan(np.tan(th_true) / (np.sin(kx_t*a)/(kx_t*a) / (np.sin(ky_t*a)/(ky_t*a)))))}
    print(f"  sinc calibration (k0*a={k0*a:.2f}): true={th_true:.5f}, meas={th_meas:.5f}, pred={sinc_cal['expected_atan_tan_over_sinc']:.5f}")

    # Weak-field null geodesic ratio ent / full at b = 10.0 (rs = 0.16, asymptotic x0 = -200, T = 400)
    dth_full_b10, _, _ = rx.geodesic_2d_ode(Nf_s, gNf_s, Of_s, gOf_s, 0.0, 1.0, -200.0, 10.0, 400.0)
    dth_ent_b10, _, _ = rx.geodesic_2d_ode(one, z2, Of_s, gOf_s, 0.0, 1.0, -200.0, 10.0, 400.0)
    wf_b10 = {"b": 10.0, "rs": rs, "dtheta_full": dth_full_b10, "dtheta_ent": dth_ent_b10,
              "ratio_ent_over_full": float(dth_ent_b10 / dth_full_b10),
              "analytic_full_2rs_over_b": float(-2.0 * rs / 10.0), "analytic_ent_rs_over_b": float(-rs / 10.0)}
    print(f"  weak-field null b=10: full={dth_full_b10:.6f} (2rs/b={-2*rs/10:.6f}), ent={dth_ent_b10:.6f} (rs/b={-rs/10:.6f}), ratio={dth_ent_b10/dth_full_b10:.5f}")

    # Weak-field wave-packet convergence at fixed sig=0.35, rs=0.04, raising k0 (with sinc correction!)
    rs_w = 0.04
    Nf_w = lambda x, y: (1.0 - rs_w/(4*re(x,y))) / (1.0 + rs_w/(4*re(x,y)))
    def gNf_w(x, y):
        r=re(x,y); u=rs_w/(4*r); c=(-2/(1+u)**2)*(-rs_w/(4*r*r))/r; return (c*x, c*y)
    Of_w = lambda x, y: (1.0 + rs_w/(4*re(x,y)))**2
    def gOf_w(x, y):
        r=re(x,y); u=rs_w/(4*r); c=(2*(1+u))*(-rs_w/(4*r*r))/r; return (c*x, c*y)
    wf_wp = []
    for k0_w, N_w in [(12.0, 201), (18.0, 241), (24.0, 281)]:
        a_w = box / (N_w - 1)
        wp = rx.evolve_2d_scalar_lensing(N_w, a_w, Nf_w, Of_w, m0, k0_w, x0, b, 0.35, T_end, 0.22 * a_w)
        dl = rx.geodesic_2d_lattice_ode(Nf_w, gNf_w, Of_w, gOf_w, m0, k0_w, a_w, x0, b, T_end)
        dc, _, _ = rx.geodesic_2d_ode(Nf_w, gNf_w, Of_w, gOf_w, m0, k0_w, x0, b, T_end)
        sinc_f = np.sin(k0_w * a_w) / (k0_w * a_w)
        th_sc = float(np.arctan(np.tan(wp["dtheta_rad"]) * sinc_f))
        row = {"k0": k0_w, "N": N_w, "k0_a": k0_w * a_w, "wp_raw": wp["dtheta_rad"], "wp_sinc_corr": th_sc,
               "wp_traj": wp["dtheta_traj_rad"], "lat": dl, "cont": dc,
               "rel_err_sinc_corr_vs_lat": float(abs(th_sc - dl) / abs(dl))}
        wf_wp.append(row)
        print(f"  weak rs=0.04 k0={k0_w:4.1f} N={N_w}: raw={wp['dtheta_rad']:+.5f} sinc_corr={th_sc:+.5f} traj={wp['dtheta_traj_rad']:+.5f} lat={dl:+.5f} cont={dc:+.5f} err={row['rel_err_sinc_corr_vs_lat']:.3f}")

    return {"decomp_b2_N201": decomp, "sinc_calibration": sinc_cal, "weak_field_null_b10": wf_b10, "weak_field_wp_rs0p04": wf_wp}


if __name__ == "__main__":
    t0 = time.time()
    out = {"unclipped_K_A": diag_unclipped_K_A(), "schwarzschild_and_sinc": diag_schwarzschild_and_sinc()}
    out["runtime_sec"] = round(time.time() - t0, 2)
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "diagnostics_data.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDIAGNOSTICS DONE in {out['runtime_sec']}s -> {p}")

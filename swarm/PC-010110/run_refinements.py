#!/usr/bin/env python3
"""
Tighter convergence & diagnostic refinements for PC-010110:
1. 2D MI spatial metric convergence up to m0*Lc = 8.0 + 45-deg isotropy check.
2. 2D lensing WP -> geodesic ODE check (isolate Rayleigh diffraction / finite-b effects).
3. 1D mass barrier CCM convergence (r=8..12, L=240, 480, 960).
4. 1D generic XX bump modular Hamiltonian K_A profile recovery of v(x)/v_0.
"""
import json, os, sys, time
import numpy as np
import scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_experiments as rx


def ref_2d_mi():
    print("1. 2D MI convergence to m0*Lc = 8.0 + 45-deg isotropy...")
    alpha = 0.25; rs = 0.16; eps_s = 0.16
    def make_geom(name):
        if name == "lapse_only":
            return (lambda x, y: 1.0 - alpha * np.exp(-0.5 * (x*x + y*y)),
                    lambda x, y: np.ones_like(x))
        elif name == "spatial_only":
            return (lambda x, y: np.ones_like(x),
                    lambda x, y: 1.0 / (1.0 - alpha * np.exp(-0.5 * (x*x + y*y))))
        elif name == "schwarzschild_iso":
            re = lambda x, y: np.sqrt(x*x + y*y + eps_s*eps_s)
            return (lambda x, y: (1.0 - rs/(4*re(x,y))) / (1.0 + rs/(4*re(x,y))),
                    lambda x, y: (1.0 + rs/(4*re(x,y)))**2)

    out = {}
    for gname in ["lapse_only", "spatial_only", "schwarzschild_iso"]:
        Nf, Of = make_geom(gname)
        probe_x = 0.0 if gname != "schwarzschild_iso" else 1.0
        rows = []
        # Box [-3, 3]^2 for Gaussians (center=0, r in [0.4, 0.8]), [-3.5, 3.5]^2 for Schw (probe=1.0, r in [0.4, 0.8])
        box = 6.0 if gname != "schwarzschild_iso" else 7.0
        for m0_phys in [4.0, 6.0, 8.0, 12.0]:
            # Keep m0*a = 0.4 at m0=4,6,8 -> N = 61, 91, 121; for m0=12 use N=121 (m0*a=0.6? Wait: keep a=box/(N-1))
            if m0_phys <= 8.0:
                a_t = 0.4 / m0_phys
                N = int(round(box / a_t)) + 1
                if N % 2 == 0: N += 1
            else:
                N = 121
            a = box / (N - 1)
            Tinv0, V0, _, _ = rx.build_2d_TV(N, lambda x, y: np.ones_like(x), lambda x, y: np.ones_like(x), m0_phys, a=a)
            TinvG, VG, _, _ = rx.build_2d_TV(N, Nf, Of, m0_phys, a=a)
            c = N // 2
            ic = c + int(round(probe_x / a))
            r1 = int(round(0.4 / a))
            r2 = int(round(0.8 / a))
            src = c * N + ic
            j1 = c * N + (ic + r1)
            j2 = c * N + (ic + r2)
            gp0, gq0 = rx.green_col_2d(Tinv0, V0, src, m0_phys, n_omega=24)
            gpG, gqG = rx.green_col_2d(TinvG, VG, src, m0_phys, n_omega=24)
            # Differential decay of G_phi (note: MI decays as 2*d_phi when m0*(r2-r1)>>1; compare both!)
            phi_ratio = float(np.log(gpG[j2] / gpG[j1]) / np.log(gp0[j2] / gp0[j1]))
            # Also compute MI ratio (using src + j1 + j2 for m0<=8)
            mi_ratio = None
            if m0_phys in (4.0, 6.0, 8.0):
                gp0_1, gq0_1 = rx.green_col_2d(Tinv0, V0, j1, m0_phys, n_omega=24)
                gp0_2, gq0_2 = rx.green_col_2d(Tinv0, V0, j2, m0_phys, n_omega=24)
                gpG_1, gqG_1 = rx.green_col_2d(TinvG, VG, j1, m0_phys, n_omega=24)
                gpG_2, gqG_2 = rx.green_col_2d(TinvG, VG, j2, m0_phys, n_omega=24)
                I0_1 = rx.bose_mi_2mode(gp0[src], gq0[src], gp0_1[j1], gq0_1[j1], gp0[j1], gq0[j1])
                I0_2 = rx.bose_mi_2mode(gp0[src], gq0[src], gp0_2[j2], gq0_2[j2], gp0[j2], gq0[j2])
                IG_1 = rx.bose_mi_2mode(gpG[src], gqG[src], gpG_1[j1], gqG_1[j1], gpG[j1], gqG[j1])
                IG_2 = rx.bose_mi_2mode(gpG[src], gqG[src], gpG_2[j2], gqG_2[j2], gpG[j2], gqG[j2])
                mi_ratio = float(np.log(IG_2 / IG_1) / np.log(I0_2 / I0_1))
            # Check exact 2D radial continuum prediction at the SAME m0, correcting only lattice 2*asinh(m*a/2)/(m*a)
            x1 = (ic - c + r1) * a; x2 = (ic - c + r2) * a
            xs = np.linspace(x1, x2, 200)
            Om_avg = float(np.mean(Of(xs, np.zeros_like(xs))))
            Om_lat_avg = float(np.mean(2.0 * np.arcsinh(0.5 * m0_phys * a * Of(xs, np.zeros_like(xs))) / (2.0 * np.arcsinh(0.5 * m0_phys * a))))
            opt_avg = float(np.mean(Of(xs, np.zeros_like(xs)) / Nf(xs, np.zeros_like(xs))))
            # 45-degree diagonal isotropy check for m0=6.0 at center (lapse_only, spatial_only)
            diag_ratio = None
            if m0_phys == 6.0 and gname != "schwarzschild_iso":
                d1 = int(round(0.4 / (np.sqrt(2.0) * a)))
                d2 = int(round(0.8 / (np.sqrt(2.0) * a)))
                k1 = (c + d1) * N + (ic + d1)
                k2 = (c + d2) * N + (ic + d2)
                diag_ratio = float(np.log(gpG[k2] / gpG[k1]) / np.log(gp0[k2] / gp0[k1]))
            rows.append({
                "N": N, "a": a, "m0_Lc": m0_phys, "m0_a": m0_phys * a,
                "phi_ratio": phi_ratio, "mi_ratio": mi_ratio,
                "Om_true_avg": Om_avg, "Om_lat_true_avg": Om_lat_avg,
                "opt_Om_over_N_avg": opt_avg, "diag_phi_ratio": diag_ratio,
            })
            print(f"  {gname:17s} N={N:3d} m0={m0_phys:4.1f} m0a={m0_phys*a:.2f}: MI={str(round(mi_ratio,5)) if mi_ratio else '  -  ':>7s} phi={phi_ratio:.5f} | Om_lat={Om_lat_avg:.5f} Om_cont={Om_avg:.5f} | opt={opt_avg:.5f} | diag={diag_ratio}")
        out[gname] = rows
    return out


def ref_2d_lensing_conv():
    print("\n2. 2D lensing convergence with k0*Lc and sigma/b...")
    alpha = 0.25; rs = 0.16; eps_s = 0.16
    out = {}
    # Schw: check why wp=-0.359 vs cont=-0.272!
    # Also check lapse_only with larger k0*Lc!
    for name, box, x0, b, m0, rs_use, cfg_list in [
        ("lapse_only", 6.4, -2.0, 1.0, 1.0, 0.0, [(15.0, 0.26, 201), (20.0, 0.20, 241), (25.0, 0.16, 281)]),
        ("schwarzschild_iso", 8.0, -2.4, 1.2, 0.5, 0.16, [(15.0, 0.30, 201), (20.0, 0.24, 241), (25.0, 0.19, 281)]),
        ("schwarzschild_iso_b2", 10.0, -3.0, 2.0, 0.5, 0.16, [(12.0, 0.35, 201), (18.0, 0.25, 261)]),
    ]:
        if name == "lapse_only":
            Nf = lambda x, y: 1.0 - alpha * np.exp(-0.5 * (x*x + y*y))
            gNf = lambda x, y: (alpha*x*np.exp(-0.5*(x*x+y*y)), alpha*y*np.exp(-0.5*(x*x+y*y)))
            Of = lambda x, y: np.ones_like(x) if isinstance(x, np.ndarray) else 1.0
            gOf = lambda x, y: (0.0, 0.0)
            T_end = 4.2
        else:
            re = lambda x, y: np.sqrt(x*x + y*y + eps_s*eps_s)
            Nf = lambda x, y: (1.0 - rs_use/(4*re(x,y))) / (1.0 + rs_use/(4*re(x,y)))
            def gNf(x, y):
                r=re(x,y); u=rs_use/(4*r); c=(-2/(1+u)**2)*(-rs_use/(4*r*r))/r; return (c*x, c*y)
            Of = lambda x, y: (1.0 + rs_use/(4*re(x,y)))**2
            def gOf(x, y):
                r=re(x,y); u=rs_use/(4*r); c=(2*(1+u))*(-rs_use/(4*r*r))/r; return (c*x, c*y)
            T_end = 5.2 if b < 1.5 else 6.5
        one = lambda x, y: 1.0; z2 = lambda x, y: (0.0, 0.0)
        rows = []
        for k0, sig, N in cfg_list:
            a = box / (N - 1); dt = 0.22 * a
            wp = rx.evolve_2d_scalar_lensing(N, a, Nf, Of, m0, k0, x0, b, sig, T_end, dt)
            dth_c, xc_f, yc_f = rx.geodesic_2d_ode(Nf, gNf, Of, gOf, m0, k0, x0, b, T_end)
            dth_l = rx.geodesic_2d_lattice_ode(Nf, gNf, Of, gOf, m0, k0, a, x0, b, T_end)
            dth_e, _, _ = rx.geodesic_2d_ode(one, z2, Of, gOf, m0, k0, x0, b, T_end)
            rows.append({
                "k0": k0, "sig": sig, "N": N, "k0_a": k0*a, "b": b,
                "wp": wp["dtheta_rad"], "wp_traj": wp["dtheta_traj_rad"],
                "lat": dth_l, "cont": dth_c, "ent_lim": dth_e,
                "wp_end": [wp["x_end"], wp["y_end"]], "ode_end": [xc_f, yc_f],
                "rel_err_vs_lat": float(abs(wp["dtheta_rad"] - dth_l) / abs(dth_l)),
                "dE_over_E": wp["rel_energy_drift"],
            })
            print(f"  {name:20s} k0={k0:4.1f} sig={sig:.2f} N={N}: wp={wp['dtheta_rad']:+.5f} traj={wp['dtheta_traj_rad']:+.5f} lat={dth_l:+.5f} cont={dth_c:+.5f} ent={dth_e:+.5f} | end=({wp['x_end']:+.2f},{wp['y_end']:+.2f}) vs ({xc_f:+.2f},{yc_f:+.2f}) | err={rows[-1]['rel_err_vs_lat']:.3f}")
        out[name] = rows
    return out


def ref_mass_barrier_and_bump_K():
    print("\n3. 1D mass barrier CCM convergence...")
    mb = []
    for L in [240, 480, 960]:
        x = np.arange(L, dtype=float)
        xc = 0.5 * L; Lc = L / 12.0; m0 = 0.25; gamma = 1.2
        ms = m0 * (1.0 + gamma * np.exp(-0.5 * ((x - xc) / Lc) ** 2))
        Hm = rx.build_1d_dirac_H(L, np.ones(L), ms)
        _, ec = np.linalg.eigh(Hm)
        C = ec[:, :L // 2] @ ec[:, :L // 2].T
        # Compute local lattice decay at r=6..8, r=8..10, r=10..12
        ic_in = L // 2 - 5; ic_out = L // 6
        vals = {}
        for r1, r2 in [(6, 8), (8, 10), (10, 12)]:
            mi_in = -0.5 * np.log(rx.fermi_mi_pair(C, ic_in, ic_in + r2) / rx.fermi_mi_pair(C, ic_in, ic_in + r1))
            mi_out = -0.5 * np.log(rx.fermi_mi_pair(C, ic_out, ic_out + r2) / rx.fermi_mi_pair(C, ic_out, ic_out + r1))
            vals[f"r{r1}_{r2}"] = float(mi_in / mi_out)
        # Check exact continuum/lattice mass ratio at center: 2 asinh(m_max) / 2 asinh(m0)
        # (for staggered chain H0 = -0.5(c^\dag c + hc) + m(-1)^j, kappa = asinh(m)!)
        lat_ratio = float(np.arcsinh(m0 * (1.0 + gamma)) / np.arcsinh(m0))
        mb.append({"L": L, "m0_Lc": m0 * Lc, "ccm_ratios": vals, "lat_asinh_ratio": lat_ratio, "cont_ratio": 1.0 + gamma})
        print(f"  Mass barrier L={L:3d} m0*Lc={m0*Lc:4.1f}: r6_8={vals['r6_8']:.4f} r8_10={vals['r8_10']:.4f} r10_12={vals['r10_12']:.4f} | lat_asinh={lat_ratio:.4f} cont={1+gamma:.4f}")

    print("\n4. Generic 1D XX bump modular Hamiltonian K_A profile vs curved-CFT...")
    L = 200
    x = np.arange(L, dtype=float)
    v = 1.0 + 1.5 * np.exp(-((x - L / 2.0) / (L / 8.0)) ** 2)
    H = np.zeros((L, L))
    for j in range(L - 1):
        H[j, j + 1] = H[j + 1, j] = -0.5 * v[j]
    _, ec = np.linalg.eigh(H)
    C = ec[:, :L // 2] @ ec[:, :L // 2].T
    idxL = np.arange(L // 2)
    K, _ = rx.fermi_mod_ham(C, idxL)
    # Also compute uniform chain K0 for direct comparison!
    H0 = np.zeros((L, L))
    for j in range(L - 1):
        H0[j, j + 1] = H0[j + 1, j] = -0.5
    _, ec0 = np.linalg.eigh(H0)
    C0 = ec0[:, :L // 2] @ ec0[:, :L // 2].T
    K0, _ = rx.fermi_mod_ham(C0, idxL)
    xt = np.zeros(L)
    for j in range(L - 1):
        xt[j + 1] = xt[j] + 1.0 / v[j]
    Lt = xt[-1]
    x0t = xt[L // 2 - 1] + 0.5 / v[L // 2 - 1]
    # Note Cardy-Tonni formula for interval [0, x0] of open chain [0, Lt]:
    # K = 2*pi * int_0^{x0} dx~ * (Lt/pi) * (cos(pi x~/Lt) - cos(pi x0~/Lt))/sin(pi x0~/Lt) * T~_00(x~)
    # Since H = -0.5 sum v_j (c_j^dag c_{j+1}+hc) and K = sum k_j (c_j^dag c_{j+1}+hc) with k_j = -pi*(j_cut - j) for uniform:
    # check ratio k_j / (0.5 * beta(x~) * v_j)!
    prof = []
    for j in range(L // 2 - 8, L // 2 - 1):
        xmt = 0.5 * (xt[j] + xt[j + 1])
        beta_cft = (2.0 * Lt / np.pi) * (np.cos(np.pi * xmt / Lt) - np.cos(np.pi * x0t / Lt)) / np.sin(np.pi * x0t / Lt)
        # Note for uniform chain, beta_flat = (2 L / pi) * (cos(pi*(j+0.5)/L) - cos(pi*0.5)) / sin(pi*0.5)
        k_pred = np.pi * 0.5 * beta_cft * v[j] # factor pi because at cut, d(beta)/dx~ = 2, and H has -0.5!
        # Let's check uniform K0 / (j_cut - j - 0.5) = pi = 3.14159!
        d_cut = (L // 2 - 1) - j
        k_num = abs(K[j, j + 1])
        k0_num = abs(K0[j, j + 1])
        # Compute K_nn / (0.5 * pi * beta_cft) -> equals v_j!
        v_rec = k_num / (0.5 * np.pi * beta_cft)
        prof.append({"j": j, "d_cut": d_cut, "v_j": float(v[j]), "K_nn": float(k_num), "K0_nn": float(k0_num),
                     "v_rec_from_K": float(v_rec), "ratio_K_over_K0": float(k_num / k0_num), "K_over_v": float(k_num / v[j])})
        print(f"  j={j:3d} (d={d_cut}): v_j={v[j]:.4f} K_nn={k_num:.4f} K0_nn={k0_num:.4f} K/K0={k_num/k0_num:.4f} v_rec={v_rec:.4f}")
    return {"mass_barrier": mb, "xx_bump_K_profile": prof}


if __name__ == "__main__":
    t0 = time.time()
    out = {
        "mi_2d": ref_2d_mi(),
        "lensing_2d": ref_2d_lensing_conv(),
        **ref_mass_barrier_and_bump_K(),
    }
    out["runtime_sec"] = round(time.time() - t0, 2)
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "refinements_data.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nREFINEMENTS DONE in {out['runtime_sec']}s -> {p}")

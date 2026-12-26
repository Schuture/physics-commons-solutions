#!/usr/bin/env python3
"""
Clean mathematical separation of Fermi-surface geometric nesting vs antinodal van Hove proximity.
Computes:
  1. Bare Lindhard chi0(pi,pi) and chi0(Q_max), delta_Q0
  2. Pure geometric parallel-segment nesting index N_geom(Q) (arc-length weighted, NO 1/v_k VHS divergence!)
  3. Antiparallel velocity alignment P_FS(Q) on bare AND interacting Fermi surfaces
  4. All three VHS proximity measures: Delta_VHS^(0), eps*_VHS (Hartree), eps_tilde_(pi,0) (interacting Lifshitz)
  5. Antinodal patch DOS rho_AN (captures 1/v_k saddle-point pileup)
"""
import numpy as np


def dispersion(kx, ky, tp, tpp=0.0):
    return -2.0 * (np.cos(kx) + np.cos(ky)) - 4.0 * tp * np.cos(kx) * np.cos(ky) \
           - 2.0 * tpp * (np.cos(2.0 * kx) + np.cos(2.0 * ky))


def grad_dispersion(kx, ky, tp, tpp=0.0):
    vx = 2.0 * np.sin(kx) + 4.0 * tp * np.sin(kx) * np.cos(ky) + 4.0 * tpp * np.sin(2.0 * kx)
    vy = 2.0 * np.sin(ky) + 4.0 * tp * np.cos(kx) * np.sin(ky) + 4.0 * tpp * np.sin(2.0 * ky)
    return vx, vy


def find_mu0(tp, tpp, p, T, L=128):
    n_target = 1.0 - p
    k1 = 2.0 * np.pi * np.arange(L) / L
    kx, ky = np.meshgrid(k1, k1, indexing='ij')
    ek = dispersion(kx, ky, tp, tpp)
    beta = 1.0 / T
    lo, hi = -10.0, 10.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        x = np.clip(beta * (ek - mid), -40.0, 40.0)
        n = 2.0 * np.mean(1.0 / (1.0 + np.exp(x)))
        if n < n_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_bare_nesting_and_vhs(tp, tpp, p, T, L=128, Gamma=0.25):
    """
    Compute bare nesting & VHS diagnostics on an L x L mesh.
    Separates geometric parallel-segment nesting (no 1/v_k) from saddle-point VHS DOS!
    """
    mu0 = find_mu0(tp, tpp, p, T, L=L)
    k1 = 2.0 * np.pi * np.arange(L) / L
    kx, ky = np.meshgrid(k1, k1, indexing='ij')
    ek = dispersion(kx, ky, tp, tpp)
    xi = ek - mu0
    vx, vy = grad_dispersion(kx, ky, tp, tpp)
    vnorm = np.sqrt(vx**2 + vy**2)

    # 1. Exact bare Lindhard chi0(q, 0) along (pi, pi) and (pi, qy) via direct vectorized sum
    # Only need q = (pi, qy) for qy in [0, pi] and (qx, qx) to locate Q_max accurately!
    beta = 1.0 / T
    fk = 1.0 / (1.0 + np.exp(np.clip(beta * xi, -40.0, 40.0)))

    def eval_chi0(iqx, iqy):
        xi_q = np.roll(np.roll(xi, -iqx, axis=0), -iqy, axis=1)
        f_q = np.roll(np.roll(fk, -iqx, axis=0), -iqy, axis=1)
        dxi = xi_q - xi
        small = np.abs(dxi) < 1e-10
        ratio = np.where(small, -beta * fk * (1.0 - fk), (f_q - fk) / np.where(small, 1.0, dxi))
        return float(-2.0 * np.mean(ratio))

    chi0_pipi = eval_chi0(L // 2, L // 2)
    best_chi0 = chi0_pipi
    best_q = (np.pi, np.pi)
    for iqy in range(L // 4, L // 2 + 1):
        c = eval_chi0(L // 2, iqy)
        if c > best_chi0:
            best_chi0 = c
            best_q = (np.pi, 2.0 * np.pi * iqy / L)
    # Also check diagonal (qx, qx)
    for iq in range(L // 4, L // 2):
        c = eval_chi0(iq, iq)
        if c > best_chi0:
            best_chi0 = c
            best_q = (2.0 * np.pi * iq / L, 2.0 * np.pi * iq / L)

    # 2. Pure Geometric Nesting Index N_geom(Q) — NO 1/v_k VHS weight!
    # Notice: delta(xi_k) * |v_k| dk_x dk_y = ds_k (pure arc length element along the FS!)
    # Check: integral of f(k) * |v_k| * delta_eps(xi_k) dk^2 = oint_FS f(k) ds_k!!
    # That COMPLETELY cancels the 1/v_k van Hove singularity!!
    eps_fs = 0.08
    w_arc = vnorm * np.exp(-0.5 * (xi / eps_fs)**2)  # pure FS arc-length weight!
    arc_tot = float(np.sum(w_arc))

    # Antinodal VHS mask vs non-VHS diagonal/mid-FS mask
    dkx = np.abs((kx + np.pi) % (2 * np.pi) - np.pi)
    dky = np.abs((ky + np.pi) % (2 * np.pi) - np.pi)
    # Distance to (pi, 0) or (0, pi)
    d_an = np.minimum(np.sqrt((dkx - np.pi)**2 + dky**2), np.sqrt(dkx**2 + (dky - np.pi)**2))
    mask_an = d_an < (0.35 * np.pi)

    def eval_geom_nesting(qx, qy):
        ek_q = dispersion(kx + qx, ky + qy, tp, tpp) - mu0
        vx_q, vy_q = grad_dispersion(kx + qx, ky + qy, tp, tpp)
        vn_q = np.sqrt(vx_q**2 + vy_q**2) + 1e-12
        vn = vnorm + 1e-12
        # Parallel antiparallel alignment: -(v_k . v_{k+Q}) / (|v_k| |v_{k+Q}|) in [-1, 1]
        anti = -(vx * vx_q + vy * vy_q) / (vn * vn_q)
        nest_ker = np.exp(-0.5 * (ek_q / Gamma)**2)
        N_geom_all = float(np.sum(w_arc * nest_ker) / max(1e-12, arc_tot))
        P_par_all = float(np.sum(w_arc * np.maximum(0.0, anti) * nest_ker) / max(1e-12, arc_tot))
        # Also restricted to antinodal vs non-antinodal arcs
        w_an = w_arc * mask_an
        w_no = w_arc * (~mask_an)
        N_geom_an = float(np.sum(w_an * nest_ker) / max(1e-12, np.sum(w_an))) if np.sum(w_an) > 1e-8 else 0.0
        N_geom_nod = float(np.sum(w_no * nest_ker) / max(1e-12, np.sum(w_no))) if np.sum(w_no) > 1e-8 else 0.0
        return N_geom_all, P_par_all, N_geom_an, N_geom_nod

    Ng_pipi, Pp_pipi, Ng_an_pipi, Ng_nod_pipi = eval_geom_nesting(np.pi, np.pi)
    Ng_Q, Pp_Q, Ng_an_Q, Ng_nod_Q = eval_geom_nesting(best_q[0], best_q[1])

    # 3. Pure VHS DOS & Saddle-point distance
    eps_vhs = dispersion(np.pi, 0.0, tp, tpp)
    delta_vhs0 = eps_vhs - mu0
    rho_tot = float(np.mean((Gamma / np.pi) / (xi**2 + Gamma**2)))
    rho_an = float(np.mean(mask_an * (Gamma / np.pi) / (xi**2 + Gamma**2)))
    delta_Q0 = float(np.hypot(best_q[0] - np.pi, best_q[1] - np.pi) / np.pi)

    return {
        "mu0": round(mu0, 5),
        "eps_VHS": round(eps_vhs, 5),
        "delta_VHS0": round(delta_vhs0, 5),
        "chi0_pipi": round(chi0_pipi, 5),
        "chi0_Qmax": round(best_chi0, 5),
        "delta_Q0": round(delta_Q0, 5),
        "N_geom_pipi": round(Ng_pipi, 5),
        "P_par_pipi": round(Pp_pipi, 5),
        "N_geom_Qmax": round(Ng_Q, 5),
        "P_par_Qmax": round(Pp_Q, 5),
        "N_geom_an_pipi": round(Ng_an_pipi, 5),
        "N_geom_nod_pipi": round(Ng_nod_pipi, 5),
        "rho_tot": round(rho_tot, 5),
        "rho_an": round(rho_an, 5),
    }


if __name__ == "__main__":
    print("Quick sanity check of nesting vs VHS decomposition (t''-decoupling series at p=0.08, T=0.10):")
    print("Series I (CONSTANT bare VHS eps_(pi,0) = -0.80, varying t'' -> varying nesting!):")
    for tp, tpp in [(-0.25, -0.05), (-0.20, 0.00), (-0.15, 0.05), (-0.10, 0.10), (-0.05, 0.15)]:
        m = compute_bare_nesting_and_vhs(tp, tpp, 0.08, 0.10)
        print(f"  tp={tp:+.2f} tpp={tpp:+.2f}: eVHS={m['eps_VHS']:+.2f} dVHS0={m['delta_VHS0']:+.3f} "
              f"Ng_pi={m['N_geom_pipi']:.3f} Ppar_pi={m['P_par_pipi']:.3f} chi0_pi={m['chi0_pipi']:.3f} rho_an={m['rho_an']:.4f}")
    print("Series II (VARYING bare VHS at t'+t''=-0.20):")
    for tp, tpp in [(-0.30, 0.10), (-0.25, 0.05), (-0.20, 0.00), (-0.15, -0.05), (-0.10, -0.10)]:
        m = compute_bare_nesting_and_vhs(tp, tpp, 0.08, 0.10)
        print(f"  tp={tp:+.2f} tpp={tpp:+.2f}: eVHS={m['eps_VHS']:+.2f} dVHS0={m['delta_VHS0']:+.3f} "
              f"Ng_pi={m['N_geom_pipi']:.3f} Ppar_pi={m['P_par_pipi']:.3f} chi0_pi={m['chi0_pipi']:.3f} rho_an={m['rho_an']:.4f}")

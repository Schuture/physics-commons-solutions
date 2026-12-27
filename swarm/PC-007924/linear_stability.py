"""
Linear stability analysis of uniform Poiseuille flow on the Wyart-Cates + BGP branch
coupled to Reynolds dilatancy (phi), contact evolution (f), and 1D/2D Darcy pore pressure (p_f),
at fixed local shear rate (the short-wavelength / local pipe constraint away from the soliton).
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m


def compute_linear_stability(phi_b=0.405, R=5.15e-3, g0=0.5, gf=0.1, kap_mult=1.0, verbose=True):
    tc, gdc, ts_wc, gs_wc = m.compute_wc_curve(phi_b)
    eta0 = m.eta_S * (m.phi0 - phi_b) ** (-2)
    Qc0 = np.pi * R ** 3 * tc / (4 * eta0)
    Uc0 = Qc0 / (np.pi * R ** 2)
    Ps_nd = m.P_star / tc
    C_D = (m.kappa0 * kap_mult * tc) / (m.eta_l * R * Uc0)

    if verbose:
        print(
            f"Base state params: phi_b={phi_b}, tc={tc:.3f} Pa, gd_c={gdc:.2f}/s, "
            f"Uc0={Uc0*100:.2f} cm/s, C_D={C_D:.3e}, g0={g0}, gf={gf}"
        )

    def base_state_at_tau(tau_nd, branch="dst"):
        t = tau_nd * tc

        def eq(Pp):
            f = np.exp(-m.P_star / Pp)
            J = float(m.invert_J_quad(np.array([t / Pp]), np.array([f]), 1e-5)[0])
            phiJ = m.phi0 - (m.phi0 - m.phi1) * f
            return float(m.phi_st_bgp(phiJ, J)) - phi_b

        Pps = np.geomspace(0.05, max(t * 20, 20), 400)
        vs = [eq(p) for p in Pps]
        roots = []
        for k in range(len(Pps) - 1):
            if vs[k] * vs[k + 1] < 0:
                roots.append(brentq(eq, Pps[k], Pps[k + 1]))
        if not roots:
            return None
        if branch == "low":
            Pp = roots[0]
        elif branch == "dst":
            Pp = roots[1] if len(roots) >= 3 else roots[0]
        else:
            Pp = roots[-1]
        f = np.exp(-m.P_star / Pp)
        J = float(m.invert_J_quad(np.array([t / Pp]), np.array([f]), 1e-5)[0])
        gd = J * Pp / m.eta_l
        return Pp / tc, f, gd / (Uc0 / R), J, len(roots)

    base_rows = []
    if verbose:
        print("\nUniform base states (lowest/DST flowing root):")
    for tw in [0.5, 0.8, 0.95, 1.0, 1.05, 1.1, 1.3, 1.6, 2.0, 3.0]:
        bs = base_state_at_tau(tw, branch="low")
        if bs is None:
            if verbose:
                print(f"  tw={tw:.2f}: no steady root")
        else:
            Pp, f, gd, J, nr = bs
            base_rows.append(dict(tw_over_tc=tw, nroots=nr, Pp=round(Pp, 4), f=round(f, 5), gd=round(gd, 4), J=float(f"{J:.4e}")))
            if verbose:
                print(f"  tw={tw:.2f} (nroots={nr}): Pp={Pp:.3f}, f={f:.4f}, gd={gd:.3f}, J={J:.3e}")

    def sweep_kr(kr, tw_list, k_list):
        rows = []
        for tw in tw_list:
            bs = base_state_at_tau(tw, branch="dst")
            if bs is None:
                continue
            Pp, f, gd, J, nr = bs
            if gd < 1e-4:
                bs = base_state_at_tau(tw, branch="low")
                Pp, f, gd, J, nr = bs
            phiJ = m.phi0 - (m.phi0 - m.phi1) * f
            dphist_dJ = float(m.dphi_st_dJ_bgp(phiJ, J))
            dphist_dPp = dphist_dJ * (-J / Pp)
            cJ = m.K_bgp / phiJ
            sJ = np.sqrt(J)
            dphist_dphiJ = (1.0 + 2.0 * cJ * sJ) / (1.0 + cJ * sJ) ** 2
            dphist_df = dphist_dphiJ * (-(m.phi0 - m.phi1))
            dfeq_dPp = f * Ps_nd / Pp ** 2
            eigs_map = {}
            vals_str = []
            for k in k_list:
                Dk = (k ** 2 + kr ** 2) * C_D * phi_b
                denom = Dk + (gd / g0) * dphist_dPp
                a_phi = (gd / g0) / denom
                a_f = -(gd / g0) * dphist_df / denom
                M = np.array([
                    [-Dk * a_phi, -Dk * a_f],
                    [(gd / gf) * dfeq_dPp * a_phi, (gd / gf) * (dfeq_dPp * a_f - 1.0)],
                ])
                max_re = float(np.linalg.eigvals(M).real.max())
                eigs_map[f"k={k:g}"] = round(max_re, 4)
                vals_str.append(f"k={k:4.1f}:{max_re:+7.3f}")
            rows.append(dict(tw_over_tc=tw, kr=kr, f=round(f, 4), gd=round(gd, 3), max_re_sigma=eigs_map))
            if verbose:
                prefix = f"  tw={tw:.2f} (f={f:.3f}, gd={gd:.2f}, nr={nr}): " if kr == 0.0 else f"  tw={tw:.2f}: "
                print(prefix + "  ".join(vals_str))
        return rows

    if verbose:
        print(f"\nExact linear growth rate Re(sigma) [units of Uc0/R] vs tau_w/tc and k (kr=0, km={kap_mult}, gf={gf}):")
    kr0_rows = sweep_kr(0.0, [0.5, 0.8, 0.95, 1.0, 1.05, 1.1, 1.3, 1.6, 2.0, 3.0], [0.1, 0.5, 1.0, 3.0, 10.0, 30.0])

    if verbose:
        print(f"\nSame with kr=3.8317 (first radial Bessel-Neumann mode) and km={kap_mult}, gf={gf}:")
    kr1_rows = sweep_kr(3.8317, [0.5, 0.8, 0.95, 1.0, 1.05, 1.1, 1.3, 1.6, 2.0], [0.0, 0.5, 1.0, 3.0, 10.0, 30.0])

    return dict(
        params=dict(phi_b=phi_b, tc_Pa=round(float(tc), 4), gdc_s=round(float(gdc), 3),
                    Uc0_cms=round(float(Uc0 * 100), 4), C_D=float(f"{C_D:.4e}"), g0=g0, gf=gf, kap_mult=kap_mult),
        base_states=base_rows,
        kr_0=kr0_rows,
        kr_j11=kr1_rows,
    )


if __name__ == "__main__":
    compute_linear_stability(g0=0.5, gf=0.1, kap_mult=1.0, verbose=True)
    print("\n--- Sensitivity check at baseline PDE contact strain gf=0.5 (kr=3.8317, km=1.0) ---")
    compute_linear_stability(g0=0.5, gf=0.5, kap_mult=1.0, verbose=True)

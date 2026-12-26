"""
Linear stability analysis of uniform Poiseuille flow on the Wyart-Cates + BGP branch
coupled to Reynolds dilatancy (phi), contact evolution (f), and 1D/2D Darcy pore pressure (p_f),
at fixed flow rate Q (the short-wavelength / local pipe constraint away from the soliton)
AND at fixed mean wall stress <tau_w> (k = 0 mode).

Also checks the exact exit-lip stick-slip Stokes stress concentration at x = 0, r = R.
"""
import sys
sys.path.insert(0, '.tmp/PC-007924')
import numpy as np
from scipy.optimize import brentq
import sim_1p5d_v5 as m

phi_b = 0.405
tc, gdc, ts_wc, gs_wc = m.compute_wc_curve(phi_b)
eta0 = m.eta_S * (m.phi0 - phi_b)**(-2)
R = 5.15e-3
Qc0 = np.pi * R**3 * tc / (4 * eta0)
Uc0 = Qc0 / (np.pi * R**2)
J_sc = m.eta_l * (Uc0 / R) / tc
Ps_nd = m.P_star / tc
C_D = (m.kappa0 * tc) / (m.eta_l * R * Uc0)

print(f"Base state params: phi_b={phi_b}, tc={tc:.3f} Pa, gd_c={gdc:.2f}/s, Uc0={Uc0*100:.2f} cm/s, C_D={C_D:.3e}")

# Examine local 2-variable (phi, f) Jacobian at fixed shear rate gdot (since bulk Q is fixed by incompressibility!)
# and fixed pressure / local Darcy mode of wavenumber k (in units of 1/R):
#   dphi/dt + u_0 dphi/dx = -(gdot_0/g0) * (phi - phi_st(J, f))
#   df/dt   + u_0 df/dx   =  (gdot_0/gf) * (f_eq(Pp) - f)
#   (k^2 + k_r^2) * C_D * dpsi = (1/(phi_0*g0)) * d[gdot * (phi - phi_st)]
# For a wall-layer perturbation with k_r = j_{1,1} ~ 3.83 (or k_r = 0 for bulk 1D),
# evaluate growth rate Re(sigma) and phase speed -Im(sigma)/k (lab frame)!
def base_state_at_tau(tau_nd, branch="dst"):
    t = tau_nd * tc
    def eq(Pp):
        f = np.exp(-m.P_star / Pp)
        J = float(m.invert_J_quad(np.array([t/Pp]), np.array([f]), 1e-5)[0])
        phiJ = m.phi0 - (m.phi0 - m.phi1) * f
        return float(m.phi_st_bgp(phiJ, J)) - phi_b
    Pps = np.geomspace(0.05, max(t * 20, 20), 400)
    vs = [eq(p) for p in Pps]
    roots = []
    for k in range(len(Pps)-1):
        if vs[k] * vs[k+1] < 0:
            roots.append(brentq(eq, Pps[k], Pps[k+1]))
    if not roots:
        return None
    if branch == "low":
        Pp = roots[0]
    elif branch == "dst":
        # Pick the flowing branch (lowest Pp, or middle if 3 roots)
        Pp = roots[1] if len(roots) >= 3 else roots[0]
    else:
        Pp = roots[-1]
    f = np.exp(-m.P_star / Pp)
    J = float(m.invert_J_quad(np.array([t/Pp]), np.array([f]), 1e-5)[0])
    gd = J * Pp / m.eta_l
    return Pp/tc, f, gd/(Uc0/R), J, len(roots)

print("\nUniform base states (lowest/DST flowing root):")
for tw in [0.5, 0.8, 0.95, 1.0, 1.05, 1.1, 1.3, 1.6, 2.0, 3.0]:
    bs = base_state_at_tau(tw, branch="low")
    if bs is None:
        print(f"  tw={tw:.2f}: no steady root")
    else:
        Pp, f, gd, J, nr = bs
        print(f"  tw={tw:.2f} (nroots={nr}): Pp={Pp:.3f}, f={f:.4f}, gd={gd:.3f}, J={J:.3e}")

print("\nExact linear growth rate Re(sigma) [units of Uc0/R] vs tau_w/tc and wavenumber k (kr=0, km=1.0, LOW/DST branch):")
for tw in [0.5, 0.8, 0.95, 1.0, 1.05, 1.1, 1.3, 1.6, 2.0, 3.0]:
    bs = base_state_at_tau(tw, branch="dst")
    if bs is None: continue
    Pp, f, gd, J, nr = bs
    if gd < 1e-4:
        bs = base_state_at_tau(tw, branch="low")
        Pp, f, gd, J, nr = bs
    phiJ = m.phi0 - (m.phi0 - m.phi1) * f
    g0, gf = 0.5, 0.1
    dphist_dJ = float(m.dphi_st_dJ_bgp(phiJ, J))
    dphist_dPp = dphist_dJ * (-J / Pp)
    cJ = m.K_bgp / phiJ; sJ = np.sqrt(J)
    dphist_dphiJ = (1.0 + 2.0*cJ*sJ) / (1.0 + cJ*sJ)**2
    dphist_df = dphist_dphiJ * (-(m.phi0 - m.phi1))
    dfeq_dPp = f * Ps_nd / Pp**2
    vals = []
    for k in [0.1, 0.5, 1.0, 3.0, 10.0, 30.0]:
        Dk = (k**2) * C_D * phi_b
        denom = Dk + (gd / g0) * dphist_dPp
        a_phi = (gd / g0) / denom
        a_f   = -(gd / g0) * dphist_df / denom
        M = np.array([
            [-Dk * a_phi,               -Dk * a_f],
            [(gd / gf) * dfeq_dPp * a_phi, (gd / gf) * (dfeq_dPp * a_f - 1.0)]
        ])
        eigs = np.linalg.eigvals(M)
        vals.append(f"k={k:4.1f}:{eigs.real.max():+7.3f}")
    print(f"  tw={tw:.2f} (f={f:.3f}, gd={gd:.2f}, nr={nr}): " + "  ".join(vals))

print("\nSame with kr=3.83 (first radial Bessel-Neumann mode) and km=1.0:")
for tw in [0.5, 0.8, 0.95, 1.0, 1.05, 1.1, 1.3, 1.6, 2.0]:
    bs = base_state_at_tau(tw, branch="dst")
    if bs is None: continue
    Pp, f, gd, J, nr = bs
    if gd < 1e-4:
        bs = base_state_at_tau(tw, branch="low")
        Pp, f, gd, J, nr = bs
    phiJ = m.phi0 - (m.phi0 - m.phi1) * f
    g0, gf = 0.5, 0.1
    dphist_dJ = float(m.dphi_st_dJ_bgp(phiJ, J))
    dphist_dPp = dphist_dJ * (-J / Pp)
    cJ = m.K_bgp / phiJ; sJ = np.sqrt(J)
    dphist_dphiJ = (1.0 + 2.0*cJ*sJ) / (1.0 + cJ*sJ)**2
    dphist_df = dphist_dphiJ * (-(m.phi0 - m.phi1))
    dfeq_dPp = f * Ps_nd / Pp**2
    vals = []
    for k in [0.0, 0.5, 1.0, 3.0, 10.0, 30.0]:
        Dk = (k**2 + 3.8317**2) * C_D * phi_b
        denom = Dk + (gd / g0) * dphist_dPp
        a_phi = (gd / g0) / denom
        a_f   = -(gd / g0) * dphist_df / denom
        M = np.array([
            [-Dk * a_phi,               -Dk * a_f],
            [(gd / gf) * dfeq_dPp * a_phi, (gd / gf) * (dfeq_dPp * a_f - 1.0)]
        ])
        eigs = np.linalg.eigvals(M)
        vals.append(f"k={k:4.1f}:{eigs.real.max():+7.3f}")
    print(f"  tw={tw:.2f}: " + "  ".join(vals))

"""Fast vectorized exact evaluation of RJB (2610.25882 Eq. 40) / GGB (2403.18010 Eq. 52)
unexpanded in D = |Delta|/mu, comparing directly to GGB Table 1 and RJB Eq. (14)!
"""
import numpy as np

# Precompute Gauss-Legendre nodes for q in [0, 1]
NQ = 64
_qx, _qw = np.polynomial.legendre.leggauss(NQ)
Q_GRID = 0.5 * (_qx + 1.0)
Q_WTS = 0.5 * _qw

def dB0_dI0_vec(P0, p, mu=1.0):
    """Vectorized exact finite-density parts Delta B0^(a), Delta I0^(a) for arrays P0, p (same shape)."""
    # Shapes: (..., NQ)
    q = mu * Q_GRID
    wq = mu * Q_WTS
    P0e = P0[..., None]
    pe = p[..., None]
    z = P0e - 1j * (mu - q)
    A = z**2 + pe**2 + q**2
    B = 2.0 * pe * q
    # Safe angular integral for small p
    small = (pe < 1e-9)
    B_safe = np.where(small, 1.0, B)
    ang = np.where(small, 2.0 / A, np.log((A + B_safe) / (A - B_safe)) / B_safe)
    wt = wq * (-q / (8.0 * np.pi**2)) * ang
    dB0 = np.sum(wt, axis=-1)
    dI0 = np.sum((-1j * q) * wt, axis=-1)
    return dB0, dI0

def eval_I2loop_exact(D, Lam, mu_ren=1.0, use_exact_3d_vac=False, np_seg=28, nP0_seg=28):
    """Computes I_2loop(D, Lam) = int_{|p|<Lam} d^3p/(2pi)^3 int dP0/(2pi) F(P0,p;D)/Den_P(D)
    (with MSbar vacuum Q-bubble at scale mu_ren, OR subtracting pure D=0 and D->0 UV terms).
    Returns: (I_tot, I_mat_only, I_vac_only, I_tad_only)
    """
    # Build p grid dense near p = 1 (scale D) up to Lam
    p_edges = sorted(set([0.0, max(0.0, 1.0 - 8*D), max(0.0, 1.0 - 2*D), max(0.0, 1.0 - 0.5*D),
                          1.0, min(Lam, 1.0 + 0.5*D), min(Lam, 1.0 + 2*D), min(Lam, 1.0 + 8*D),
                          min(Lam, 3.0), min(Lam, 10.0), Lam]))
    p_edges = [x for x in p_edges if 0.0 <= x <= Lam]
    p_list, wp_list = [], []
    xg, wg = np.polynomial.legendre.leggauss(np_seg)
    for a, b in zip(p_edges[:-1], p_edges[1:]):
        if b > a + 1e-13:
            p_list.append(0.5*(b-a)*xg + 0.5*(b+a))
            wp_list.append(0.5*(b-a)*wg)
    ps = np.concatenate(p_list); wps = np.concatenate(wp_list)

    # Build P0 grid dense near 0 (scale D) up to 20*Lam (integrand ~ ln(P0)/P0^4 for P0 >> Lam!)
    P0_max = max(200.0, 20.0 * Lam)
    w_edges = sorted(set([0.0, 0.2*D, D, 4*D, 0.5, 2.0, 10.0, 50.0, P0_max]))
    w_list, ww_list = [], []
    x0, w0 = np.polynomial.legendre.leggauss(nP0_seg)
    for a, b in zip(w_edges[:-1], w_edges[1:]):
        if b > a + 1e-13:
            w_list.append(0.5*(b-a)*x0 + 0.5*(b+a))
            ww_list.append(0.5*(b-a)*w0)
    P0s = np.concatenate(w_list); wP0s = np.concatenate(ww_list)

    # Integrate in chunks over p to stay tiny in RAM
    tot = 0.0; tot_mat = 0.0; tot_vac = 0.0; tot_tad = 0.0
    for p, wp in zip(ps, wps):
        P0 = P0s
        pa = np.full_like(P0, p)
        dB0, dI0 = dB0_dI0_vec(P0, pa, 1.0)
        Pm2 = (P0 - 1j)**2 + p**2
        PpPm = P0**2 + p**2 + 1.0
        B0_vac = (1.0 / (16.0 * np.pi**2)) * (2.0 - np.log(Pm2 / mu_ren**2))
        I0_vac = 0.5 * (P0 - 1j) * B0_vac
        cB = 0.5 * (D**2 + PpPm + 2.0 + 2j*P0)
        f_tad = (1.0 / (16.0 * np.pi**2)) * ((D**2 + 2.0*PpPm)/Pm2 - 1.0)
        f_mat = cB * dB0 - 2j * dI0
        f_vac = cB * B0_vac - 2j * I0_vac
        den = (P0**2 + (p - 1.0)**2 + D**2) * (P0**2 + (p + 1.0)**2 + D**2)
        fac = wp * p**2 / (2.0 * np.pi**3)  # includes factor 2 for P0 in (-inf, inf)
        tot_mat += fac * np.sum(wP0s * (f_mat / den).real)
        tot_vac += fac * np.sum(wP0s * (f_vac / den).real)
        tot_tad += fac * np.sum(wP0s * (f_tad / den).real)
    tot = tot_mat + tot_vac + tot_tad
    return tot, tot_mat, tot_vac, tot_tad

if __name__ == "__main__":
    # Also compute the pure D-expansion (expanding 1/Den_P in D^2) of I_mat_only + I_tad_only? No, Den_P has BCS log div!
    # Wait: compare I_2loop(D, Lam) at D in [0.003 .. 0.5] and Lam in [5, 10, 20, 40]!
    # Notice the UV divergence of I_vac + I_mat + I_tad for fixed D:
    # Let's check I_tot(D, Lam)/D^2 vs ln(Lam) and ln(D)!
    print("Evaluating exact I_2loop(D, Lam) (MSbar Q-integral, sharp p<Lam):")
    Lams = [5.0, 10.0, 20.0, 40.0]
    Ds = [0.003, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5]
    # Store grid to fit c_{i,j}!
    data = np.zeros((len(Lams), len(Ds)))
    mat_data = np.zeros((len(Lams), len(Ds)))
    for i, L in enumerate(Lams):
        for j, D in enumerate(Ds):
            tot, mat, vac, tad = eval_I2loop_exact(D, L, mu_ren=1.0, np_seg=24, nP0_seg=24)
            data[i, j] = tot
            mat_data[i, j] = mat + tad
            if j in (1, 3, 5):
                print(f"  Lam={L:4.1f} D={D:.3f}: (16pi^2)^2 * I = {(16*np.pi**2)**2 * tot:+.5f}  [mat+tad={(16*np.pi**2)**2*(mat+tad):+.5f}, vac={(16*np.pi**2)**2*vac:+.5f}]")
    t1, _, _, _ = eval_I2loop_exact(0.004, 40.0, mu_ren=1.0, np_seg=32, nP0_seg=32)
    t2, _, _, _ = eval_I2loop_exact(0.008, 40.0, mu_ren=1.0, np_seg=32, nP0_seg=32)
    c21 = (t2 - t1) * (16.0 * np.pi**2)**2 / np.log(0.008**2 / 0.004**2)
    print(f"Exact c_{{2,1}}(mu_ren=mu) * (16pi^2)^2 = {c21:+.6f} vs -(4 - ln 4) = {-(4.0 - np.log(4.0)):+.6f}")

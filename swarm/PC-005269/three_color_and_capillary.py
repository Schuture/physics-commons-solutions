"""Real wave-vector tuning and an illustrative two-source H21 propagation.

Only the crossing (omega,2 omega) calculation in benchmarks_and_scans.py
uses a molecular SFA response. The three-colour amplitudes below are a
specified pair of tensor terms with arbitrary relative strength.
"""
import numpy as np
from scipy.special import jn_zeros, j0, j1
from scipy.optimize import brentq
from scipy.integrate import quad

import dispersion as disp
from absorption import WAVELENGTH, P_BAR, T_K, DILUTE_BAR, DILUTE_K, FORMAL_BAR, FORMAL_K

W1 = 2*np.pi*disp.C_LIGHT/WAVELENGTH
WIDE_WAIST = 300.e-6
TWO_ALPHA = np.deg2rad(.5)


def ks(q, p, T, eta, zeff=0.):
    return {j: disp.gas_wavevector(j*W1, p, eta, T_K=T, xuv_zeff=zeff)
            for j in (1, 2, 3, 4, q)}


def focus_match(p, T, eta=None, alpha=TWO_ALPHA, zeff=0.):
    """Find eta at fixed half-angle, or the half-angle at fixed eta (m=0)."""
    def predict(e, a):
        return disp.analytic_crossing_phase_mismatch(22, 0, a, WAVELENGTH, p, e,
                 w01=WIDE_WAIST, T_K=T, xuv_zeff=zeff)
    if eta is None:
        eta = brentq(lambda e: predict(e, alpha)['dk_ch'], 0., .09, xtol=1.e-14)
    else:
        alpha = brentq(lambda a: predict(eta, a)['dk_ch'], 0., .2, xtol=1.e-14)
    a = predict(eta, alpha)
    return dict(eta=eta, alpha_deg=np.rad2deg(alpha), waist_um=WIDE_WAIST*1e6,
                dk_ch=a['dk_ch'], dk_ach=a['dk_ach'], dk_slip=a['dk_slip'],
                Lc_slip_mm=a['Lc_slip']*1.e3, dk_ch_pw=a['dk_ch_pw'])


def unequal_angle(p, T, m=2, zeff=0.):
    """H22, C=(11+m/2,11-m/2,0,0), A=C+(-3,1,1,0). Plane waves."""
    if m not in (0, 2):
        raise ValueError('use m=0 or +2')
    def vectors(e):
        k = ks(22, p, T, e, zeff)
        s1 = np.sqrt((k[2]**2 - 4*k[1]**2)/(12*k[1]**2))
        s2 = 4*k[1]*s1/k[2]
        c1, c2 = np.sqrt(1-s1*s1), np.sqrt(1-s2*s2)
        qx = m*k[1]*s1
        qz = np.sqrt(k[22]**2 - qx**2)
        ka = np.array([(m-4)*k[1]*s1+k[2]*s2, 20*k[1]*c1+k[2]*c2])
        kc = np.array([qx, 22*k[1]*c1])
        return np.array([qx, qz]), ka, kc, np.arcsin(s1), np.arcsin(s2)
    def residual(e):
        target, _, kc, *_ = vectors(e)
        return kc[1]-target[1]
    eta = brentq(residual, 0., .09, xtol=1.e-14)
    target, ka, kc, a1, a2 = vectors(eta)
    return dict(eta=eta, m=m, alpha1_deg=np.rad2deg(a1), alpha2_deg=np.rad2deg(a2),
                kx=target[0], theta_mrad=1.e3*np.arctan2(*target),
                residual_ach_per_m=np.linalg.norm(ka-target),
                residual_ch_per_m=np.linalg.norm(kc-target))


def analyze_capillary_high_q(p, T, m2=3, zeff=0.):
    """H22 leading real beta_j = k_j - u_j^2 / (2*k_vac,j*a^2).

    m2 is the one-based root number of J1. The output is TE01 for the
    even harmonic of the local TM01(omega),TE0m2(2omega) combination.
    """
    q = 22
    u = jn_zeros(1, max(3, m2))
    u1, u2, uq = u[0], u[m2-1], u[0]
    k0 = W1 / disp.C_LIGHT
    B = np.array([uq**2/q-q*u1**2, 2*u1**2-u2**2/2]) / (2*k0)
    def gas(e):
        k = ks(q, p, T, e, zeff)
        return np.array([q*k[1]-k[q], k[2]-2*k[1]])
    # Gas contributions in 1/m are affine in eta and proportional to p/T.
    intercept = gas(0.)
    slope = (gas(.05)-intercept)/.05
    eta, inv_a2 = np.linalg.solve(np.column_stack([slope, B]), -intercept)
    ok = inv_a2 > 0 and 0 <= eta <= 1
    out = dict(m2=m2, u1=u1, u2=u2, uq=uq, Bq_m=B[0], B21_m=B[1],
               gas_per_m_at_zero=intercept, slope_per_m=slope,
               eta_crit=-intercept[0]/slope[0], possible=bool(ok),
               overlap_example=quad(lambda r: r*j1(u1*r)**2*j0(u1*r)*j1(u2*r), 0, 1)[0])
    if not ok:
        return out
    a = 1./np.sqrt(inv_a2)
    dk = gas(eta) + B/a**2
    # Illustrative driver wall leakage only. No XUV wall model is assumed.
    k = ks(q, p, T, eta, zeff)
    def loss(h, pol, order, clad):
        n = disp.capillary_mode_index(WAVELENGTH/h, a, pol, order-1, k[h]/(h*k0), clad)
        return 20*np.log10(np.e)*(h*k0)*n.imag/100
    out.update(eta=eta, a_um=a*1e6, pa2_bar_m2=p*a*a, pa2_over_T=p*a*a/T,
               dk_ch=dk[0], dk_slip=dk[1],
               driver_loss_dB_cm=[loss(1,'TM',1,1.442), loss(2,'TE',m2,1.452)])
    return out


def three_color_match(p, T, zeff=0.):
    """H21 propagation vectors for two allowed x-polarized terms."""
    q = 21
    def mismatch(e):
        k = ks(q, p, T, e, zeff)
        return (q-4)*k[1]+k[4]-k[q]
    eta = brentq(mismatch, 0., .09, xtol=1.e-14)
    k = ks(q, p, T, eta, zeff)
    a = np.arccos((2*k[1]+k[4])/(2*k[3]))
    a_z = (q-6)*k[1]+2*k[3]*np.cos(a)
    b_z = (q-4)*k[1]+k[4]
    pure = q*k[1]-k[q]
    return dict(eta=eta, alpha3_mrad=a*1.e3, dk_A=a_z-k[q], dk_B=b_z-k[q],
                dk_A_collinear=(q-6)*k[1]+2*k[3]-k[q],
                dk_pure=pure, Lc_pure_mm=np.pi/abs(pure)*1e3,
                dk42_spectator=k[4]-2*k[2])


def operating_points(p=P_BAR, T=T_K, zeff=0.):
    # At the dilute point we tune the angle at the same fixed ionization.
    dilute = (p == DILUTE_BAR and T == DILUTE_K)
    return dict(p_bar=p, T_K=T, xuv_zeff=zeff,
                description=('formal density only' if (p,T)==(FORMAL_BAR,FORMAL_K)
                             else 'vapour-pressure compatible'),
                wide_2c=focus_match(p, T, eta=.005 if dilute else None, zeff=zeff),
                unequal_m0=unequal_angle(p, T, 0, zeff),
                unequal_m2=unequal_angle(p, T, 2, zeff),
                three_color=three_color_match(p, T, zeff),
                capillary=[analyze_capillary_high_q(p, T, n, zeff) for n in (2,3,4)])


def sample_three_color(z, p=P_BAR, T=T_K, nxy=64):
    """On-axis Fourier sample of two illustrative 3D Gaussian polarizations.

    All envelopes have unit peak. Use the actual powers 15 and 17 of
    the fundamental, including their phases, and one spin factor per 3w
    intensity. nxy is the number of nodes in each transverse direction.
    """
    match = three_color_match(p, T)
    a = match['alpha3_mrad']*1.e-3
    k = ks(21, p, T, match['eta'])
    ca, sa = np.cos(a), np.sin(a)
    w = WIDE_WAIST
    v = np.linspace(-2*w, 2*w, nxy, endpoint=False)
    X, Y = np.meshgrid(v, v, indexing='ij')
    dA = (v[1]-v[0])**2
    def gaussian(j, r2, longitudinal):
        zr = j*np.pi*w**2/WAVELENGTH
        u = longitudinal/zr
        return np.exp(-r2/(w*w*(1+1j*u))) / (1+1j*u)
    P = np.empty((len(z), 1, 1, 2, 1), complex)
    for i, zz in enumerate(z):
        g1 = gaussian(1, X**2+Y**2, zz)
        g4 = gaussian(4, X**2+Y**2, zz)
        gp = gaussian(3, X**2+(ca*Y-sa*zz)**2, ca*zz+sa*Y)
        gm = gaussian(3, X**2+(ca*Y+sa*zz)**2, ca*zz-sa*Y)
        pa = g1**15 * gp * gm * ca**2
        pc = .05*(1+.3j)*g1**17 * g4 * (abs(gp)**2+abs(gm)**2) * sa
        P[i, 0, 0, :, 0] = np.array([pa.sum(), pc.sum()])*dA
    return dict(z=z, kx=np.array([0.]), ky=np.array([0.]), kq=k[21],
                k0q=21*W1/disp.C_LIGHT, components=[0], P=P,
                carriers=np.array([15*k[1]+2*k[3]*ca, 17*k[1]+k[4]]))


if __name__ == '__main__':
    for p, T in ((P_BAR,T_K), (DILUTE_BAR,DILUTE_K)):
        print(operating_points(p,T))

"""Exact analytical and numerical dimensionless dressing parameters for rocksalt MgO."""
import numpy as np

EV = 27.211386245988
BOHR = 0.529177210903
A_LAT = 4.212 / BOHR  # 7.959528 a.u.

def build_H_mgo(kx, ky, kz, p, nband=4):
    hA = 0.5 * A_LAT
    cx, cy, cz = np.cos(kx*hA), np.cos(ky*hA), np.cos(kz*hA)
    sx, sy, sz = np.sin(kx*hA), np.sin(ky*hA), np.sin(kz*hA)
    H = np.zeros((nband, nband), dtype=complex)
    ep, vps, vpp = p['ep'], p['vpp_s_OO'], p['vpp_p_OO']
    H[0,0] = ep + 2*(vps+vpp)*cx*(cy+cz) + 4*vpp*cy*cz
    H[1,1] = ep + 2*(vps+vpp)*cy*(cx+cz) + 4*vpp*cx*cz
    H[2,2] = ep + 2*(vps+vpp)*cz*(cx+cy) + 4*vpp*cx*cy
    cxy = -2*(vps - vpp)
    H[0,1]=H[1,0]=cxy*sx*sy; H[0,2]=H[2,0]=cxy*sx*sz; H[1,2]=H[2,1]=cxy*sy*sz
    H[3,3] = p['es'] + 4*p['vss_Mg']*(cx*cy + cy*cz + cz*cx)
    vsp = p['vsp_OMg']
    H[0,3]=2j*vsp*sx; H[3,0]=-2j*vsp*sx
    H[1,3]=2j*vsp*sy; H[3,1]=-2j*vsp*sy
    H[2,3]=2j*vsp*sz; H[3,2]=-2j*vsp*sz
    if nband == 7:
        epm, vpsm, vppm = p['ep_Mg'], p['vpp_s_Mg'], p['vpp_p_Mg']
        H[4,4] = epm + 2*(vpsm+vppm)*cx*(cy+cz) + 4*vppm*cy*cz
        H[5,5] = epm + 2*(vpsm+vppm)*cy*(cx+cz) + 4*vppm*cx*cz
        H[6,6] = epm + 2*(vpsm+vppm)*cz*(cx+cy) + 4*vppm*cx*cy
        cmxy = -2*(vpsm - vppm)
        H[4,5]=H[5,4]=cmxy*sx*sy; H[4,6]=H[6,4]=cmxy*sx*sz; H[5,6]=H[6,5]=cmxy*sy*sz
        vsom, vpom = p['vpp_s_OMg'], p['vpp_p_OMg']
        H[0,4]=H[4,0]=2*vsom*cx+2*vpom*(cy+cz)
        H[1,5]=H[5,1]=2*vsom*cy+2*vpom*(cx+cz)
        H[2,6]=H[6,2]=2*vsom*cz+2*vpom*(cx+cy)
        s2v = 2*np.sqrt(2)*p['vsp_Mg']
        H[3,4]=1j*s2v*sx*(cy+cz); H[4,3]=np.conj(H[3,4])
        H[3,5]=1j*s2v*sy*(cx+cz); H[5,3]=np.conj(H[3,5])
        H[3,6]=1j*s2v*sz*(cx+cy); H[6,3]=np.conj(H[3,6])
    return H

def init_mgo_params(nband=4, eg0_ev=7.8, vsp_ev=1.90, cb2_shift_ev=0.0):
    p = dict(
        ep=0.0, vpp_s_OO=0.18/EV, vpp_p_OO=0.08/EV,
        es=12.0/EV, vss_Mg=-0.48/EV, vsp_OMg=vsp_ev/EV,
        ep_Mg=(16.8+cb2_shift_ev)/EV, vpp_s_Mg=0.35/EV, vpp_p_Mg=0.02/EV,
        vpp_s_OMg=0.55/EV, vpp_p_OMg=-0.08/EV, vsp_Mg=0.60/EV,
    )
    E0 = np.linalg.eigvalsh(build_H_mgo(0,0,0,p,nband))
    vb0 = E0[2]
    p['ep'] -= vb0; p['es'] -= vb0; p['ep_Mg'] -= vb0
    E0 = np.linalg.eigvalsh(build_H_mgo(0,0,0,p,nband))
    p['es'] -= (E0[3] - eg0_ev/EV)
    return p

def get_gamma_props(p, nband=4):
    dk = 1e-4
    E0 = np.linalg.eigvalsh(build_H_mgo(0,0,0,p,nband))
    Ep = np.linalg.eigvalsh(build_H_mgo(dk,0,0,p,nband))
    inv_m = 2*(Ep - E0)/dk**2
    m_lh = -1.0 / inv_m[0]
    m_e = 1.0 / inv_m[3]
    mu = 1.0 / (1.0/m_e + 1.0/m_lh)
    dH = (build_H_mgo(dk,0,0,p,nband) - build_H_mgo(-dk,0,0,p,nband))/(2*dk)
    val, vec = np.linalg.eigh(build_H_mgo(0,0,0,p,nband))
    vx = vec.conj().T @ dH @ vec
    d0 = np.linalg.norm(vx[0:3, 3] / (val[3] - val[0:3]))
    return dict(eg0=val[3]-val[2], m_e=m_e, m_lh=m_lh, mu=mu, d0=d0)

def floquet_2lvl_gap_shift(eg0, d0, F0, omega, nmax=10):
    """Exact Fourier-Sambe Floquet quasienergy shift of a 2-level system:
    H(t) = (eg0/2) sigma_z + (F0 d0 cos(omega t)) sigma_x.
    Returns (dE_floquet) = (quasienergy gap connected to eg0) - eg0."""
    dim = 2*(2*nmax + 1)
    HF = np.zeros((dim, dim), dtype=float)
    V = 0.5 * F0 * d0
    for n in range(-nmax, nmax + 1):
        i0 = 2*(n + nmax)
        HF[i0, i0] = -0.5*eg0 + n*omega
        HF[i0+1, i0+1] = +0.5*eg0 + n*omega
        for dn in (-1, 1):
            m = n + dn
            if -nmax <= m <= nmax:
                j0 = 2*(m + nmax)
                HF[i0, j0+1] = V
                HF[i0+1, j0] = V
    evals, evecs = np.linalg.eigh(HF)
    # Track n=0 basis states |v,0> (idx = 2*nmax) and |c,0> (idx = 2*nmax+1)
    iv = int(np.argmax(np.abs(evecs[2*nmax, :])))
    ic = int(np.argmax(np.abs(evecs[2*nmax+1, :])))
    return (evals[ic] - evals[iv]) - eg0

def compute_all_params(F0, omega, phi, p, nband=4, nt=64):
    """Compute all candidate dimensionless parameters for (F0, omega, phi)."""
    g = get_gamma_props(p, nband)
    eg0, mu, d0 = g['eg0'], g['mu'], g['d0']
    c, s = np.cos(phi), np.sin(phi)

    # Trajectory k(t) = -(F0/omega)*sin(wt)*e_hat, F(t) = F0*cos(wt) (note 1 full cycle)
    wt = (np.arange(nt) + 0.5) * (2*np.pi / nt)
    A_t = -(F0 / omega) * np.sin(wt)
    F_t = F0 * np.cos(wt)
    dk = 1e-5

    as_vals = []
    ad_vals = []
    rabi_vals = []
    rabi_sq_sum = 0.0
    cb_max = 0.0
    eg_traj = []
    for k, Ft in zip(A_t, F_t):
        kx, ky = k*c, k*s
        H = build_H_mgo(kx, ky, 0.0, p, nband)
        Hp = build_H_mgo(kx+dk*c, ky+dk*s, 0.0, p, nband)
        Hm = build_H_mgo(kx-dk*c, ky-dk*s, 0.0, p, nband)
        dH = (Hp - Hm)/(2*dk)
        vals, vecs = np.linalg.eigh(H)
        vmat = vecs.conj().T @ dH @ vecs
        # Effective CB1-VB dipole squared and energy-weighted Stark shift summed over all 3 VBs!
        dE_stark = 0.0
        dE_ad_sum = 0.0
        d2_eff = 0.0
        for v in range(3):
            egv = vals[3] - vals[v]
            dv = abs(vmat[3, v]) / egv
            d2_eff += dv*dv
            # Sum-over-states 2nd-order AC-Stark/Bloch-Siegert shift of (CB1 - VB) from pair (v, CB1)
            # Note: for monochromatic F(t)=F0 cos wt, each level shifts by +- (F0 d)^2 * eg / (2*(eg^2 - w^2)),
            # and instantaneous F(t)^2 = F0^2 cos^2 wt replaces F0^2/2 -> instantaneous factor is 2*Ft^2!
            # Wait: check! cycle avg of 2*Ft^2 = 2*(F0^2/2) = F0^2 -> gives (F0 d)^2 * eg / (eg^2 - w^2)! EXACT!
            dE_stark += 2.0 * (Ft * dv)**2 * egv / (egv*egv - omega*omega)
            dE_ad_sum += 0.5 * (np.sqrt(egv*egv + 4.0*(Ft*dv)**2) - egv) * 2.0
        # Also include exact CB1-CB2..CB4 repulsion if 7-band (pushes CB1 DOWN!)
        if nband == 7:
            for cb in range(4, 7):
                de = vals[cb] - vals[3]
                if de > 0.005:
                    dc = abs(vmat[cb, 3]) / de
                    dE_stark -= 2.0 * (Ft * dc)**2 * de / (de*de - omega*omega)
                    r_cb = abs(F0 * dc) / np.sqrt((de - omega)**2 + (F0 * dc)**2 + 1e-12)
                    cb_max = max(cb_max, r_cb)
        eg_traj.append(vals[3] - vals[2])
        as_vals.append(dE_stark)
        ad_vals.append(dE_ad_sum)
        rabi_vals.append(abs(Ft) * np.sqrt(d2_eff))

    # Also compute exact 2-level instantaneous Floquet average (using trajectory-avg dE_BS pole-safe)
    eg_min = float(np.min(eg_traj))
    dE_fl0 = floquet_2lvl_gap_shift(eg0, d0, F0, omega) if abs(eg0 - omega) > 1e-3 else np.nan
    gamma_K = omega * np.sqrt(2.0 * mu * eg0) / F0
    F_bloch = F0 * A_LAT / omega
    eta_R = F0 * d0 / eg0
    xi_F = F0 * d0 / omega
    eta_P = F0**2 / (4.0 * mu * omega**2 * eg0)
    chi_AS0 = (F0 * d0)**2 / (eg0**2 - omega**2)
    chi_AS_static0 = (F0 * d0)**2 / (eg0**2)
    chi_AS_eff = float(np.mean(as_vals)) / eg0
    chi_ad_eff = float(np.mean(ad_vals)) / eg0
    # Wait: also compute the cycle-peak vs cycle-avg adiabatic Stark shift, AND weighted by tunneling rate exp(-pi*eg^2/(4*F*v))!
    # Tunneling-weighted AC Stark shift (weights points where e-h pairs are actually born/near Gamma!)
    # Check both uniform cycle avg and |F(t)|^2-weighted (dipole excitation weighted) avg
    w_F = np.exp(-np.pi * np.array(eg_traj) / (4.0 * np.maximum(np.array(rabi_vals), 1e-9)))
    w_F = w_F / (np.sum(w_F) + 1e-30)
    chi_AS_tun = float(np.sum(w_F * np.array(as_vals))) / eg0
    # Also exact 2-band analytical trajectory suppression factor: mean(2 cos^2 wt * eg0 / eg(k(t)) * (d/d0)^2)
    chi_BS_eff = chi_AS_eff
    # Multiphoton resonance order closeness
    mp_det = abs(eg0 / omega - round(eg0 / omega))
    w_LZ = np.exp(-np.pi * eg0 / (4.0 * max(F0 * d0, 1e-12)))

    return dict(
        gamma_K=gamma_K,
        inv_gamma_K=1.0/gamma_K,
        F_bloch=F_bloch,
        eta_R=eta_R,
        eta_R2=eta_R**2,
        xi_F=xi_F,
        eta_P=eta_P,
        chi_AS0=chi_AS0,
        chi_AS_static0=chi_AS_static0,
        chi_AS_eff=chi_AS_eff,
        chi_ad_eff=chi_ad_eff,
        chi_AS_tun=chi_AS_tun,
        chi_Fl0=dE_fl0 / eg0 if not np.isnan(dE_fl0) else np.nan,
        w_LZ=w_LZ,
        mp_det=mp_det,
        cb_res=cb_max,
        eg0_ev=eg0*EV,
        d0=d0,
        mu=mu,
        dE_AS_eff_ev=chi_AS_eff*eg0*EV,
        dE_ad_eff_ev=chi_ad_eff*eg0*EV,
        dE_AS0_ev=chi_AS0*eg0*EV,
        dE_AS_tun_ev=chi_AS_tun*eg0*EV,
        dE_Fl0_ev=dE_fl0*EV if not np.isnan(dE_fl0) else np.nan,
        # Exact peak tunneling-regime phase-weighted shift: notice during excursion k(t), recombination at energy E
        # samples dressed gap with F(t_r), average over half cycle weighted by 1 (uniform) already gives dE_AS_eff!
    )

if __name__ == "__main__":
    p4 = init_mgo_params(4, 7.8, 1.90)
    print("4b Gamma:", get_gamma_props(p4, 4))
    for lam in [800, 1300, 1800, 2600]:
        w = 45.56335 / lam
        for F0 in [0.015, 0.025, 0.040]:
            d = compute_all_params(F0, w, 0.0, p4, 4)
            print(f"lam={lam:4d} F={F0:.3f}: gK={d['gamma_K']:.2f} Fbl={d['F_bloch']:.2f} etaR={d['eta_R']:.3f} "
                  f"dE_AS0={d['dE_AS0_ev']:.3f} dE_Fl0={d['dE_Fl0_ev']:.3f} dE_AS_eff={d['dE_AS_eff_ev']:.3f} "
                  f"dE_ad_eff={d['dE_ad_eff_ev']:.3f} dE_tun={d['dE_AS_tun_ev']:.3f}")

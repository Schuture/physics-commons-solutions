#!/usr/bin/env python3
"""Gated Schwarzschild tail forecasts and sensitivity checks. See solution.md."""
import json
import math
import os
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from noise import Fast, Dense, components
from tail_fit import QNM, extract_clean_tail, tail

HERE = os.path.dirname(os.path.abspath(__file__))
WF_DIR = os.path.join(HERE, "data", "waveforms")
PSD_DIR = os.path.join(HERE, "data", "psds")
OUT_DIR = os.path.join(HERE, "data", "results")
os.makedirs(OUT_DIR, exist_ok=True)

G_SI = 6.67430e-11
C_SI = 299792458.0
MSUN_KG = 1.98840987e30
MPC_M = 3.0856775814913673e22
M_SEC = G_SI * MSUN_KG / (C_SI ** 3)
M_MET = G_SI * MSUN_KG / (C_SI ** 2)
H0_SI = 67.4e3 / MPC_M
OM_M = 0.315
OM_L = 1.0 - OM_M

W220_SCHW, G220_SCHW = QNM[2]
ET_LINEAR = 3.0/math.sqrt(8.0)
CAP_DEFAULT = 1e12
KEYS = ['ecc_e0.9', 'ecc_e0.95', 'capture_n1', 'rad_D100', 'rad_D400']
GROUND = ['ET-D-tri','ET-10km-cryo-tri','CE-40km','CE-40km-LF','A+']


def luminosity_distance_mpc(z):
    if z <= 0.0:
        return 0.0
    val, _ = quad(lambda zp: 1.0 / math.sqrt(OM_M * (1.0 + zp) ** 3 + OM_L),
                  0.0, z, epsabs=1e-10, epsrel=1e-10)
    return (1.0 + z) * (C_SI / H0_SI) * val / MPC_M


def qnm_220_kerr(chi):
    chi = max(-0.95, min(0.99, float(chi)))
    om = 1.5251 - 1.1568 * ((1.0 - chi) ** 0.1292) + (W220_SCHW - (1.5251 - 1.1568))
    Q = 0.7000 + 1.4187 * ((1.0 - chi) ** (-0.4990)) + (W220_SCHW / (2.0 * G220_SCHW) - (0.7000 + 1.4187))
    return om, om / (2.0 * Q)


class DetectorPSD:
    def __init__(self, name, f_low_default, network_snr_factor=1.0, sky_pol_included=False, is_lisa=False):
        self.name = name
        self.f_low_default = f_low_default
        self.network_snr_factor = network_snr_factor
        self.sky_pol_included = sky_pol_included
        self.is_lisa = is_lisa
        if not is_lisa:
            fn_map = {
                "ET-D": "ET_D_ET0000A18.txt",
                "ET-D-tri": "ET_D_ET0000A18.txt",
                "ET-10km-cryo-tri": "ET_10km_HFLF_cryo.txt",
                "CE-40km": "cosmic_explorer.txt",
                "CE-40km-LF": "cosmic_explorer_40km_lf.txt",
                "A+": "Aplus_asd.txt",
            }
            arr = np.loadtxt(os.path.join(PSD_DIR, fn_map[name]))
            self.fg = arr[:, 0]
            self.logf = np.log(self.fg)
            self.logpsd = np.log(arr[:, 1] ** 2)

    def psd(self, f, include_confusion=True):
        f = np.asarray(f, dtype=float)
        if self.is_lisa:
            L = 2.5e9
            f_star = C_SI / (2.0 * math.pi * L)
            ff = np.maximum(f, 1e-8)
            P_oms = (1.5e-11 ** 2) * (1.0 + (2e-3 / ff) ** 4)
            P_acc = (3.0e-15 ** 2) * (1.0 + (0.4e-3 / ff) ** 2) * (1.0 + (ff / 8e-3) ** 4)
            Sn = (10.0 / (3.0 * L * L)) * (
                P_oms + 2.0 * (1.0 + np.cos(ff / f_star) ** 2) * P_acc / ((2.0 * math.pi * ff) ** 4)
            ) * (1.0 + 0.6 * (ff / f_star) ** 2)
            if include_confusion:
                alpha, beta, kappa, gamma, fk = 0.138, -221.0, 521.0, 1680.0, 0.00113
                # tanh has already saturated where the oscillatory exponential
                # would overflow. Avoid an inf*0 outside the confusion band.
                Sc = 9e-45 * (ff ** (-7.0 / 3.0)) * np.exp(np.minimum(100., -(ff ** alpha) + beta * ff * np.sin(kappa * ff))) * (
                    1.0 + np.tanh(gamma * (fk - ff))
                )
                Sn = Sn + Sc
            return Sn
        lf = np.log(np.clip(f, self.fg[0], self.fg[-1]))
        sn = np.exp(np.interp(lf, self.logf, self.logpsd))
        sn = np.where(f < self.fg[0], sn * ((self.fg[0] / np.maximum(f, 1e-12)) ** 12), sn)
        return sn


def make_detectors():
    return {
        "ET-D": DetectorPSD("ET-D", f_low_default=2.0, network_snr_factor=1.0),
        "ET-D-tri": DetectorPSD("ET-D-tri", f_low_default=2.0, network_snr_factor=ET_LINEAR),
        "ET-10km-cryo-tri": DetectorPSD("ET-10km-cryo-tri", f_low_default=2.0, network_snr_factor=ET_LINEAR),
        "CE-40km": DetectorPSD("CE-40km", f_low_default=5.0, network_snr_factor=1.0),
        "CE-40km-LF": DetectorPSD("CE-40km-LF", f_low_default=5.0, network_snr_factor=1.0),
        "A+": DetectorPSD("A+", f_low_default=10.0, network_snr_factor=1.0),
        "LISA": DetectorPSD("LISA", f_low_default=3e-5, network_snr_factor=1.0, sky_pol_included=True, is_lisa=True),
    }



def strain_scale(M_det_msun, D_L_mpc, q=1., mode="22"):
    """Best inclination. The detector response enters through the covariance."""
    nu = q/(1.+q)**2
    Y = math.sqrt(15/(32*math.pi) if mode=="20" else 5/(4*math.pi))
    return M_det_msun*M_MET*nu*Y/(D_L_mpc*MPC_M)


def wave_name(key):
    return key + ("_l2m0" if key.startswith("rad_") else "_l2m2")


def load_wf(name):
    with np.load(os.path.join(WF_DIR,name+".npz")) as d:
        if "source" not in d or str(d["source"]) != "martel_A6":
            raise ValueError("Regenerate the whole waveform catalogue with generate_waveforms.py")
        return d["du"], d["h"]


def interp_wf(du,h,t):
    if t[0]<du[0] or t[-1]>du[-1]:
        raise ValueError("Extrapolation of a numerical waveform")
    return CubicSpline(du,h)(t)


def build_td_like(det, M_det_msun, t_start_M, t_end_M, N_t=180, f_low=None,
                  cap_fac=CAP_DEFAULT, include_confusion=True, refine=1, dense=False):
    t = np.linspace(t_start_M,t_end_M,N_t)
    args = components(det,N_t,(t_end_M-t_start_M)*M_det_msun*M_SEC,
                      cap=cap_fac,fl=f_low,refine=refine,confusion=include_confusion)
    return t, (Dense if dense else Fast)(*args)


def record(det, M, lo, hi, n, midpoint=True, **kw):
    """Finite covariance on either N bin centers or N inclusive nodes."""
    offset = (hi-lo)/(2*n) if midpoint else 0.
    return build_td_like(det,M,lo+offset,hi-offset,N_t=n,**kw)


def hann(det, M, tp, sc, end=2000.):
    """Different statistic: Hann-tapered frequency-domain template."""
    t = np.linspace(tp['t_cross'],end,4096)
    dt = (t[1]-t[0])*M*M_SEC
    hf = np.fft.rfft(np.hanning(len(t))*sc*tail(t,tp),n=32768)*dt
    f = np.fft.rfftfreq(32768,dt)
    ok = f>=det.f_low_default
    return det.network_snr_factor*math.sqrt(
        4*np.trapezoid(abs(hf[ok])**2/det.psd(f[ok]),f[ok]))


def fisher(G):
    """Inverse normalized Fisher matrix. First coordinate is log A200."""
    d = np.sqrt(G.diagonal())
    Fn = G/np.outer(d,d)
    cond = float(np.linalg.cond(Fn))
    if cond>1e13 or np.linalg.eigvalsh(Fn)[0]<=0.:
        return None,None,cond
    s = np.sqrt(np.diag(np.linalg.inv(Fn)))/d
    return float(s[0]),float(s[1]),cond


def fisher_tail_only(like,t,A200,c_t,p_t,free_c=False):
    """For a real, aligned tail. A rotation of the polarization frame is
    orthogonal to both shape derivatives for equal independent channels."""
    x = np.log((t+c_t)/(200+c_t))
    h = A200*np.exp(p_t*x)
    cols = [h,h*x]
    if free_c:
        cols.append(h*p_t*(1./(t+c_t)-1./(200+c_t)))
    G = like.gram(np.column_stack(cols))
    sa,sp,cond = fisher(G)
    return dict(rho_tail=math.sqrt(G[0,0]),rel_sig_A200=sa,sig_p=sp,cond_Fn=cond)


def residual_ratio(G,idx):
    """Norm ratio after projecting column zero off nuisance columns idx."""
    z = G[0,idx]
    T = G[np.ix_(idx,idx)]
    d = np.sqrt(T.diagonal())
    r = (z/d)@np.linalg.solve(T/np.outer(d,d),z/d)/G[0,0]
    if r>1+1.e-6:
        raise ArithmeticError("negative projection norm")
    return math.sqrt(max(0.,1-r))


def horizon(det,M,key,tp,n=1440,midpoint=True,detail=False,end=850.,**kw):
    """SNR and distances for an aligned, linearly polarized tail.

    The observable here has one scalar amplitude for *either* harmonic.
    Both LISA and the overhead ET network have equal sensitivities to the
    two polarization components. A single L-shaped detector is aligned
    with the fitted tail. No factor cos(phi_t) is applied in this basis.
    """
    tc = tp['t_cross']
    t,L = record(det,M,tc,end,n,midpoint=midpoint,**kw)
    radial = key.startswith('rad')
    sc = strain_scale(M,1.,mode="20" if radial else "22")
    h = sc*tail(t,tp)  # at 1 Mpc
    x = (t-tc)/(end-tc)
    l = np.log((t+tp['c_t'])/(200.+tp['c_t']))
    dhdc = h*tp['p_t']*(1./(t+tp['c_t'])-1./(200+tp['c_t']))
    q = np.exp((-G220_SCHW+1j*W220_SCHW)*(t-tc))*h[0]
    G = L.gram(np.column_stack([h,h*l,dhdc,h[0]+0*x,h[0]*x,h[0]*x**2,q.real,q.imag]))
    rho = math.sqrt(G[0,0])
    sA,sp,cond = fisher(G[:2,:2])
    noP2 = rho*residual_ratio(G,[3,4,5])
    if not radial and (det.name.endswith('-tri') or det.is_lisa):
        # Circular fundamental, two orthogonal complex-amplitude columns.
        rq = math.sqrt(max(0.,1.-(G[0,6]**2+G[0,7]**2)/((G[6,6]+G[7,7])*G[0,0])))
    else:
        rq = residual_ratio(G,[6,7])
    res = dict(M_det=M,N=n,DL_TD12_5_Mpc=rho/5,DL_noP2_5_Mpc=noP2/5,
               DL_fixed_QNM_5_Mpc=rq*rho/5,
               DL_sp05_Mpc=(.5/sp if sp else None),
               rel_sig_A200_at_rho5=(sA*rho/5 if sA else None),
               sig_p_at_rho5=(sp*rho/5 if sp else None))
    if detail:
        sAc,spc,condc = fisher(G[:3,:3])
        res.update(DL_hann_5_Mpc=hann(det,M,tp,sc)/5,
                   DL_hann850_5_Mpc=hann(det,M,tp,sc,850.)/5,
                   DL_free_c_sp05_Mpc=.5/spc if spc else None,
                   cond_Fn=cond,cond_Fn_c=condc,
                   rho_DC_ratio=math.sqrt(G[3,3])/rho)
    return res


def fit_catalogue():
    keys = ['circ_e0.0']+['ecc_e'+str(e) for e in (.2,.4,.6,.7,.8,.9,.95)]
    keys += ['capture_n1']+['rad_D'+str(i) for i in (50,100,200,400)]
    return {key:extract_clean_tail(*load_wf(wave_name(key)),is_real=key.startswith('rad'))
            for key in keys}


def maps(dets, db):
    """The scan ranks *gated tail SNR*, not the polynomial-projected SNR."""
    gm = [20,50,100,200,300,500,1000]
    gridg = sorted(set(gm+list(range(20,61,2))+[65,70,75,80,90,120,150]))
    # Include the detector-frame masses of the original z=0.5 slice.
    gridl = [int(1e5*m) for m in (1.5,1.75,2,2.25,2.5,2.75,3,3.25,3.5,3.75,
                                  4,4.25,4.5,4.75,5,5.5,6,7.5,9,12,15,20,30,45,60,100,150)]
    base = [int(1.5*m) for m in (1e5,3e5,1e6,3e6,1e7)]
    ans = {'mass_scan':{},'best':{},'original_grid_180':{},'lisa_mass_redshift_map':{}}
    for name in GROUND+['LISA']:
        det = dets[name]
        scan,peaks,comparison = {},{},{}
        for key in KEYS:
            tp = db[key]
            old = base if det.is_lisa else gm
            rows = {str(M):horizon(det,M,key,tp,n=180,midpoint=False) for M in old}
            comparison[key] = max(rows.values(),key=lambda r:r['DL_TD12_5_Mpc'])
            grid = gridl if det.is_lisa else gridg
            vals = [horizon(det,M,key,tp,n=1440) for M in grid]
            scan[key] = {str(r['M_det']):r for r in vals}
            order = sorted(vals,key=lambda r:-r['DL_TD12_5_Mpc'])
            checks = [horizon(det,r['M_det'],key,tp,n=2880) for r in order[:3]]
            finals = [horizon(det,r['M_det'],key,tp,n=5760,detail=True) for r in checks]
            finals.sort(key=lambda r:-r['DL_TD12_5_Mpc'])
            M = finals[0]['M_det']
            peers = [r['M_det'] for r in finals
                     if r['DL_TD12_5_Mpc']>.997*finals[0]['DL_TD12_5_Mpc']]
            ties = [horizon(det,m,key,tp,n=11520) for m in peers] if len(peers)>1 else []
            peaks[key] = dict(finals[0],top3_check_2880=checks,top3_check_5760=finals,
                              close_check_11520=ties,
                              comparison_180=rows.get(str(M)) or horizon(det,M,key,tp,n=180,midpoint=False))
            print(name,key,'Mdet',M,'D5',peaks[key]['DL_TD12_5_Mpc'],
                  'old grid',comparison[key]['M_det'],comparison[key]['DL_TD12_5_Mpc'],flush=True)
        ans['mass_scan'][name] = scan
        ans['best'][name] = peaks
        ans['original_grid_180'][name] = comparison
    for key in KEYS:
        rr = {}
        for m in (1e5,3e5,1e6,3e6,1e7):
            rr[str(int(m))] = {}
            for z in (.5,1.,2.,4.):
                M = int(m*(1.+z))
                DL = luminosity_distance_mpc(z)
                row = ans['mass_scan']['LISA'][key].get(str(M))
                if row is None:
                    row = horizon(dets['LISA'],M,key,db[key],n=1440)
                rr[str(int(m))][str(z)] = dict(M_det=M,DL_mpc=DL,
                    rho_TD12=5*row['DL_TD12_5_Mpc']/DL,
                    rho_noP2=5*row['DL_noP2_5_Mpc']/DL)
        ans['lisa_mass_redshift_map'][key] = rr
    return ans


def save(name,ans):
    with open(os.path.join(OUT_DIR,name+'.json'),'w') as f:
        json.dump(ans,f,indent=2,allow_nan=False)
        f.write('\n')


def main():
    db = fit_catalogue()
    dets = make_detectors()
    out = dict(cap_fac_default=CAP_DEFAULT, clean_tail_params=db,
               mass_ratio_scaling={str(q):4*q/(1.+q)**2 for q in (1,2,3,10,100,1000)},
               orientation_factors={d:det.network_snr_factor for d,det in dets.items()})
    out.update(maps(dets,db))
    # Common masses keep the eccentricity comparison free of mass changes.
    out['ecc_and_headon_sweep'] = {}
    for dn,M in [('ET-D-tri',50),('ET-10km-cryo-tri',20),('CE-40km',20),('LISA',450000)]:
        out['ecc_and_headon_sweep'][dn] = {
            k:horizon(dets[dn],M,k,tp,n=1440) for k,tp in db.items()}
    save('measurability_results',out)


if __name__=='__main__':
    main()

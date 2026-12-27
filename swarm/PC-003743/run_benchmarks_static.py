"""Comprehensive static analysis & benchmark verification script for PC-003743.
Covers:
  1. Reproduction of 2308.16244 (2f PQM & PQMV), 2510.06712 (2f QM), 2504.18874 (2+1f PQMV)
  2. Exact 2+1f PQMV CEP computation from scratch (parametric hsl continuation driving
     lambda_soft(0,0) -> 0 to < 1e-2 MeV^2, plus soft-eigenvalue crossing profiles across
     muB_cep) — writes static_results.json and static mixing tables at dT = 0.0, 0.5, 5.0 MeV
  3. g_s and Proca w0_kinetic dependence, m_f500 sensitivity, mean-field vs mixing moat scan
  4. Exact 2f QMV (h=7.5, m_sig=480 and m_sig=600..700) & 2f PQMV phase structure,
     mixing-induced moat, and finite-momentum preemption analysis (incl. T_inst for m_sig=700)
  5. Complex-conjugate CK eigenvalue (disorder line) audit (log vs rtw_6)
  6. Exact Ward-identity & renormalization/3D-cutoff audit (incl. Lambda up to 2000 MeV)
  7. Exact static nB_nB (chi_B) finite-difference verification (2f & 2+1f)
"""
import os, sys, json, time, warnings
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np
from scipy import optimize
import pqmv_lib as pl
import polarization as pol
import static_analysis as sa
import check_ry_moat_cep as crm

pl.K_GRID, pl.MEAS = pl.make_k_quad(300.0, 256)

def find_cep_2f_poly(m2, mu_lo=400.0, mu_hi=1350.0, n_scan=20, T_min=30.0, T_max=200.0):
    mus = np.linspace(mu_lo, mu_hi, n_scan)
    prev = None; br = None
    def sweep_hyst(muB, Tlo, Thi, nT=29):
        Ts = np.linspace(Tlo, Thi, nT)
        xf = [85.0, 0.01, 0.02] + ([0.2] if m2.h_w > 0 else [])
        slf = []
        for T in Ts:
            y, err = m2.solve_eom(T, muB, xf)
            if err < 50.0 and y[0] > 0.1:
                xf = [y[0], y[1], y[2]] + ([y[3]] if m2.h_w > 0 else [])
            slf.append(y[0])
        xb = [8.0, 0.55, 0.60] + ([5.0] if m2.h_w > 0 else [])
        slb = []
        for T in Ts[::-1]:
            y, err = m2.solve_eom(T, muB, xb)
            if err < 50.0 and y[0] > 0.1:
                xb = [y[0], y[1], y[2]] + ([y[3]] if m2.h_w > 0 else [])
            slb.append(y[0])
        slb = slb[::-1]
        arr = np.abs(np.array(slf) - np.array(slb))
        return float(np.max(arr)), float(Ts[np.argmax(arr)])

    for mu in mus:
        d, Tm = sweep_hyst(mu, T_min, T_max, 33)
        if d > 2.0:
            if prev is not None:
                br = (prev, mu, Tm)
            break
        prev = mu
    if br is None:
        return None
    lo, hi, Tc = br
    for k in range(12):
        mid = 0.5 * (lo + hi)
        hw = max(5.0, 20.0 * 0.75**k)
        d, Tm = sweep_hyst(mid, max(T_min - 4.0, Tc - hw), min(T_max, Tc + hw), 25)
        if d > 0.6:
            hi = mid; Tc = Tm
        else:
            lo = mid
    Ts = np.linspace(max(T_min - 4.0, Tc - 6.0), min(T_max, Tc + 6.0), 41)
    xf = [55.0, 0.15, 0.20] + ([2.0] if m2.h_w > 0 else [])
    best = (1e99, Tc, None, None)
    for T in Ts:
        y, err = m2.solve_eom(T, lo, xf)
        if err < 50.0 and y[0] > 0.1:
            xf = [y[0], y[1], y[2]] + ([y[3]] if m2.h_w > 0 else [])
        _, H0 = m2.gamma2_4x4(0.0, 0.0, T, lo, y, gs=1.0)
        ev = np.linalg.eigvals(H0)
        mev = float(np.min(np.abs(ev)))
        if mev < best[0]:
            best = (mev, float(T), y.copy(), H0.copy())
    return dict(T_cep=best[1], muB_cep=float(lo), muB_hi=float(hi),
                y_cep=best[2].tolist(), min_abs_ev=best[0], H0=best[3])

def eval_2f_static_curve(m2, T, muB, y, ps, gs=1.0, vac_scheme='vs_msbar_o4', n_panel=32):
    g_un = []; g_mx = []; g_d3 = []; g_p4 = []
    prev_v = None
    for pv in ps:
        G2, _ = m2.gamma2_4x4(0.0, pv, T, muB, y, gs=gs, vac_scheme=vac_scheme, n_panel=n_panel)
        G2 = 0.5 * (G2 + G2.T)
        g_un.append(float(np.real(G2[0, 0])))
        ev, V = np.linalg.eig(G2)
        if prev_v is None:
            i_ = int(np.argmax(np.abs(V[0, :])))
        else:
            i_ = int(np.argmax([abs(np.vdot(prev_v, V[:, k])) for k in range(len(ev))]))
        prev_v = V[:, i_].copy()
        g_mx.append(float(np.real(ev[i_])))
        if m2.use_poly and m2.h_w > 0:
            evd = np.linalg.eigvals(G2[np.ix_([0,1],[0,1])])
            evp = np.linalg.eigvals(G2[np.ix_([0,2,3],[0,2,3])])
            g_d3.append(float(np.min(np.real(evd))))
            g_p4.append(float(np.min(np.real(evp))))
    g_un = np.array(g_un); g_mx = np.array(g_mx)
    mk = ps <= 45.0
    Zu = float(np.polyfit(ps[mk]**2, g_un[mk], 2)[1])
    Zm = float(np.polyfit(ps[mk]**2, g_mx[mk], 2)[1])
    iu = int(np.argmin(g_un)); im = int(np.argmin(g_mx))
    out = dict(
        ml=float(0.5 * m2.h * y[0]),
        Zu=Zu, pM_u=float(ps[iu]), l0_u=float(g_un[0]), lmin_u=float(g_un[iu]),
        dM_u=float((g_un[0]-g_un[iu])/max(abs(g_un[0]),1.0)) if iu > 0 else 0.0,
        Zm=Zm, pM_m=float(ps[im]), l0_m=float(g_mx[0]), lmin_m=float(g_mx[im]),
        dM_m=float((g_mx[0]-g_mx[im])/max(abs(g_mx[0]),1.0)) if im > 0 else 0.0,
        dZ=float(Zm - Zu),
        fp_instab=bool(g_mx[im] <= 0.0 and im > 0),
        fp_instab_u=bool(g_un[iu] <= 0.0 and iu > 0),
        ps=ps.tolist(), g_un=g_un.tolist(), g_mx=g_mx.tolist(),
    )
    if g_d3:
        g_d3 = np.array(g_d3); g_p4 = np.array(g_p4)
        out['Z_dens'] = float(np.polyfit(ps[mk]**2, g_d3[mk], 2)[1])
        out['Z_poly'] = float(np.polyfit(ps[mk]**2, g_p4[mk], 2)[1])
    return out

def main():
    t0 = time.time()
    out = {}
    ps = np.concatenate([[0.0, 5.0, 10.0, 20.0, 30.0, 40.0], np.linspace(50.0, 650.0, 61)])

    # ------------------------------------------------------------------
    # 1. Benchmark: 2308.16244 (2f PQMV) & 2510.06712 (2f QM)
    # ------------------------------------------------------------------
    print("=== [1] Benchmarks: 2308.16244 (2f PQMV) & 2510.06712 (2f QM) ===", flush=True)
    bench = {}
    for label, kw, poly_br in [
        ("2308_PQMV_rtw3", dict(f_pi=93.3, m_pi=138.0, m_sig=477.7, h=6.431, h_w=1.0, use_poly=True, pot='rtw_3', T0=270.0, use_vac_pot=True), (890.0, 920.0, 60.0)),
        ("2308_PQMV_log",  dict(f_pi=93.3, m_pi=138.0, m_sig=477.7, h=6.431, h_w=1.0, use_poly=True, pot='log',   T0=270.0, use_vac_pot=True), (895.0, 935.0, 50.0)),
        ("2510_QM_h6.5",   dict(f_pi=92.0, m_pi=136.0, m_sig=480.0, h=6.5,   h_w=0.0, use_poly=False, use_vac_pot=True), None),
    ]:
        m2 = crm.PQMV2f(**kw)
        if not kw.get('use_poly'):
            c = crm.find_cep_exact_2f_qmv(m2, T_lo=5.0, T_hi=80.0)
        else:
            c = crm.find_cep_exact_2f_poly(m2, poly_br[0], poly_br[1], poly_br[2], gs=1.0)
        if c is None:
            print(f"  {label:24s}: no CEP found", flush=True)
            bench[label] = None
            continue
        H0 = c['H0']
        ev, V = np.linalg.eig(H0)
        i_soft = int(np.argmin(np.abs(ev)))
        v = V[:, i_soft]
        v_norm = (np.abs(v) / np.sum(np.abs(v))).tolist()
        print(f"  {label:24s}: CEP=({c['T_cep']:5.2f}, {c['muB_cep']:6.2f}) | min|ev|={c['min_abs_ev']:.1f} | "
              f"ev={np.round(np.real(ev),0)} | soft |v|={np.round(v_norm, 3)} | H0[0,0]={H0[0,0].real:.0f}", flush=True)
        cx_mu = []
        if kw.get('use_poly'):
            for mu_t in np.linspace(150.0, 850.0, 15):
                yt, errt = m2.solve_eom(c['T_cep'], mu_t, c['y_cep'])
                if errt < 50.0:
                    _, Ht = m2.gamma2_4x4(0.0, 0.0, c['T_cep'], mu_t, yt, gs=1.0)
                    evt = np.linalg.eigvals(Ht)
                    if np.any(np.abs(np.imag(evt)) > 1.0):
                        cx_mu.append(float(mu_t))
        bench[label] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'], min_abs_ev=c['min_abs_ev'],
                            H0_sl=float(np.real(H0[0,0])), ev_re=np.real(ev).tolist(),
                            soft_v_abs_norm=v_norm, complex_muB_at_Tcep=cx_mu)
    out['benchmarks'] = bench

    # ------------------------------------------------------------------
    # 2. Exact 2+1f PQMV CEPs from scratch (driving lambda_soft -> 0!) + static_results.json
    # ------------------------------------------------------------------
    print("\n=== [2] Exact 2+1f PQMV CEPs (parametric hsl continuation, gs=1.954) ===", flush=True)
    cep_specs = [
        ('0.0', 0.0, (610.0, 628.0), 112.0),
        ('0.5', 0.5, (624.0, 640.0), 110.5),
        ('1.0', 1.0, (660.0, 678.0), 106.0),
        ('1.5', 1.5, (715.0, 735.0),  98.3),
        ('2.0', 2.0, (785.0, 804.0),  86.8),
    ]
    sr_new = {'ceps': {}, 'cep_profiles': {}}
    t21 = {}
    for hw_s, hw, mu_br, T_g in cep_specs:
        mod = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww')
        c = sa.find_cep_precise(mod, mu_br, T_g, gs=1.954, n_bisect=24)
        H_cep = c['H']
        ev_c, V_c = np.linalg.eig(H_cep)
        isft_c = int(np.argmin(np.abs(ev_c)))
        vnorm_c = (np.abs(V_c[:, isft_c]) / np.sum(np.abs(V_c[:, isft_c]))).tolist()

        # Soft-eigenvalue vanishing profile across muB_cep (for verification table & Fig 1a!)
        dmus = [-10.0, -5.0, -2.0, -0.5, 0.0, +0.5, +2.0, +5.0]
        prof = []
        for dm in dmus:
            mu_p = c['muB_cep'] + dm
            rp = sa.min_soft_ev_at_muB(mod, mu_p, c['T_cep'], gs=1.954)
            prof.append(dict(dmuB=dm, muB=float(mu_p), T=float(rp['T']),
                             hsl=float(rp['hsl']), min_ev=float(rp['min_ev'])))
        sr_new['cep_profiles'][hw_s] = prof
        sr_new['ceps'][hw_s] = dict(
            T_cep=c['T_cep'], muB_cep=c['muB_cep'], muB_hi=c['muB_hi'],
            y_cep=c['y_cep'].tolist(), a3=c['a3'], a8i=c['a8i'], in_haar=c['in_haar'],
            H_sl_sl=float(np.real(H_cep[0, 0])), H_ss_ss=float(np.real(H_cep[1, 1])),
            H_w0_w0=float(np.real(H_cep[2, 2])), H_a3_a3=float(np.real(H_cep[3, 3])),
            H_a8_a8=float(np.real(H_cep[4, 4])),
            H_sl_w0_im=float(np.imag(H_cep[0, 2])), H_sl_a3_re=float(np.real(H_cep[0, 3])),
            H_sl_a8_im=float(np.imag(H_cep[0, 4])),
            min_abs_ev=c['min_abs_ev'], min_re_ev=c['min_re_ev'],
            max_dTds=c['max_dTds'], eom_err=c['eom_err'],
            v_soft_abs_norm=vnorm_c,
        )
        print(f"  hw={hw_s}: EXACT CEP=({c['T_cep']:7.3f}, {c['muB_cep']:7.3f}) s={c['y_cep'][0]:6.3f} | "
              f"min_re_ev={c['min_re_ev']:+.4f} (ev[-2]={prof[2]['min_ev']:+.1f}, ev[+2]={prof[6]['min_ev']:+.1f}) | "
              f"H0_sl={np.real(H_cep[0,0]):.0f}", flush=True)

        # Static mixing curves at dT = 0.0 (exact CEP!), 0.5, 5.0 MeV
        t21[hw_s] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'],
                         min_re_ev_cep=c['min_re_ev'], min_abs_ev_cep=c['min_abs_ev'],
                         cep_profile=prof, rows={})
        for dT in [0.0, 0.5, 5.0]:
            Tpt = c['T_cep'] + dT; muB = c['muB_cep']
            if dT == 0.0:
                ypt = c['y_cep']
            else:
                ypt = mod.solve_eom(Tpt, muB, init=c['y_cep'], multi_start=True)['y']
            summ, _ = sa.static_subsystems_curve(mod, Tpt, muB, ypt, ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
            H0, a3, a8i, ih = mod.static_hessian_5x5(Tpt, muB, ypt, gs=1.954)
            ev, V = np.linalg.eig(H0)
            isft = int(np.argmin(np.real(ev)))
            vnorm = (np.abs(V[:, isft]) / np.sum(np.abs(V[:, isft]))).tolist()
            t21[hw_s]['rows'][str(dT)] = dict(
                T=float(Tpt), muB=float(muB), ml=float(0.5*mod.gm*ypt[0]), ms=float(mod.gm/np.sqrt(2)*ypt[1]),
                phi=float(ypt[2]), phib=float(ypt[3]), w0_im=float(ypt[4]), in_haar=bool(ih),
                soft_v_abs_norm=vnorm, subs=summ,
            )
            if dT in (0.0, 0.5):
                u = summ['unmix_sl']; d3 = summ['density_3x3']; p4 = summ['poly_4x4']; f5 = summ['full_5x5']
                print(f"    dT={dT:3.1f} ml={0.5*mod.gm*ypt[0]:5.1f} | "
                      f"Z[u={u['Z_perp']:+.3f}, d3={d3['Z_perp']:+.3f}, p4={p4['Z_perp']:+.3f}, f5={f5['Z_perp']:+.3f}, pi={summ['unmix_pi']['Z_perp']:+.3f}] | "
                      f"lam0={f5['lam0']:7.1f} vs H0_sl={u['lam0']:7.1f}", flush=True)

    # Save freshly computed static_results.json!
    with open(os.path.join(HERE, 'static_results.json'), 'w') as f:
        json.dump(sr_new, f, indent=2)
    out['pqmv21_vs_o4'] = t21

    # ------------------------------------------------------------------
    # 3. g_s, Proca w0_kinetic, m_f500, and mean-field vs mixing moat scan
    # ------------------------------------------------------------------
    print("\n=== [3] g_s, Proca w0_kinetic, m_f500, and mean-field vs mixing moat scan ===", flush=True)
    c2 = sr_new['ceps']['2.0']; mod2 = pl.PQMV21(m_f500=475, h_w=2.0, pot='log', T0_mode='sww')
    y2 = mod2.solve_eom(c2['T_cep'] + 0.5, c2['muB_cep'], init=c2['y_cep'], multi_start=True)['y']
    gs_sweep = {}
    for gs in [0.5, 1.0, 1.954, 3.0]:
        for wk in [False, True]:
            summ, curve = sa.static_subsystems_curve(mod2, c2['T_cep'] + 0.5, c2['muB_cep'], y2, ps,
                                                     gs=gs, vac_scheme='vs_msbar_o4', w0_kinetic=wk, n_panel=32)
            key = f"gs={gs}_wk={int(wk)}"
            gs_sweep[key] = dict(unmix=summ['unmix_sl'], dens3=summ['density_3x3'],
                                 poly4=summ['poly_4x4'], full5=summ['full_5x5'])
            if gs in [1.0, 1.954] and not wk:
                gs_sweep[key]['curves'] = {
                    'ps': ps.tolist(),
                    'unmix': curve['unmix_sl']['soft_re'].tolist(),
                    'dens3': curve['density_3x3']['soft_re'].tolist(),
                    'poly4': curve['poly_4x4']['soft_re'].tolist(),
                    'full5': curve['full_5x5']['soft_re'].tolist(),
                    'pi': curve['unmix_pi'].tolist(),
                }
            print(f"  {key:14s}: Z[u={summ['unmix_sl']['Z_perp']:+.3f}, d3={summ['density_3x3']['Z_perp']:+.3f}, "
                  f"p4={summ['poly_4x4']['Z_perp']:+.3f}, f5={summ['full_5x5']['Z_perp']:+.3f}]", flush=True)
    out['gs_w0kin_sweep'] = gs_sweep

    # Deep moat hw scan at T=60, muB=1000 MeV
    moat_hw = {}
    for hw in [0.0, 0.5, 1.0, 1.5, 2.0]:
        mm = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww')
        ym = mm.solve_eom(60.0, 1000.0, init=[10.0, 75.0, 0.35, 0.42, 4.0*hw], multi_start=True)['y']
        summ, _ = sa.static_subsystems_curve(mm, 60.0, 1000.0, ym, ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
        moat_hw[f"{hw:.1f}"] = dict(ml=float(0.5*mm.gm*ym[0]), mu_eff=float(1000.0/3 - hw*ym[4]),
                                    unmix=summ['unmix_sl'], dens3=summ['density_3x3'],
                                    poly4=summ['poly_4x4'], full5=summ['full_5x5'], pi=summ['unmix_pi'])
        print(f"  2+1f T=60 mu=1000 hw={hw:.1f}: ml={0.5*mm.gm*ym[0]:4.1f} mu_eff={1000/3-hw*ym[4]:5.1f} | "
              f"Z[u={summ['unmix_sl']['Z_perp']:+.3f}(pM={summ['unmix_sl']['p_M']:3.0f}), "
              f"f5={summ['full_5x5']['Z_perp']:+.3f}(pM={summ['full_5x5']['p_M']:3.0f},dM={summ['full_5x5']['d_M']:.4f})]", flush=True)
    out['moat_hw_scan_21f'] = moat_hw

    # m_f500 = 400, 475, 550 moat check at T=60, muB=1000, hw=0 & 1
    mf_scan = {}
    for mf in [400, 475, 550]:
        for hw in [0.0, 1.0]:
            mm = pl.PQMV21(m_f500=mf, h_w=hw, pot='log', T0_mode='sww')
            ym = mm.solve_eom(60.0, 1000.0, init=[10.0, 75.0, 0.35, 0.42, 4.0*hw], multi_start=True)['y']
            summ, _ = sa.static_subsystems_curve(mm, 60.0, 1000.0, ym, ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
            mf_scan[f"mf={mf}_hw={hw:.1f}"] = dict(ml=float(0.5*mm.gm*ym[0]), unmix=summ['unmix_sl'], full5=summ['full_5x5'])
    out['mf500_scan'] = mf_scan

    # Exact CEPs and Z_5^perp for Cao's other two parameter sets (m_f500=400 & 550 MeV)
    cao_mf_ceps = {}
    for mf, hw, br, Tg in [
        (400, 0.0, (440.0, 530.0), 125.0),
        (400, 1.0, (490.0, 570.0), 120.0),
        (400, 2.0, (590.0, 680.0), 108.0),
        (550, 0.0, (730.0, 820.0),  92.0),
        (550, 1.0, (790.0, 880.0),  84.0),
    ]:
        mm = pl.PQMV21(m_f500=mf, h_w=hw, pot='log', T0_mode='sww')
        cm = sa.find_cep_precise(mm, br, Tg, gs=1.954, n_bisect=20)
        y05 = mm.solve_eom(cm['T_cep'] + 0.5, cm['muB_cep'], init=cm['y_cep'], multi_start=True)['y']
        s0, _ = sa.static_subsystems_curve(mm, cm['T_cep'], cm['muB_cep'], cm['y_cep'], ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
        s05, _ = sa.static_subsystems_curve(mm, cm['T_cep'] + 0.5, cm['muB_cep'], y05, ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
        k_ = f"mf={mf}_hw={hw:.1f}"
        cao_mf_ceps[k_] = dict(T_cep=cm['T_cep'], muB_cep=cm['muB_cep'], min_re_ev=cm['min_re_ev'],
                               Z5_dT0=s0['full_5x5']['Z_perp'], Z_u_dT05=s05['unmix_sl']['Z_perp'],
                               Z5_dT05=s05['full_5x5']['Z_perp'], ml_dT05=float(0.5*mm.gm*y05[0]))
        print(f"  Cao {k_:13s}: CEP=({cm['T_cep']:6.2f},{cm['muB_cep']:6.2f}) min_ev={cm['min_re_ev']:+.4f} | Z5(0)={s0['full_5x5']['Z_perp']:+.3f}, Z5(0.5)={s05['full_5x5']['Z_perp']:+.3f}", flush=True)
    out['cao_mf_ceps'] = cao_mf_ceps

    # ------------------------------------------------------------------
    # 4. Exact 2f QMV (h=7.5, m_sig=480 & m_sig=600..700) + 2f PQMV scan
    # ------------------------------------------------------------------
    print("\n=== [4] Exact 2f QMV (m_sig=480 & m_sig=600..700) & 2f PQMV scan ===", flush=True)
    qmv_scan = {}
    for hw in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        m2 = crm.PQMV2f(h=7.5, m_sig=480.0, h_w=hw, use_poly=False, use_vac_pot=True)
        c = crm.find_cep_exact_2f_qmv(m2, T_lo=2.0, T_hi=80.0)
        Tpt = c['T_cep'] + 0.5; muB = c['muB_cep']
        ypt, _ = m2.solve_eom(Tpt, muB, [c['y_cep'][0]] + ([c['y_cep'][3]] if hw > 0 else []))
        st = eval_2f_static_curve(m2, Tpt, muB, ypt, ps, vac_scheme='vs_msbar_o4', n_panel=32)
        qmv_scan[f"hw={hw:.1f}"] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'], y_cep=c['y_cep'],
                                        min_re_ev_cep=c['min_re_ev'],
                                        dT05={k: v for k, v in st.items() if k not in ('ps', 'g_un', 'g_mx')})
        print(f"  2f QMV (m=480) hw={hw:.1f}: EXACT CEP=({c['T_cep']:5.2f},{c['muB_cep']:6.2f}) min_ev={c['min_re_ev']:+.1f} | "
              f"dT=0.5 ml={st['ml']:5.1f} Zu={st['Zu']:+.3f} -> Zm={st['Zm']:+.3f}(pM={st['pM_m']:3.0f},l0={st['l0_m']:+6.0f})", flush=True)
    # Mixing-induced moat points for m_sig=480, hw=2.5 (T=18 & T=6, muB=1050)
    m2_25 = crm.PQMV2f(h=7.5, m_sig=480.0, h_w=2.5, use_poly=False, use_vac_pot=True)
    for tag_m, Tt, mut in [('mim_hw2.5_T18_mu1050', 18.0, 1050.0), ('mim_hw2.5_T6_mu1050', 6.0, 1050.0)]:
        ym_, _ = m2_25.solve_eom(Tt, mut, [50.0, 15.0])
        isg, nmin = crm.check_global_min_2f(m2_25, Tt, mut, ym_)
        stm = eval_2f_static_curve(m2_25, Tt, mut, ym_, ps, vac_scheme='vs_msbar_o4', n_panel=32)
        stm['global_min'] = isg; stm['n_local_min'] = nmin
        qmv_scan[tag_m] = stm
        print(f"  2f QMV {tag_m} (glob={isg}): ml={stm['ml']:.1f} Zu={stm['Zu']:+.3f}(pM={stm['pM_u']:.0f}) -> "
              f"Zm={stm['Zm']:+.3f}(pM={stm['pM_m']:.0f},dM={stm['dM_m']:.4f}) dZ={stm['dZ']:+.3f}", flush=True)

    # Moat-CEP & mixing-induced preemption scan in 2f QMV (h=7.5, m_sig=600..700, hw=0 & 1.0)
    moat_cep_scan = {}
    for msig, hw in [(600.0, 1.0), (635.0, 1.0), (650.0, 1.0), (665.0, 1.0), (680.0, 1.0), (700.0, 0.0), (700.0, 1.0)]:
        m2 = crm.PQMV2f(h=7.5, m_sig=msig, h_w=hw, use_poly=False, use_vac_pot=True)
        c = crm.find_cep_exact_2f_qmv(m2, T_lo=2.0, T_hi=80.0)
        y0 = np.array(c['y_cep'])
        st0 = eval_2f_static_curve(m2, c['T_cep'], c['muB_cep'], y0, ps, vac_scheme='vs_msbar_o4', n_panel=32)
        ypt, _ = m2.solve_eom(c['T_cep'] + 0.5, c['muB_cep'], [c['y_cep'][0]] + ([c['y_cep'][3]] if hw > 0 else []))
        st = eval_2f_static_curve(m2, c['T_cep'] + 0.5, c['muB_cep'], ypt, ps, vac_scheme='vs_msbar_o4', n_panel=32)
        key = f"msig={int(msig)}_hw={hw:.1f}"
        moat_cep_scan[key] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'], y_cep=c['y_cep'],
                                  min_re_ev_cep=c['min_re_ev'],
                                  dT0={k: v for k, v in st0.items() if k not in ('ps', 'g_un', 'g_mx')},
                                  dT05={k: v for k, v in st.items() if k not in ('ps', 'g_un', 'g_mx')})
        print(f"  2f QMV {key:15s}: CEP=({c['T_cep']:5.2f},{c['muB_cep']:6.1f}) | dT=0 Zu={st0['Zu']:+.3f} Zm={st0['Zm']:+.3f}(fp={st0['fp_instab']}) | "
              f"dT=0.5 Zu={st['Zu']:+.3f} Zm={st['Zm']:+.3f}(pM={st['pM_m']:3.0f},lmin={st['lmin_m']:+6.0f})", flush=True)

    # Stability check all the way down to dT=0.002 MeV for m_sig=665, hw=1.0 (stably reachable CEP adjacent to moat!)
    m665 = crm.PQMV2f(h=7.5, m_sig=665.0, h_w=1.0, use_poly=False, use_vac_pot=True)
    c665 = moat_cep_scan['msig=665_hw=1.0']
    ps_fine_st = np.concatenate([[0.0, 5.0, 10.0, 20.0, 30.0, 40.0], np.linspace(50.0, 360.0, 63)])
    stab_665 = []
    for dT_ in [5.0, 1.0, 0.5, 0.1, 0.02, 0.01, 0.005, 0.002]:
        yt_, _ = m665.solve_eom(c665['T_cep'] + dT_, c665['muB_cep'], [c665['y_cep'][0], c665['y_cep'][3]])
        st_ = eval_2f_static_curve(m665, c665['T_cep'] + dT_, c665['muB_cep'], yt_, ps_fine_st, vac_scheme='vs_msbar_o4', n_panel=32)
        stab_665.append(dict(dT=dT_, Zu=st_['Zu'], Zm=st_['Zm'], pM=st_['pM_m'], l0=st_['l0_m'], lmin=st_['lmin_m'], fp=st_['fp_instab']))
    moat_cep_scan['msig665_hw1_stability'] = dict(T_cep=c665['T_cep'], muB=c665['muB_cep'],
                                                  min_lmin_all_dT=float(min(r['lmin'] for r in stab_665)),
                                                  profile=stab_665)

    # Exact preemption threshold T_inst and approaching-endpoint static curves for m_sig=700, hw=1.0
    m700 = crm.PQMV2f(h=7.5, m_sig=700.0, h_w=1.0, use_poly=False, use_vac_pot=True)
    c700 = moat_cep_scan['msig=700_hw=1.0']
    mu700 = c700['muB_cep']
    lo_t, hi_t = c700['T_cep'] + 0.1, c700['T_cep'] + 2.0
    for _ in range(16):
        mid_t = 0.5 * (lo_t + hi_t)
        yt_, _ = m700.solve_eom(mid_t, mu700, [52.0, 4.0])
        st_ = eval_2f_static_curve(m700, mid_t, mu700, yt_, ps_fine_st, vac_scheme='vs_msbar_o4', n_panel=32)
        if st_['lmin_m'] > 0.0:
            hi_t = mid_t
        else:
            lo_t = mid_t
    T_inst_700 = float(hi_t)
    yt_i, _ = m700.solve_eom(T_inst_700, mu700, [52.0, 4.0])
    st_i = eval_2f_static_curve(m700, T_inst_700, mu700, yt_i, ps_fine_st, vac_scheme='vs_msbar_o4', n_panel=32)
    print(f"  m_sig=700 hw=1.0 EXACT T_inst={T_inst_700:.4f} (vs T_cep={c700['T_cep']:.4f}): "
          f"l0_m={st_i['l0_m']:.1f}, lmin_m={st_i['lmin_m']:.1f}(pM={st_i['pM_m']:.0f})", flush=True)
    approach_curves = {}
    for Tt in [30.0, 22.0, 18.0, 16.2, 15.6]:
        yt_, _ = m700.solve_eom(Tt, mu700, [45.0, 4.0])
        isg, nmin = crm.check_global_min_2f(m700, Tt, mu700, yt_)
        st_ = eval_2f_static_curve(m700, Tt, mu700, yt_, ps_fine_st, vac_scheme='vs_msbar_o4', n_panel=32)
        st_['global_min'] = isg; st_['n_local_min'] = nmin; st_['y'] = yt_.tolist()
        approach_curves[f"T={Tt:.1f}"] = st_
    moat_cep_scan['msig700_hw1_approach'] = dict(
        muB=float(mu700), T_cep=float(c700['T_cep']), T_inst=T_inst_700,
        l0_at_Tinst=st_i['l0_m'], pM_at_Tinst=st_i['pM_m'],
        curves=approach_curves,
    )
    out['qmv2f_scan'] = qmv_scan
    out['qmv2f_moat_cep_scan'] = moat_cep_scan

    # 2f PQMV (with Polyakov loop!) h=7.5, hw=0.0, 1.0 via exact parametric sigma-continuation
    pqmv2_scan = {}
    for hw, br, Tg in [(0.0, (840.0, 895.0), 122.0), (1.0, (885.0, 930.0), 115.0)]:
        mp2 = crm.PQMV2f(h=7.5, h_w=hw, use_poly=True, pot='log', T0=270.0, use_vac_pot=True)
        c = crm.find_cep_exact_2f_poly(mp2, br[0], br[1], Tg, gs=1.954)
        if c is None: continue
        ypt, _ = mp2.solve_eom(c['T_cep'] + 0.5, c['muB_cep'], c['y_cep'][:3] + ([c['y_cep'][3]] if hw > 0 else []))
        st = eval_2f_static_curve(mp2, c['T_cep'] + 0.5, c['muB_cep'], ypt, ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
        pqmv2_scan[f"hw={hw:.1f}"] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'], min_re_ev_cep=c['min_re_ev'],
                                          dT05={k: v for k, v in st.items() if k not in ('ps', 'g_un', 'g_mx')})
        print(f"  2f PQMV hw={hw:.1f}: EXACT CEP=({c['T_cep']:5.2f},{c['muB_cep']:6.2f}) min_ev={c['min_re_ev']:+.4f} ml={st['ml']:5.1f} | "
              f"Zu={st['Zu']:+.3f} Zm={st['Zm']:+.3f}(pM={st['pM_m']:3.0f},fp={st['fp_instab']}) dZ={st['dZ']:+.3f}", flush=True)
    out['pqmv2f_scan'] = pqmv2_scan

    # ------------------------------------------------------------------
    # 5. Exact Renormalization & 3D Cutoff Audit (incl. Ward-identity check!)
    # ------------------------------------------------------------------
    print("\n=== [5] Renormalization & 3D Cutoff Audit (2+1f moat T=60, muB=1000, hw=0) ===", flush=True)
    mod0 = pl.PQMV21(m_f500=475, h_w=0.0, pot='log', T0_mode='sww')
    ym = mod0.solve_eom(60.0, 1000.0, init=[10.0, 75.0, 0.35, 0.42, 0.0], multi_start=True)['y']
    ps_r = np.concatenate([[0.0, 5.0, 10.0, 20.0, 30.0, 40.0], np.linspace(50.0, 600.0, 56)])
    ren = {}
    for scheme, Mr in [('vs_msbar_o4', 300.0), ('cao_vac', 300.0), ('msbar', 300.0), ('vs_msbar', 300.0),
                       ('cutoff3d', 650.0), ('cutoff3d', 900.0), ('cutoff3d', 1200.0), ('cutoff3d', 1600.0), ('cutoff3d', 2000.0),
                       ('none', 300.0)]:
        summ, _ = sa.static_subsystems_curve(mod0, 60.0, 1000.0, ym, ps_r, gs=1.954, vac_scheme=scheme, M_ren=Mr, n_panel=32)
        tag = f"{scheme}_{int(Mr)}"
        row = dict(unmix=summ['unmix_sl'], full5=summ['full_5x5'], pi=summ['unmix_pi'])
        if scheme == 'cutoff3d':
            ml_v = 0.5 * mod0.gm * ym[0]
            b00_w = pol.bubbles_vac_single(0.0, 0.1, ml_v, mod0.ml0, M_ren=Mr, scheme='cutoff3d')['00'].real
            row['B00_ward_violation'] = float(b00_w)
            orig_fn = pol.bubbles_vac_3d_cutoff
            b00_ml = orig_fn(0.0, 0.1, ml_v, mod0.ml0, Lambda=Mr)['00']
            ms_v = (mod0.gm / np.sqrt(2.0)) * ym[1]
            b00_ms = orig_fn(0.0, 0.1, ms_v, mod0.ms0, Lambda=Mr)['00']
            def _patched(w, p, m, m0, Lambda=650.0, eps=0.0, n_panel=48):
                d = orig_fn(w, p, m, m0, Lambda=Lambda, eps=eps, n_panel=n_panel)
                off = b00_ml if abs(m - ml_v) < 1e-3 else b00_ms
                d['00'] = d['00'] - off
                return d
            pol.bubbles_vac_3d_cutoff = _patched
            summ_wt, _ = sa.static_subsystems_curve(mod0, 60.0, 1000.0, ym, ps_r, gs=1.954, vac_scheme=scheme, M_ren=Mr, n_panel=32)
            pol.bubbles_vac_3d_cutoff = orig_fn
            row['full5_ward_sub'] = summ_wt['full_5x5']
        ren[tag] = row
    out['renorm_audit'] = ren

    # ------------------------------------------------------------------
    # 6. Exact Static Baryon Susceptibility chi_B = G_{nB,nB}(0,0) Verification
    # ------------------------------------------------------------------
    print("\n=== [6] Static chi_B FD verification (2f QMV & 2+1f PQMV T0=const) ===", flush=True)
    m2v = crm.PQMV2f(h=7.5, h_w=2.5, use_poly=False, use_vac_pot=True)
    yv, _ = m2v.solve_eom(18.0, 1100.0, [45.0, 3.0])
    dm = 0.05
    yvp, _ = m2v.solve_eom(18.0, 1100.0 + dm, yv[[0, 3]])
    yvm, _ = m2v.solve_eom(18.0, 1100.0 - dm, yv[[0, 3]])
    chi_fd_2f = float(((m2v.m_w**2 * yvp[3] / m2v.h_w) - (m2v.m_w**2 * yvm[3] / m2v.h_w)) / (6.0 * dm))
    G2v, _ = m2v.gamma2_4x4(0.0, 0.0, 18.0, 1100.0, yv, vac_scheme='vs_msbar_o4', n_panel=48)
    blv = pol.bubbles_full_color_avg(0.0, 0.0, 0.5*m2v.h*yv[0], m2v.mq0, 18.0, 1100.0/3 - m2v.h_w*yv[3], 0.0, 0.0, scheme='vs_msbar_o4', n_panel=48)
    c0v = 2.0 * blv['00_1']
    vv = np.array([m2v.h * blv['S0_1'], -1j * m2v.h_w * c0v])
    chi_f_2f = float(((c0v + vv @ np.linalg.solve(G2v, vv)) / 9.0).real)

    modc = pl.PQMV21(m_f500=475, h_w=1.0, pot='log', T0_mode='const', T0_base=178.0)
    yc = modc.solve_eom(120.0, 550.0, init=[60.0, 90.0, 0.25, 0.30, 1.0], multi_start=False)['y']
    ycp = modc.solve_eom(120.0, 550.0 + dm, init=yc, multi_start=False)['y']
    ycm = modc.solve_eom(120.0, 550.0 - dm, init=yc, multi_start=False)['y']
    chi_fd_21 = float(((modc.m_w**2 * ycp[4] / modc.h_w) - (modc.m_w**2 * ycm[4] / modc.h_w)) / (6.0 * dm))
    H0c, a3c, a8c, _ = modc.static_hessian_5x5(120.0, 550.0, yc, gs=1.954)
    hl = 0.5*modc.gm; hs = modc.gm/np.sqrt(2.0); mec = 550.0/3 - modc.h_w*yc[4]
    blc = pol.bubbles_full_color_avg(0.0, 0.0, hl*yc[0], modc.ml0, 120.0, mec, a3c, a8c, scheme='none', n_panel=48)
    bsc = pol.bubbles_full_color_avg(0.0, 0.0, hs*yc[1], modc.ms0, 120.0, mec, a3c, a8c, scheme='none', n_panel=48)
    c0c = 2.0*blc['00_1'] + bsc['00_1']
    vc = np.array([2*hl*blc['S0_1'], hs*bsc['S0_1'], -1j*modc.h_w*c0c,
                   -1j*1.954*(2*blc['00_3']+bsc['00_3']), -1j*1.954*(2*blc['00_8']+bsc['00_8'])])
    chi_f_21 = float(((c0c + vc @ np.linalg.solve(H0c, vc)) / 9.0).real)
    out['chiB_verification'] = dict(
        qmv2f_fd=chi_fd_2f, qmv2f_rpa=chi_f_2f, qmv2f_rel_err=abs(chi_fd_2f-chi_f_2f)/abs(chi_fd_2f),
        pqmv21_const_fd=chi_fd_21, pqmv21_const_rpa=chi_f_21, pqmv21_const_rel_err=abs(chi_fd_21-chi_f_21)/abs(chi_fd_21),
    )
    print(f"  2f QMV chi_B: FD={chi_fd_2f:.4f}, RPA={chi_f_2f:.4f}, rel={out['chiB_verification']['qmv2f_rel_err']:.2e}")
    print(f"  2+1f PQMV (T0=const) chi_B: FD={chi_fd_21:.4f}, RPA={chi_f_21:.4f}, rel={out['chiB_verification']['pqmv21_const_rel_err']:.2e}")

    # 7. rtw_6 vs log complex-conjugate check at T=130, muB=400, hw=1.0
    cx_check = {}
    for pot_ in ['rtw_6', 'log']:
        mp = pl.PQMV21(m_f500=475, h_w=1.0, pot=pot_, T0_mode='cao' if pot_=='rtw_6' else 'sww')
        yp = mp.solve_eom(130.0, 400.0, init=[60.0, 90.0, 0.25, 0.30, 0.5], multi_start=True)['y']
        Hp, _, _, ihp = mp.static_hessian_5x5(130.0, 400.0, yp, gs=1.954)
        evp = np.linalg.eigvals(Hp)
        cx_check[pot_] = dict(in_haar=bool(ihp), phi=float(yp[2]), phib=float(yp[3]),
                              ev_re=np.real(evp).tolist(), ev_im=np.imag(evp).tolist())
    out['ck_complex_check'] = cx_check

    dst = os.path.join(HERE, 'static_final.json')
    with open(dst, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f} s -> {dst} (+ static_results.json)", flush=True)

if __name__ == '__main__':
    main()

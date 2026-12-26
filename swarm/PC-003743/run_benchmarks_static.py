"""Comprehensive static analysis & benchmark verification script for PC-003743.
Covers:
  1. Reproduction of 2308.16244 (2f PQM & PQMV), 2510.06712 (2f QM), 2504.18874 (2+1f PQMV)
  2. Exact 2+1f PQMV static mixing & moat tables in vs_msbar_o4 (with continuity tracking)
  3. g_s and Proca w0_kinetic dependence, m_f500 sensitivity, mean-field vs mixing moat scan
  4. 2f QMV (h=7.5, m_sig=480/540/600) & 2f PQMV mixing-induced moat / finite-p instability search
  5. 2+1f PQMV Yukawa coupling sensitivity (gm = 5.756, 6.5, 7.0) toward moat-at-CEP
  6. Complex-conjugate CK eigenvalue (disorder line) audit (log vs rtw_6)
  7. Exact Ward-identity & renormalization/3D-cutoff audit (incl. Lambda up to 2000 MeV)
  8. Exact static nB_nB (chi_B) finite-difference verification (2f & 2+1f)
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

pl.K_GRID, pl.MEAS = pl.make_k_quad(300.0, 96)

def find_cep_2f(m2, mu_lo=400.0, mu_hi=1350.0, n_scan=20, T_min=10.0, T_max=190.0):
    mus = np.linspace(mu_lo, mu_hi, n_scan)
    prev = None; br = None
    def sweep_hyst(muB, Tlo, Thi, nT=29):
        Ts = np.linspace(Tlo, Thi, nT)
        xf = [85.0] + ([0.01, 0.02] if m2.use_poly else []) + ([0.2] if m2.h_w > 0 else [])
        slf = []
        for T in Ts:
            y, err = m2.solve_eom(T, muB, xf)
            if err < 50.0 and y[0] > 0.1:
                xf = [y[0]] + ([y[1], y[2]] if m2.use_poly else []) + ([y[3]] if m2.h_w > 0 else [])
            slf.append(y[0])
        xb = [8.0] + ([0.55, 0.60] if m2.use_poly else []) + ([5.0] if m2.h_w > 0 else [])
        slb = []
        for T in Ts[::-1]:
            y, err = m2.solve_eom(T, muB, xb)
            if err < 50.0 and y[0] > 0.1:
                xb = [y[0]] + ([y[1], y[2]] if m2.use_poly else []) + ([y[3]] if m2.h_w > 0 else [])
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
    # Refine Tcep at lo using min |eigval(H0)|
    Ts = np.linspace(max(T_min - 4.0, Tc - 6.0), min(T_max, Tc + 6.0), 41)
    xf = [55.0] + ([0.15, 0.20] if m2.use_poly else []) + ([2.0] if m2.h_w > 0 else [])
    best = (1e99, Tc, None, None)
    for T in Ts:
        y, err = m2.solve_eom(T, lo, xf)
        if err < 50.0 and y[0] > 0.1:
            xf = [y[0]] + ([y[1], y[2]] if m2.use_poly else []) + ([y[3]] if m2.h_w > 0 else [])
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
            # 2x2 density (0,1) and 3x3 poly (0,2,3)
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
    # 1. Benchmark: 2308.16244 (2f PQMV with exact paper params!) & 2510.06712
    # ------------------------------------------------------------------
    print("=== [1] Benchmarks: 2308.16244 (2f PQMV) & 2510.06712 (2f QM) ===", flush=True)
    # 2308.16244 Eq.(65): f_pi=93.3, m_pi=138, m_sig=477.7, h=2*300/93.3=6.4309, h_w=1, m_w=782, T0=270, rtw_3
    # Note: 2308.16244 uses U = -b2/2 Phi Phib - b3/3(Phi^3+Phib^3) + b4/4(Phi Phib)^2 (= 'rtw_3' in pqmv_lib!)
    # Check both rtw_3 and log!
    bench = {}
    for label, kw in [
        ("2308_PQM_noVac_rtw3", dict(f_pi=93.3, m_pi=138.0, m_sig=575.0, h=6.431, h_w=0.0, use_poly=True, pot='rtw_3', T0=270.0, use_vac_pot=False)),
        ("2308_PQMV_rtw3",      dict(f_pi=93.3, m_pi=138.0, m_sig=477.7, h=6.431, h_w=1.0, use_poly=True, pot='rtw_3', T0=270.0, use_vac_pot=True)),
        ("2308_PQMV_log",       dict(f_pi=93.3, m_pi=138.0, m_sig=477.7, h=6.431, h_w=1.0, use_poly=True, pot='log',   T0=270.0, use_vac_pot=True)),
        ("2510_QM_h6.5",        dict(f_pi=92.0, m_pi=136.0, m_sig=480.0, h=6.5,   h_w=0.0, use_poly=False, use_vac_pot=True)),
    ]:
        m2 = crm.PQMV2f(**kw)
        if label == "2308_PQMV_rtw3":
            # Fine 2D refinement near the 2308.16244 CEP where |min eig(H0)| -> 0!
            best_c = (1e99, 0.0, 0.0, None, None)
            for mu_ in np.linspace(900.0, 908.0, 17):
                x_ = [45.0, 0.08, 0.14, 4.0]
                for T_ in np.linspace(55.0, 64.0, 19):
                    y_, err_ = m2.solve_eom(T_, mu_, x_)
                    if err_ < 10.0: x_ = y_
                    _, H_ = m2.gamma2_4x4(0.0, 0.0, T_, mu_, y_, gs=1.0)
                    mv_ = float(np.min(np.abs(np.linalg.eigvals(H_))))
                    if mv_ < best_c[0] and err_ < 1.0:
                        best_c = (mv_, float(T_), float(mu_), y_.copy(), H_.copy())
            c = dict(T_cep=best_c[1], muB_cep=best_c[2], muB_hi=best_c[2],
                     y_cep=best_c[3].tolist(), min_abs_ev=best_c[0], H0=best_c[4])
        else:
            Tmin = 35.0 if kw.get('use_poly') else 15.0
            c = find_cep_2f(m2, mu_lo=350.0, mu_hi=1200.0, n_scan=18, T_min=Tmin, T_max=210.0)
        if c is None:
            print(f"  {label:24s}: no CEP found", flush=True)
            bench[label] = None
            continue
        H0 = c['H0']
        ev, V = np.linalg.eig(H0)
        i_soft = int(np.argmin(np.abs(ev)))
        v = V[:, i_soft]
        v_norm = (np.abs(v) / np.sum(np.abs(v))).tolist()
        # Check ordering of eigenvalues (match 2308.16244 H1..H4)
        print(f"  {label:24s}: CEP=({c['T_cep']:5.1f}, {c['muB_cep']:6.1f}) | "
              f"ev={np.round(np.real(ev),0)} | soft |v|={np.round(v_norm, 3)} | H0[0,0]={H0[0,0].real:.0f}", flush=True)
        # Check 2308.16244 complex regime at T=T_cep across muB = 100..900
        cx_mu = []
        if kw.get('use_poly'):
            for mu_t in np.linspace(150.0, 850.0, 15):
                yt, errt = m2.solve_eom(c['T_cep'], mu_t, c['y_cep'])
                if errt < 50.0:
                    _, Ht = m2.gamma2_4x4(0.0, 0.0, c['T_cep'], mu_t, yt, gs=1.0)
                    evt = np.linalg.eigvals(Ht)
                    if np.any(np.abs(np.imag(evt)) > 1.0):
                        cx_mu.append(float(mu_t))
            print(f"    complex regime at T_cep: muB={cx_mu[:3]}..{cx_mu[-3:] if cx_mu else []} (count={len(cx_mu)})", flush=True)
        bench[label] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'], min_abs_ev=c['min_abs_ev'],
                            H0_sl=float(np.real(H0[0,0])), ev_re=np.real(ev).tolist(),
                            soft_v_abs_norm=v_norm, complex_muB_at_Tcep=cx_mu)
    out['benchmarks'] = bench

    # ------------------------------------------------------------------
    # 2. Exact 2+1f PQMV (Cao 475, log, sww) static tables in vs_msbar_o4!
    # ------------------------------------------------------------------
    print("\n=== [2] 2+1f PQMV (m_f500=475, log, sww, vs_msbar_o4) static mixing tables ===", flush=True)
    sr = json.load(open(os.path.join(HERE, 'static_results.json')))
    t21 = {}
    for hw_s in ['0.0', '0.5', '1.0', '1.5', '2.0']:
        hw = float(hw_s); c = sr['ceps'][hw_s]
        mod = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww')
        t21[hw_s] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'], rows={})
        for dT in [0.5, 5.0]:
            Tpt = c['T_cep'] + dT; muB = c['muB_cep']
            ypt = mod.solve_eom(Tpt, muB, init=c['y_cep'], multi_start=False)['y']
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
            if dT == 0.5:
                u = summ['unmix_sl']; d3 = summ['density_3x3']; p4 = summ['poly_4x4']; f5 = summ['full_5x5']
                print(f"  hw={hw_s} CEP=({c['T_cep']:6.2f},{c['muB_cep']:6.2f}) dT=0.5 ml={0.5*mod.gm*ypt[0]:5.1f} | "
                      f"Z[u={u['Z_perp']:+.3f}, d3={d3['Z_perp']:+.3f}, p4={p4['Z_perp']:+.3f}, f5={f5['Z_perp']:+.3f}, pi={summ['unmix_pi']['Z_perp']:+.3f}] | "
                      f"v={np.round(vnorm,3)} | cx5={f5['complex_p_range']}", flush=True)
    out['pqmv21_vs_o4'] = t21

    # Save curves for Fig 1 at hw=2.0, dT=0.5 (both gs=1.0 and gs=1.954 and w0_kin)
    print("\n=== [3] g_s, Proca w0_kinetic, m_f500, and mean-field vs mixing moat scan ===", flush=True)
    c2 = sr['ceps']['2.0']; mod2 = pl.PQMV21(m_f500=475, h_w=2.0, pot='log', T0_mode='sww')
    y2 = mod2.solve_eom(c2['T_cep'] + 0.5, c2['muB_cep'], init=c2['y_cep'], multi_start=False)['y']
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

    # Deep moat hw scan at T=60, muB=1000 MeV (separates mean-field mu_eff shift vs fluctuation mixing!)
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
            print(f"  mf={mf} hw={hw:.1f} T=60 mu=1000: ml={0.5*mm.gm*ym[0]:4.1f} Zsl={summ['unmix_sl']['Z_perp']:+.3f} "
                  f"Z5={summ['full_5x5']['Z_perp']:+.3f}(pM={summ['full_5x5']['p_M']:3.0f},dM={summ['full_5x5']['d_M']:.4f})", flush=True)
    out['mf500_scan'] = mf_scan

    # 2+1f Yukawa gm sensitivity (does stronger gm push 2+1f CEP into moat Z5 < 0?)
    print("\n=== [4] 2+1f PQMV Yukawa gm sensitivity (gm=6.5, 7.0, hw=0.0, 1.0) ===", flush=True)
    gm_scan = {}
    for gm in [6.5, 7.0]:
        for hw in [0.0, 1.0]:
            mm = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww', gm_override=gm)
            # Quick bracket search for CEP
            mus = np.linspace(350.0, 1050.0, 15); prev = None; br = None
            for mu in mus:
                Ts = np.linspace(25.0, 170.0, 30)
                xf = [90.0, 94.0, 0.02, 0.03, 0.1]
                slf = []
                for T in Ts:
                    y = mm.solve_eom(T, mu, init=xf, multi_start=False)['y']
                    xf = y; slf.append(y[0])
                xb = [8.0, 70.0, 0.6, 0.65, 3.0]
                slb = []
                for T in Ts[::-1]:
                    y = mm.solve_eom(T, mu, init=xb, multi_start=False)['y']
                    xb = y; slb.append(y[0])
                slb = slb[::-1]
                arr = np.abs(np.array(slf) - np.array(slb))
                if np.max(arr) > 2.0:
                    if prev is not None: br = (prev, mu, float(Ts[np.argmax(arr)]))
                    break
                prev = mu
            if br is None:
                print(f"  gm={gm:.1f} hw={hw:.1f}: no CEP in [350,1050]", flush=True); continue
            lo, hi, Tc = br
            for k in range(10):
                mid = 0.5*(lo+hi)
                Ts = np.linspace(max(15.0, Tc-15), min(175.0, Tc+15), 21)
                xf = [85.0, 93.0, 0.02, 0.03, 0.2]; slf = []
                for T in Ts:
                    y = mm.solve_eom(T, mid, init=xf, multi_start=False)['y']
                    xf = y; slf.append(y[0])
                xb = [8.0, 70.0, 0.55, 0.6, 3.0]; slb = []
                for T in Ts[::-1]:
                    y = mm.solve_eom(T, mid, init=xb, multi_start=False)['y']
                    xb = y; slb.append(y[0])
                arr = np.abs(np.array(slf) - np.array(slb[::-1]))
                if np.max(arr) > 0.8:
                    hi = mid; Tc = float(Ts[np.argmax(arr)])
                else:
                    lo = mid
            # Refine Tcep
            Ts_f = np.linspace(max(15.0, Tc-5), min(175.0, Tc+5), 31)
            best = (1e99, Tc, None); xf = [55.0, 88.0, 0.15, 0.2, 1.0]
            for T in Ts_f:
                y = mm.solve_eom(T, lo, init=xf, multi_start=False)['y']; xf = y
                H0, _, _, _ = mm.static_hessian_5x5(T, lo, y, gs=1.954)
                mv = float(np.min(np.abs(np.linalg.eigvals(H0))))
                if mv < best[0]: best = (mv, float(T), y.copy())
            Tcep, ycep = best[1], best[2]
            ypt = mm.solve_eom(Tcep + 0.5, lo, init=ycep, multi_start=False)['y']
            summ, _ = sa.static_subsystems_curve(mm, Tcep + 0.5, lo, ypt, ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
            gm_scan[f"gm={gm:.1f}_hw={hw:.1f}"] = dict(
                T_cep=Tcep, muB_cep=float(lo), ml=float(0.5*gm*ypt[0]),
                y_cep=ycep.tolist(), unmix=summ['unmix_sl'], full5=summ['full_5x5'])
            print(f"  gm={gm:.1f} hw={hw:.1f}: CEP=({Tcep:5.1f},{lo:6.1f}) ml={0.5*gm*ypt[0]:5.1f} | "
                  f"Zsl={summ['unmix_sl']['Z_perp']:+.3f}(pM={summ['unmix_sl']['p_M']:3.0f}) | "
                  f"Z5={summ['full_5x5']['Z_perp']:+.3f}(pM={summ['full_5x5']['p_M']:3.0f},fp={summ['full_5x5']['instability_finite_p']})", flush=True)
    out['gm_sensitivity'] = gm_scan

    # ------------------------------------------------------------------
    # 5. 2f QMV (h=7.5, m_sig=480) & 2f PQMV mixing-induced moat / instability scan!
    # ------------------------------------------------------------------
    print("\n=== [5] 2f QMV (h=7.5, m_sig=480) & 2f PQMV mixing-induced moat/instability scan ===", flush=True)
    qmv_scan = {}
    for hw in [0.0, 0.5, 1.0, 1.5, 1.8, 1.9, 2.0, 2.1, 2.2, 2.5]:
        m2 = crm.PQMV2f(h=7.5, h_w=hw, use_poly=False, use_vac_pot=True)
        c = find_cep_2f(m2, mu_lo=650.0, mu_hi=1350.0, n_scan=20, T_min=8.0, T_max=100.0)
        if c is None:
            print(f"  2f QMV hw={hw:.1f}: no CEP in [650,1350] (T>=8)", flush=True)
            qmv_scan[f"hw={hw:.1f}"] = None
            continue
        Tpt = c['T_cep'] + 0.5; muB = c['muB_cep']
        ypt, _ = m2.solve_eom(Tpt, muB, np.array(c['y_cep'])[[0, 3]] if hw > 0 else [c['y_cep'][0]])
        st = eval_2f_static_curve(m2, Tpt, muB, ypt, ps, vac_scheme='vs_msbar_o4', n_panel=32)
        qmv_scan[f"hw={hw:.1f}"] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'], y_cep=c['y_cep'],
                                        dT05={k: v for k, v in st.items() if k not in ('ps', 'g_un', 'g_mx')})
        if hw in [1.0, 1.8, 2.0, 2.5]:
            qmv_scan[f"hw={hw:.1f}"]['curve_dT05'] = dict(ps=st['ps'], g_un=st['g_un'], g_mx=st['g_mx'])
        print(f"  2f QMV hw={hw:.1f}: CEP=({c['T_cep']:5.2f},{c['muB_cep']:6.2f}) ml={st['ml']:5.1f} | "
              f"Zu={st['Zu']:+.3f}(pM={st['pM_u']:3.0f},l0={st['l0_u']:+7.0f}) -> "
              f"Zm={st['Zm']:+.3f}(pM={st['pM_m']:3.0f},l0={st['l0_m']:+6.0f},lmin={st['lmin_m']:+7.0f},fp={st['fp_instab']}) dZ={st['dZ']:+.3f}", flush=True)
    # Also check mixing-induced moat at (T=18, muB=1050) for hw=2.5 (for Fig 1!)
    m2_25 = crm.PQMV2f(h=7.5, h_w=2.5, use_poly=False, use_vac_pot=True)
    y_mim, _ = m2_25.solve_eom(18.0, 1050.0, [45.0, 3.0])
    st_mim = eval_2f_static_curve(m2_25, 18.0, 1050.0, y_mim, ps, vac_scheme='vs_msbar_o4', n_panel=32)
    qmv_scan['mim_hw2.5_T18_mu1050'] = st_mim
    print(f"  2f QMV mim (hw=2.5,T=18,mu=1050): ml={st_mim['ml']:.1f} Zu={st_mim['Zu']:+.3f}(pM={st_mim['pM_u']:.0f}) -> "
          f"Zm={st_mim['Zm']:+.3f}(pM={st_mim['pM_m']:.0f},dM={st_mim['dM_m']:.4f}) dZ={st_mim['dZ']:+.3f}", flush=True)
    # Also check 2f PQMV (with Polyakov loop!) h=7.5, hw=1.0, 2.0
    pqmv2_scan = {}
    for hw in [0.0, 1.0, 2.0]:
        mp2 = crm.PQMV2f(h=7.5, h_w=hw, use_poly=True, pot='log', T0=270.0, use_vac_pot=True)
        c = find_cep_2f(mp2, mu_lo=650.0, mu_hi=1350.0, n_scan=16, T_min=30.0, T_max=190.0)
        if c is None:
            print(f"  2f PQMV hw={hw:.1f}: no CEP in [650,1350]", flush=True); continue
        ypt, _ = mp2.solve_eom(c['T_cep'] + 0.5, c['muB_cep'], c['y_cep'][:3] + ([c['y_cep'][3]] if hw>0 else []))
        st = eval_2f_static_curve(mp2, c['T_cep'] + 0.5, c['muB_cep'], ypt, ps, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
        pqmv2_scan[f"hw={hw:.1f}"] = dict(T_cep=c['T_cep'], muB_cep=c['muB_cep'],
                                          dT05={k: v for k, v in st.items() if k not in ('ps', 'g_un', 'g_mx')})
        print(f"  2f PQMV hw={hw:.1f}: CEP=({c['T_cep']:5.2f},{c['muB_cep']:6.2f}) ml={st['ml']:5.1f} | "
              f"Zu={st['Zu']:+.3f} Zm={st['Zm']:+.3f}(pM={st['pM_m']:3.0f},fp={st['fp_instab']}) dZ={st['dZ']:+.3f}", flush=True)
    out['qmv2f_scan'] = qmv_scan
    out['pqmv2f_scan'] = pqmv2_scan

    # ------------------------------------------------------------------
    # 6. Exact Renormalization & 3D Cutoff Audit (incl. Ward-identity check!)
    # ------------------------------------------------------------------
    print("\n=== [6] Renormalization & 3D Cutoff Audit (2+1f moat T=60, muB=1000, hw=0) ===", flush=True)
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
            # Measure exact Ward-identity violation B_00(0, p=0.1) at light quark mass
            ml_v = 0.5 * mod0.gm * ym[0]
            b00_w = pol.bubbles_vac_single(0.0, 0.1, ml_v, mod0.ml0, M_ren=Mr, scheme='cutoff3d')['00'].real
            row['B00_ward_violation'] = float(b00_w)
            # Also compute gauge-restored Z5 curve by subtracting B_00(0, 0.1) from B_00!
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
            print(f"  {tag:18s}: Zsl={summ['unmix_sl']['Z_perp']:+.3f} | Z5_raw={summ['full_5x5']['Z_perp']:+.3f} | "
                  f"Z5_WT={summ_wt['full_5x5']['Z_perp']:+.3f} | Zpi={summ['unmix_pi']['Z_perp']:+.3f} | B00(0,0.1)={b00_w:+.0f}", flush=True)
        else:
            print(f"  {tag:18s}: Zsl={summ['unmix_sl']['Z_perp']:+.3f}(pM={summ['unmix_sl']['p_M']:3.0f},dM={summ['unmix_sl']['d_M']:.4f}) | "
                  f"Z5={summ['full_5x5']['Z_perp']:+.3f}(pM={summ['full_5x5']['p_M']:3.0f},dM={summ['full_5x5']['d_M']:.4f}) | "
                  f"Zpi={summ['unmix_pi']['Z_perp']:+.3f}", flush=True)
        ren[tag] = row
    out['renorm_audit'] = ren

    # ------------------------------------------------------------------
    # 7. Exact Static Baryon Susceptibility chi_B = G_{nB,nB}(0,0) Verification!
    # ------------------------------------------------------------------
    print("\n=== [7] Static chi_B FD verification (2f QMV & 2+1f PQMV T0=const) ===", flush=True)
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

    # 8. Also record rtw_6 complex pair at T=130, muB=400, hw=1.0 (compare vs log!)
    cx_check = {}
    for pot_ in ['rtw_6', 'log']:
        mp = pl.PQMV21(m_f500=475, h_w=1.0, pot=pot_, T0_mode='cao' if pot_=='rtw_6' else 'sww')
        yp = mp.solve_eom(130.0, 400.0, init=[60.0, 90.0, 0.25, 0.30, 0.5], multi_start=True)['y']
        Hp, _, _, ihp = mp.static_hessian_5x5(130.0, 400.0, yp, gs=1.954)
        evp = np.linalg.eigvals(Hp)
        cx_check[pot_] = dict(in_haar=bool(ihp), phi=float(yp[2]), phib=float(yp[3]),
                              ev_re=np.real(evp).tolist(), ev_im=np.imag(evp).tolist())
        print(f"  pot={pot_:5s} (T=130,mu=400,hw=1): in_haar={ihp}, phi={yp[2]:.3f}, phib={yp[3]:.3f}, max|Im(ev)|={np.max(np.abs(np.imag(evp))):.1f}", flush=True)
    out['ck_complex_check'] = cx_check

    dst = os.path.join(HERE, 'static_final.json')
    with open(dst, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f} s -> {dst}", flush=True)

if __name__ == '__main__':
    main()

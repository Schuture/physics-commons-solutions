import json, sys
import mpmath as mp
sys.path.insert(0, 'submission/PC-006921')
import verify_pc006921 as V

results = {}

# PART 4: Kerr sym positivity + 2411.03382 Eq. 22 + 2612.29257 Eq. 171
mp.mp.dps = 40
kerr_data = {}
q_chk = mp.mpf('0.6'); kap_chk = mp.sqrt(1 - q_chk**2); eps_chk = mp.mpf('1e-4')
b5_rows = []
for m_val in [-2, -1, 0, 1, 2]:
    o = V.mst_solve(-2, 2, m_val, q_chk, eps_chk, nmax=30)
    b5_ex = mp.mpf(m_val)*q_chk/900 * ((m_val**2 - 4)*q_chk**2 + 4) * ((m_val**2 - 1)*q_chk**2 + 1)
    b6_ex = (mp.mpf(1)/8100 * (
        45*mp.pi*kap_chk**2*m_val**3*q_chk**3 + 36*kap_chk**4*(mp.pi*m_val*q_chk - 1)
        - 9*mp.pi*m_val*q_chk*(4*kap_chk**4 + m_val**4*q_chk**4 + 5*kap_chk**2*m_val**2*q_chk**2) / mp.tanh(mp.pi*m_val*q_chk/kap_chk)
        + (q_chk**2*(9*mp.pi*m_val**3*q_chk - 20*m_val**2 + 5*(m_val**4 - 5*m_val**2 + 4)*q_chk**2 + 95) - 115)*m_val**2*q_chk**2
    )) if m_val != 0 else (-mp.mpf(1)/225 * kap_chk**4 * (1 + kap_chk))
    T_2411 = -2 * (b5_ex * eps_chk**5 + b6_ex * eps_chk**6)
    b5_rows.append(dict(m=m_val, T_mst=mp.nstr(o['T'], 12), T_2411=mp.nstr(T_2411, 12),
                        ratio=mp.nstr(o['T']/T_2411, 10), err=f"{float(o['err']):.2e}"))
kerr_data['check_2411_eq22'] = b5_rows

sym_checks = []
for s, l, m, q_s in [(0, 1, 1, '0.8'), (0, 1, 1, '0.95'), (-1, 1, 1, '0.8'), (-2, 2, 2, '0.8'), (-2, 2, 1, '0.8'), (-2, 2, 2, '0.95')]:
    q = mp.mpf(q_s); kap = mp.sqrt(1 - q**2)
    eps_c = m * q / (1 + kap)
    rows = []
    for frac in [0.2, 0.5, 0.85, 0.99, 1.01, 1.25]:
        em = eps_c * mp.mpf(str(frac))
        if float(em) > 0.65 and s == 0 and float(q) > 0.9:
            continue
        if float(em) > 1.2 and s == -2 and float(q) > 0.9:
            continue
        try:
            op = V.mst_solve(s, l, m, q, em, nmax=40)
            om = V.mst_solve(s, l, -m, q, em, nmax=40)
        except RuntimeError as ex:
            print(f"skip s={s} l={l} m={m} q={q_s} eps={mp.nstr(em,4)}: {ex}", flush=True)
            continue
        rows.append(dict(eps=mp.nstr(em, 6), frac=f"{frac:.2f}",
                         T_p=mp.nstr(op['T'], 10), T_m=mp.nstr(om['T'], 10),
                         T_sum=mp.nstr(op['T'] + om['T'], 10),
                         err_max=f"{max(float(op['err']), float(om['err'])):.1e}",
                         pos=bool((op['T'] + om['T']) > 0)))
    sym_checks.append(dict(s=s, l=l, m=m, chi=q_s, eps_c=mp.nstr(eps_c, 8), all_pos=all(r['pos'] for r in rows), rows=rows))
    print(f"Kerr s={s:2},l={l},m={m},chi={q_s}: n={len(rows)}, all_pos={all(r['pos'] for r in rows)}, 0.5*ec sum={rows[1]['T_sum']}, max_err={max(float(r['err_max']) for r in rows):.1e}", flush=True)
kerr_data['symmetric_positivity_checks'] = sym_checks
q95 = mp.mpf('0.95')
kerr_data['paper_2612_eq171_chi095'] = dict(
    m2=float((1 + 3*q95**2)*(1 + 0*q95**2)),
    m1=float((1 + 0*q95**2)*(1 - 0.75*q95**2)),
)
# Also check exact Kerr m=0 static Page poly and Kerr spin-1/2 positivity note
results['kerr'] = kerr_data

# PART 5: dps=50 and dps=80 spectral integral theorems
spec = {}
for dps_val in [50, 80]:
    mp.mp.dps = dps_val
    Lam = mp.mpf(10); c = mp.mpf(1); R_S = mp.mpf(1)
    ws = [mp.mpf('1e-3'), mp.mpf('1e-4'), mp.mpf('1e-5')]
    sr = {}
    sr['naive_onshell'] = [dict(w=mp.nstr(w, 4), re_over_w=mp.nstr(c*mp.log((Lam**2-w**2)/w**2), 14),
                                rem_over_w=mp.nstr(c*mp.log(1-w**2/Lam**2), 6)) for w in ws]
    sr['s_channel_only'] = [dict(w=mp.nstr(w, 4), re_minus_static_over_w=mp.nstr(c*mp.log((Lam-w)/w), 14)) for w in ws]
    sr['symmetric_linear'] = [dict(w=mp.nstr(w, 4), re_minus_static_over_w2=mp.nstr(c*mp.log((Lam-w)/(Lam+w))/w, 14)) for w in ws]
    W_ghost = lambda x: c * x * (1 - 2*x**2/Lam**2) * mp.exp(-x**2/Lam**2)
    I_g0 = mp.quad(lambda x: 2*W_ghost(x)/x, [0, Lam, 5*Lam, mp.inf])
    I_gp = mp.quad(lambda x: 2*W_ghost(x)/x, [0, Lam/mp.sqrt(2)])
    I_gn = mp.quad(lambda x: -2*W_ghost(x)/x, [Lam/mp.sqrt(2), 5*Lam, mp.inf])
    a1 = mp.pi * R_S
    a2 = 2*a1/(mp.sqrt(mp.pi)*Lam) + 2/Lam**2
    W_nlo = lambda x: c * x * (1 + a1*x - a2*x**2) * mp.exp(-x**2/Lam**2)
    I_n0 = mp.quad(lambda x: 2*W_nlo(x)/x, [0, Lam, 5*Lam, mp.inf])
    w_t = mp.mpf('0.01'); f0 = W_ghost(w_t)/w_t
    def ig(x):
        if abs(x - w_t) < mp.mpf('1e-22'):
            h_d = mp.mpf('1e-25')
            return ((W_ghost(w_t+h_d)/(w_t+h_d) - W_ghost(w_t-h_d)/(w_t-h_d))/(2*h_d))/(2*w_t)
        return (W_ghost(x)/x - f0)/(x**2 - w_t**2)
    re_g = I_g0 + 2*w_t**2 * mp.quad(ig, [0, w_t/2, w_t, 2*w_t, Lam, 5*Lam, mp.inf])
    re_g_exp = -4*mp.sqrt(mp.pi)*c/Lam*w_t**2
    sr['ghost_LO'] = dict(chi_0=mp.nstr(I_g0, 8), I_pos=mp.nstr(I_gp, 18), I_neg=mp.nstr(I_gn, 18),
                          re_at_001=mp.nstr(re_g, 16), re_exp_lead=mp.nstr(re_g_exp, 16),
                          ratio=mp.nstr(re_g/re_g_exp, 10))
    sr['ghost_NLO_s0'] = dict(a2=mp.nstr(a2, 16), chi_0=mp.nstr(I_n0, 8))
    nu_e = mp.mpf('0.37')
    I_p1 = mp.quad(lambda x: -2*nu_e**2*c/((x**2+nu_e**2)*(1+x**2/Lam**2)), [0, Lam, 20*Lam, mp.inf])
    I_p1_c = -mp.pi*c*Lam*nu_e/(Lam+nu_e)
    mOm = mp.mpf('0.5')
    sr['derivative_p1'] = dict(eucl_num=mp.nstr(I_p1, 20), eucl_closed=mp.nstr(I_p1_c, 20),
                               diff=mp.nstr(abs(I_p1-I_p1_c), 4),
                               kerr_corot_Re_chi0=mp.nstr(-mp.pi*c*mOm**2/(Lam*(1+mOm**2/Lam**2)), 16))
    W_half = lambda x: c*(1 + 2*x**2/Lam**2)*mp.exp(-x**2/Lam**2)
    sr['half_int_positive'] = dict(w2_coeff=mp.nstr(mp.quad(lambda x: 2*(W_half(x)-c)/x**2, [0, Lam, 5*Lam, mp.inf]), 8),
                                   min_W=mp.nstr(min(W_half(mp.mpf(k)/10*Lam) for k in range(51)), 10))
    beta_H = mp.mpf('2.0'); W_odd = lambda x: c*x*mp.exp(-x**2/Lam**2)
    I_hh = mp.quad(lambda x: 2*(W_odd(x)/(1-mp.exp(-beta_H*x)) - W_odd(-x)/(1-mp.exp(beta_H*x)))/x, [0, Lam, 5*Lam, mp.inf])
    I_bl = mp.quad(lambda x: 2*W_odd(x)/x, [0, Lam, 5*Lam, mp.inf])
    sr['thermal_unruh_check'] = dict(I_HH=mp.nstr(I_hh, 20), I_Boulware=mp.nstr(I_bl, 20), diff=mp.nstr(abs(I_hh-I_bl), 4))
    I_Ws = mp.quad(lambda x: 2*c*x*mp.exp(-x**2/Lam**2)/x, [0, Lam, 5*Lam, mp.inf])
    I_Wu = mp.quad(lambda x: 2*mp.exp(-((x-mp.mpf('0.25'))/mp.mpf('0.03'))**2)/x, [mp.mpf('0.1'), mp.mpf('0.25'), mp.mpf('0.5')])
    A_sol = I_Ws / I_Wu
    sr['below_threshold_caveat'] = dict(I_Ws=mp.nstr(I_Ws, 16), A_sol=mp.nstr(A_sol, 16),
                                        chi_0=mp.nstr(I_Ws - A_sol*I_Wu, 8),
                                        Im_chi_025=mp.nstr(mp.pi*(c*mp.mpf('0.25')*mp.exp(-mp.mpf('0.25')**2/Lam**2)-A_sol), 12))
    spec[f"dps_{dps_val}"] = sr
    print(f"[dps={dps_val}] ghost_LO={sr['ghost_LO']['chi_0']}, ghost_NLO={sr['ghost_NLO_s0']['chi_0']}, "
          f"p1_diff={sr['derivative_p1']['diff']}, half_w2={sr['half_int_positive']['w2_coeff']}, "
          f"HH_diff={sr['thermal_unruh_check']['diff']}, caveat={sr['below_threshold_caveat']['chi_0']}", flush=True)
results['spectral_tests'] = spec
with open("submission/PC-006921/results_part4_5.json", 'w') as fp:
    json.dump(results, fp, indent=2)
print("SAVED submission/PC-006921/results_part4_5.json", flush=True)

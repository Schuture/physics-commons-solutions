#!/usr/bin/env python3
"""Independent Python rates and SciPy BDF verification of the selected cases.

Input at cycle 1 is zero. To isolate time integration during a pulse and gap,
a later cycle can be started from the stored previous cycle. These local
tests do not constitute an independent integration of the earlier cycles.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import argparse
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix, csc_matrix, bmat
from measure import read, write, endpoint, measure, threshold_totals, DATA, STATES
from resolve import CORE, OTHER_T, BINDINGS

PI = math.pi
KB = 8.617333262e-5


def kinetics(
    T0=573.,
    Eb_He1V1=2.30,
    N_I=24,
    N_V=24,
    N_Hp=8,
    N_He=8,
    N_VH=12,
    he_appm_dpa=8.8,
    xi_surv=0.327,
    f_I_cl=0.30,
    f_V_cl=0.20,
    Em_V1=0.60,
    Em_I1=0.27,
    Em_He1=0.08,
    rho_d=1.5e15,
    d_gb=50e-6,
    bias_I=1.15,
):
    a0 = 0.287e-9
    Omega_a = 0.5 * a0**3
    rho_a = 1.0 / Omega_a
    D0 = 1.0e-7
    k2_gb = 24.0 / d_gb**2

    # Build species list independently as dicts
    def rV(m): return 0.5 * a0 * (3.0 * m / PI) ** (1.0 / 3.0)
    def rI(n): return 0.5 * a0 * (3.0 * n / PI) ** (1.0 / 3.0)
    def rHe(p):
        a3 = a0**3
        return 0.30e-9 + (3.0 / (4.0 * PI) * 0.1 * a3 * p) ** (1.0 / 3.0) - (3.0 / (4.0 * PI) * 0.1 * a3) ** (1.0 / 3.0)

    sp = []
    idx = {}
    for n in range(1, N_I + 1):
        idx[("I", n)] = len(sp)
        sp.append(("I", 0, 0, n, rI(n), D0 if n == 1 else 0.0, Em_I1 if n == 1 else 9.99))
    v_em = {1: Em_V1, 2: 0.62, 3: 0.37, 4: 0.48}
    for m in range(1, N_V + 1):
        idx[("V", m)] = len(sp)
        mob = m in v_em
        sp.append(("V", 0, m, 0, rV(m), D0 / m if mob else 0.0, v_em.get(m, 9.99)))
    for p in range(1, N_Hp + 1):
        idx[("Hp", p)] = len(sp)
        mob = p <= 3
        sp.append(("Hp", p, 0, 0, rHe(p), D0 / p if mob else 0.0, Em_He1 if mob else 9.99))
    for p in range(1, N_He + 1):
        for m in range(1, N_VH + 1):
            idx[("HV", p, m)] = len(sp)
            sp.append(("HV", p, m, 0, rV(m), 0.0, 9.99))
    nsp = len(sp)
    t_CI, t_MI, t_CV, t_MV, t_CHV, t_HeHV, t_VHV = range(nsp, nsp + 7)
    ntot = nsp + 7

    D = np.array([d0 * math.exp(-em / (KB * T0)) if d0 > 0 else 0.0 for (_, _, _, _, _, d0, em) in sp])

    # Build sparse reaction tuples
    sinks = []
    for k, (tp, he, v, ii, r, d0, em) in enumerate(sp):
        if D[k] > 0:
            b = bias_I if tp == "I" else 1.0
            sinks.append((k, (b * rho_d + k2_gb) * D[k]))

    bimol = []
    for a in range(nsp):
        for b in range(a, nsp):
            if D[a] == 0 and D[b] == 0:
                continue
            ta, hea, va, ia, ra, _, _ = sp[a]
            tb, heb, vb, ib, rb, _, _ = sp[b]
            if {ta, tb} == {"I", "Hp"}:
                continue
            rate = 4.0 * PI * (ra + rb) * (D[a] + D[b]) * (0.5 if a == b else 1.0)
            if ta == "I" and tb == "I":
                nn = ia + ib
                if nn <= N_I:
                    bimol.append((a, b, idx[("I", nn)], -1, rate, 0, 0, 0))
                else:
                    bimol.append((a, b, -10, -1, rate, 0, 0, nn))
            elif ta == "I" and tb == "V":
                dm = vb - ia
                if dm == 0: bimol.append((a, b, -1, -1, rate, 0, 0, 0))
                elif dm > 0: bimol.append((a, b, idx[("V", dm)], -1, rate, 0, 0, 0))
                else: bimol.append((a, b, idx[("I", -dm)], -1, rate, 0, 0, 0))
            elif ta == "I" and tb == "HV":
                dm = vb - ia
                if dm > 0: bimol.append((a, b, idx[("HV", heb, dm)], -1, rate, 0, 0, 0))
                elif dm == 0: bimol.append((a, b, idx[("Hp", min(heb, N_Hp))], -1, rate, 0, 0, 0))
                else: bimol.append((a, b, idx[("Hp", min(heb, N_Hp))], idx[("I", -dm)], rate, 0, 0, 0))
            elif ta == "V" and tb == "V":
                mm = va + vb
                if mm <= N_V: bimol.append((a, b, idx[("V", mm)], -1, rate, 0, 0, 0))
                else: bimol.append((a, b, -11, -1, rate, 0, mm, 0))
            elif ta == "V" and tb == "Hp":
                if heb <= N_He and va <= N_VH:
                    bimol.append((a, b, idx[("HV", heb, va)], -1, rate, 0, 0, 0))
                else:
                    bimol.append((a, b, -12, -1, rate, heb, va, 0))
            elif ta == "V" and tb == "HV":
                nm = va + vb
                if nm <= N_VH: bimol.append((a, b, idx[("HV", heb, nm)], -1, rate, 0, 0, 0))
                else: bimol.append((a, b, -12, -1, rate, heb, nm, 0))
            elif ta == "Hp" and tb == "Hp":
                np_ = hea + heb
                if np_ <= N_Hp: bimol.append((a, b, idx[("Hp", np_)], -1, rate, 0, 0, 0))
                elif np_ <= N_He: bimol.append((a, b, idx[("HV", np_, 1)], idx[("I", 1)], rate, 0, 0, 0))
                else: bimol.append((a, b, -12, -1, rate, np_, 1, 0))
            elif ta == "Hp" and tb == "HV":
                np_ = hea + heb
                if np_ <= N_He: bimol.append((a, b, idx[("HV", np_, vb)], -1, rate, 0, 0, 0))
                else: bimol.append((a, b, -12, -1, rate, np_, vb, 0))

    def eb_V(m): return 1.73 - 2.59 * (m**(2/3) - (m - 1)**(2/3))
    def eb_I(n):
        if n == 2: return 0.83
        if n == 3: return 0.92
        if n == 4: return 1.64
        frac = (n**(2/3) - (n - 1)**(2/3)) / (2**(2/3) - 1)
        return 3.77 - (3.77 - 0.83) * frac

    heTrap = [0.0, 4.31, 2.90, 2.02, 1.09, 0.58, 0.13, -0.25, -0.59]
    diss = []
    def add_d(src, p1, p2, eb, tm=False):
        if tm and eb < 0: eb = 0.0
        kp = 4.0 * PI * (sp[p1][4] + sp[p2][4]) * (D[p1] + D[p2])
        arg = -eb / (KB * T0)
        if arg > -700:
            diss.append((src, p1, p2, (kp / Omega_a) * math.exp(arg)))

    for n in range(2, N_I + 1): add_d(idx[("I", n)], idx[("I", n - 1)], idx[("I", 1)], eb_I(n))
    for m in range(2, N_V + 1): add_d(idx[("V", m)], idx[("V", m - 1)], idx[("V", 1)], eb_V(m))
    for p in range(2, N_Hp + 1): add_d(idx[("Hp", p)], idx[("Hp", p - 1)], idx[("Hp", 1)], 0.50 if p == 2 else 1.00)
    for p in range(1, min(N_Hp, 8) + 1):
        if p <= N_He: add_d(idx[("Hp", p)], idx[("HV", p, 1)], idx[("I", 1)], heTrap[p], tm=True)
    for p in range(1, N_He + 1):
        for m in range(1, N_VH + 1):
            if m == 1:
                if p <= N_Hp:
                    eb = Eb_He1V1 if p == 1 and Eb_He1V1 > 0.0 else max(-5.0, min(5.0, eb_V(1) + 2.5 * math.log(1.0 + p)))
                    add_d(idx[("HV", p, 1)], idx[("Hp", p)], idx[("V", 1)], eb)
            else:
                eb = max(-5.0, min(5.0, eb_V(m) + 2.5 * math.log(1.0 + p / m)))
                add_d(idx[("HV", p, m)], idx[("HV", p, m - 1)], idx[("V", 1)], eb)
            if m + 1 <= N_VH:
                eb = max(-5.0, min(5.0, 4.88 + 2.59 * (m**(2/3) - (m - 1)**(2/3)) - 2.5 * math.log(1.0 + p / m)))
                if eb < 3.5:
                    add_d(idx[("HV", p, m)], idx[("HV", p, m + 1)], idx[("I", 1)], eb, tm=True)

    prod = [
        (idx[("I", 1)], xi_surv * (1.0 - f_I_cl)),
        (idx[("I", 2)], xi_surv * f_I_cl * 0.50 / 2.0),
        (idx[("I", 3)], xi_surv * f_I_cl * 0.30 / 3.0),
        (idx[("I", 4)], xi_surv * f_I_cl * 0.20 / 4.0),
        (idx[("V", 1)], xi_surv * (1.0 - f_V_cl)),
        (idx[("V", 2)], xi_surv * f_V_cl * 0.60 / 2.0),
        (idx[("V", 3)], xi_surv * f_V_cl * 0.40 / 3.0),
        (idx[("Hp", 1)], he_appm_dpa * 1e-6),
    ]

    # Independent linear operator and stoichiometric columns for two-body events.
    g = np.zeros(ntot)
    for k, w in prod:
        g[k] += rho_a * w
    linear = np.zeros((ntot, ntot))
    for k, ks in sinks:
        linear[k, k] -= ks
    for src, p1, p2, kd in diss:
        linear[src, src] -= kd
        linear[p1, src] += kd
        linear[p2, src] += kd
    stoich = np.zeros((ntot, len(bimol)))
    for j, (a,b,p1,p2,k,the,tv,ti) in enumerate(bimol):
        stoich[a, j] -= 1
        stoich[b, j] -= 1
        if p1 >= 0:
            stoich[p1,j] += 1
        elif p1 == -1:
            pass  # I + V annihilation
        elif p1 == -10:
            stoich[t_CI,j], stoich[t_MI,j] = 1, ti
        elif p1 == -11:
            stoich[t_CV,j], stoich[t_MV,j] = 1, tv
        else:
            assert p1 == -12
            stoich[t_CHV,j], stoich[t_HeHV,j], stoich[t_VHV,j] = 1, the, tv
        if p2 >= 0:
            stoich[p2,j] += 1
    a, b = (np.array([r[i] for r in bimol]) for i in (0,1))
    rates = np.array([r[4] for r in bimol])
    L, S = csr_matrix(linear), csr_matrix(stoich)
    ii, jj = stoich.nonzero()
    coeff = stoich[ii,jj] * rates[jj]
    mob = np.where(D > 0)[0]

    def tails(y, out, jac=False):
        # Piecewise constant radius for each lumped tail, as in the C++ closure.
        for tc, tm, lower in ((t_CI,t_MI,N_I+1), (t_CV,t_MV,N_V+1),
                              (t_CHV,t_VHV,N_V+1)):
            if y[tc] <= 0:
                continue
            rt = rV(int(max(lower, y[tm]/max(y[tc], 1.e-300))+0.5))
            for m in mob:
                tp, he, v, inter, rad, _, _ = sp[m]
                if tp == "Hp" and tc != t_CHV:
                    continue
                z = bias_I if tc == t_CI and tp == "I" else 1.
                k = 4*PI*(rad+rt)*D[m]*z
                dest = t_HeHV if he else tm
                nu = he or (inter - v if tc == t_CI else v - inter)
                if jac:
                    out[m,m] -= k*y[tc]
                    out[m,tc] -= k*y[m]
                    out[dest,m] += nu*k*y[tc]
                    out[dest,tc] += nu*k*y[m]
                else:
                    flux = k*y[m]*y[tc]
                    out[m] -= flux
                    out[dest] += nu*flux

    def rhs(t, y, K):
        out = K*g + L@y + S@(rates*y[a]*y[b])
        tails(y, out)
        return out

    def jac(t, y, K):
        J = linear.copy()
        np.add.at(J, (ii,a[jj]), coeff*y[b[jj]])
        np.add.at(J, (ii,b[jj]), coeff*y[a[jj]])
        tails(y, J, True)
        return csc_matrix(J)

    def totals(y):
        vi = y[N_I+1:N_I+N_V]
        ic = y[1:N_I]
        hv = y[t_CI-N_He*N_VH:t_CI].reshape(N_He,N_VH)
        nv = vi.sum() + y[t_CV]
        mv = np.arange(2,N_V+1) @ vi + y[t_MV]
        mhv = hv.sum(axis=0) @ np.arange(1,N_VH+1) + y[t_VHV]
        return {
            "C_I1": y[idx[("I",1)]], "C_V1": y[idx[("V",1)]],
            "C_He1": y[idx[("Hp",1)]], "N_Icl": ic.sum()+y[t_CI],
            "N_Vcl": nv, "N_HV": hv.sum()+y[t_CHV],
            "N_HV_strict": hv[1:,1:].sum(), "swelling": Omega_a*(mv+mhv)
        }

    def threshold_mv(y):
        v_all = y[N_I:N_I+N_V]
        hv = y[t_CI-N_He*N_VH:t_CI].reshape(N_He, N_VH).sum(axis=0)
        out = {}
        for m_min in range(1, N_VH + 1):
            m_b = max(2, m_min)
            mv_b = float(np.arange(m_b, N_V + 1) @ v_all[m_b - 1:] + y[t_MV])
            mv_h = float(np.arange(m_min, N_VH + 1) @ hv[m_min - 1:] + y[t_VHV])
            out[m_min] = mv_b + mv_h
        return out

    return rhs, jac, totals, threshold_mv, ntot


def comparison(case):
    he, eb = BINDINGS[case.kind]
    rhs, jac, totals, threshold_mv, n = kinetics(T0=case.T, he_appm_dpa=he, Eb_He1V1=eb)
    rows = read(STATES / (case.name+".csv"))
    width, K = 1.e-6, 4.2e-8
    zero = np.zeros(n)
    def solve(y, source, times):
        sol = solve_ivp(rhs, (0., times[-1]), y, method="BDF", jac=jac, args=(source,),
                        rtol=1.e-8, atol=0.01, t_eval=times)
        if not sol.success or sol.t[-1] != times[-1] or not np.all(np.isfinite(sol.y)):
            raise RuntimeError(sol.message)
        return sol.y.T
    def record(label, target, pred, start):
        ref = measure(target,"ref")
        out = dict(case=case.name, sample=label, initial=start, t=target["t_end"])
        for field, x in totals(pred).items():
            val = ref[field]
            out[field+"_BDF"] = float(x)
            out[field+"_LSODA"] = val
            # Suppress relative errors for sub-tolerance populations.
            out[field+"_err"] = abs(x/val-1.) if val is not None and (
                (field=="swelling" and val>0) or val>1.) else None
        return out

    thresh_rows = []
    def record_thresh(label, target, pred, start):
        if case not in CORE:
            return
        mv_bdf = threshold_mv(pred)
        for m_min in range(1, 13):
            ref = threshold_totals(target, m_min)["M_tot"]
            x = mv_bdf[m_min]
            thresh_rows.append(dict(
                case=case.name, sample=label, initial=start, t=target["t_end"],
                m_min=m_min, M_tot_BDF=x, M_tot_LSODA=ref,
                M_tot_err=abs(x/ref - 1.) if ref > 1. else None))

    times = [200.] if case.duration == 200 else [200.,1000.]
    out_rows = []
    for t,y in zip(times,solve(zero, K, times)):
        tgt = endpoint(rows,int(t),0)
        out_rows.append(record(f"continuous_{int(t)}",tgt,y,"zero"))
        record_thresh(f"continuous_{int(t)}",tgt,y,"zero")
    for i in [1]+list(map(int,times)):
        if i == 1:
            prev, start = zero, "zero"
        else:
            before = endpoint(rows,i-1,1)
            prev = np.array([float(before[key]) for key in case.columns[:n]])
            start = f"LSODA_cycle_{i-1}"
        after_on, = solve(prev,K/width,[width])
        samples = [r for r in rows if int(r["cycle"])==i and int(r["pulsed"])]
        samples.sort(key=lambda r:float(r["delay_s"]))
        predicted = solve(after_on,0.,[float(r["delay_s"]) for r in samples])
        for r, y in zip(samples,predicted):
            lbl = f"cycle_{i}_{r['delay_s']}"
            out_rows.append(record(lbl,r,y,start))
            if i in (200, 1000) and math.isclose(float(r["delay_s"]), 1.0 - width):
                record_thresh(lbl,r,y,start)
    return out_rows, thresh_rows


def cycle_average_200(case):
    """Exact augmented-ODE cycle-200 time average of M_V(t; m_min) for m_min=1..12."""
    he, eb = BINDINGS[case.kind]
    rhs0, jac0, totals, threshold_mv, n = kinetics(T0=case.T, he_appm_dpa=he, Eb_He1V1=eb)
    N_I, N_V, N_Hp, N_He, N_VH = 24, 24, 8, 8, 12
    nsp = N_I + N_V + N_Hp + N_He * N_VH
    t_MV, t_VHV = nsp + 3, nsp + 6
    P = np.zeros((12, n))
    for m_min in range(1, 13):
        mb = max(2, m_min)
        for m in range(mb, N_V + 1):
            P[m_min - 1, N_I + (m - 1)] = float(m)
        P[m_min - 1, t_MV] = 1.0
        for p in range(1, N_He + 1):
            for m in range(m_min, N_VH + 1):
                P[m_min - 1, N_I + N_V + N_Hp + (p - 1) * N_VH + (m - 1)] = float(m)
        P[m_min - 1, t_VHV] = 1.0
    P_sp = csr_matrix(P)
    Z12 = csr_matrix((12, 12))
    Zn12 = csr_matrix((n, 12))

    def aug_rhs(t, z, Kval):
        y = z[:n]
        return np.concatenate((rhs0(t, y, Kval), P @ y))

    def aug_jac(t, z, Kval):
        return bmat([[jac0(t, z[:n], Kval), Zn12], [P_sp, Z12]], format="csc")

    rows = read(STATES / (case.name + ".csv"))
    width, K, off = 1.e-6, 4.2e-8, 1.0 - 1.e-6
    prev_p = endpoint(rows, 199, 1)
    y199_p = np.array([float(prev_p[k]) for k in case.columns[:n]])
    z0_p = np.concatenate((y199_p, np.zeros(12)))
    integ_p = {}
    for rt in (1.e-8, 1.e-9):
        s_on = solve_ivp(aug_rhs, (0., width), z0_p, method="BDF", jac=aug_jac,
                         args=(K / width,), rtol=rt, atol=0.01)
        s_off = solve_ivp(aug_rhs, (0., off), s_on.y[:, -1], method="BDF", jac=aug_jac,
                          args=(0.,), rtol=rt, atol=0.01)
        if not (s_on.success and s_off.success):
            raise RuntimeError((case.name, "cycle_avg_p", rt))
        integ_p[rt] = s_off.y[n:, -1]

    prev_c = endpoint(rows, 199, 0)
    y199_c = np.array([float(prev_c[k]) for k in case.columns[:n]])
    sc = solve_ivp(aug_rhs, (0., 1.0), np.concatenate((y199_c, np.zeros(12))),
                   method="BDF", jac=aug_jac, args=(K,), rtol=1.e-9, atol=0.01)
    if not sc.success:
        raise RuntimeError((case.name, "cycle_avg_c"))
    mc_avg = sc.y[n:, -1]
    rc200, rp200 = endpoint(rows, 200, 0), endpoint(rows, 200, 1)
    out = []
    for m_min in range(1, 13):
        mp_a = float(integ_p[1.e-9][m_min - 1])
        mc_a = float(mc_avg[m_min - 1])
        mc_200 = threshold_totals(rc200, m_min)["M_tot"]
        mp_200 = threshold_totals(rp200, m_min)["M_tot"]
        tol_diff = abs(integ_p[1.e-9][m_min - 1] / integ_p[1.e-8][m_min - 1] - 1.0)
        out.append(dict(
            case=case.name, kind=case.kind, m_min=m_min,
            M_p_end=mp_200, M_c_200=mc_200, R_end=mp_200 / mc_200,
            M_p_avg=mp_a, M_c_avg=mc_a,
            R_avg_vs_200=mp_a / mc_200, R_avg_vs_cavg=mp_a / mc_a,
            tol_diff=float(tol_diff),
        ))
    return out


def full_200_check(case):
    """Integrate all 200 pulsed cycles and continuous 200 s from zero in BDF."""
    he, eb = BINDINGS[case.kind]
    rhs, jac, totals, threshold_mv, n = kinetics(T0=case.T, he_appm_dpa=he, Eb_He1V1=eb)
    rows = read(STATES / (case.name + ".csv"))
    width, K, off = 1.e-6, 4.2e-8, 1.0 - 1.e-6
    y = np.zeros(n)
    for i in range(1, 201):
        s_on = solve_ivp(rhs, (0., width), y, method="BDF", jac=jac,
                         args=(K / width,), rtol=1.e-7, atol=0.1, t_eval=[width])
        if not s_on.success:
            raise RuntimeError((case.name, i, "on", s_on.message))
        s_off = solve_ivp(rhs, (0., off), s_on.y[:, -1], method="BDF", jac=jac,
                          args=(0.,), rtol=1.e-7, atol=0.1, t_eval=[off])
        if not s_off.success:
            raise RuntimeError((case.name, i, "off", s_off.message))
        y = s_off.y[:, -1]
    sc = solve_ivp(rhs, (0., 200.), np.zeros(n), method="BDF", jac=jac,
                   args=(K,), rtol=1.e-7, atol=0.1, t_eval=[200.])
    if not sc.success:
        raise RuntimeError((case.name, "cont", sc.message))
    yc = sc.y[:, -1]
    rp, rc = endpoint(rows, 200, 1), endpoint(rows, 200, 0)
    tp_bdf, tc_bdf = threshold_mv(y), threshold_mv(yc)
    out = []
    for m_min in range(1, 13):
        mp_ls = threshold_totals(rp, m_min)["M_tot"]
        mc_ls = threshold_totals(rc, m_min)["M_tot"]
        mp_b, mc_b = tp_bdf[m_min], tc_bdf[m_min]
        r_ls, r_b = mp_ls / mc_ls, mp_b / mc_b
        out.append(dict(
            case=case.name, m_min=m_min,
            M_p_BDF=mp_b, M_p_LSODA=mp_ls, M_p_err=abs(mp_b / mp_ls - 1.),
            M_c_BDF=mc_b, M_c_LSODA=mc_ls, M_c_err=abs(mc_b / mc_ls - 1.),
            R_S_BDF=r_b, R_S_LSODA=r_ls, R_S_err=abs(r_b / r_ls - 1.),
        ))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names",nargs="*")
    parser.add_argument("--full200", action="store_true",
                        help="also run full 200-cycle end-to-end BDF from zero for CORE")
    args = parser.parse_args()
    out, thresh = [], []
    for case in CORE + OTHER_T:
        if args.names and case.name not in args.names:
            continue
        print("BDF check",case.name,flush=True)
        o, t = comparison(case)
        out.extend(o)
        thresh.extend(t)
    for k in out[0]:
        if k.endswith("_err"):
            print(k, max([r[k] for r in out if r[k] is not None],default=None))
    if thresh:
        print("threshold M_tot_err max", max(r["M_tot_err"] for r in thresh if r["M_tot_err"] is not None))
    if not args.names:
        write(DATA / "bdf_check.csv", out)
        write(DATA / "bdf_thresholds.csv", thresh)
        cyc = []
        for case in CORE:
            print("Cycle-200 average BDF:", case.name, flush=True)
            cyc.extend(cycle_average_200(case))
        print("cycle_avg max tol_diff", max(r["tol_diff"] for r in cyc))
        write(DATA / "cycle_avg.csv", cyc)
    if args.full200:
        full = []
        for case in CORE:
            if args.names and case.name not in args.names:
                continue
            print("Full 200-cycle BDF from zero:", case.name, flush=True)
            full.extend(full_200_check(case))
        print("full200 R_S_err max", max(r["R_S_err"] for r in full))
        if not args.names:
            write(DATA / "bdf_full200.csv", full)

if __name__ == "__main__":
    main()

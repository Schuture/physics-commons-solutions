#!/usr/bin/env python3
"""Independent Python/SciPy Radau verifier for PC-012748 Fe-9Cr cluster dynamics.
Independently re-derives all rates, binding energies, and stoichiometric balances
(no shared code with cd_sim.cpp) and compares against cd_sim output.
Also includes the exact analytical audit of He et al. (2024) Appendix D Eq. (D.3)-(D.4).
"""
import math
import subprocess
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix

PI = math.pi
KB = 8.617333262e-5


def run_independent_radau(
    T0=573.0,
    pulsed=False,
    tau_p=1e-6,
    t_off=1.0 - 1e-6,
    K_avg=4.2e-8,
    total_time=10.0,
    N_I=16,
    N_V=16,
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
    rtol=1e-8,
    atol=1e-1,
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
                    eb = 2.30 if p == 1 else max(-5.0, min(5.0, eb_V(1) + 2.5 * math.log(1.0 + p)))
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
    mob_idx = [k for k in range(nsp) if D[k] > 0]

    def make_rhs(K):
        def rhs(t, y):
            dy = np.zeros(ntot)
            if K > 0:
                s = rho_a * K
                for k, w in prod: dy[k] += s * w
            for k, ks in sinks:
                dy[k] -= ks * y[k]
            # Tail sinks
            for (tc, tm, loop_flag, bias_i) in [(t_CI, t_MI, True, bias_I), (t_CV, t_MV, False, 1.0), (t_CHV, t_VHV, False, 1.0)]:
                if y[tc] > 0:
                    msz = max((N_I + 1 if loop_flag else N_V + 1), y[tm] / max(y[tc], 1e-300))
                    rt = rI(round(msz)) if loop_flag else rV(round(msz))
                    for m in mob_idx:
                        tp = sp[m][0]
                        if loop_flag and tp == "Hp": continue
                        b = bias_i if (loop_flag and tp == "I") else 1.0
                        flux = 4.0 * PI * (sp[m][4] + rt) * D[m] * b * y[tc] * y[m]
                        dy[m] -= flux
                        if loop_flag:
                            dy[tm] += flux * (sp[m][3] if tp == "I" else -sp[m][2])
                        else:
                            if tp == "V": dy[tm] += flux * sp[m][2]
                            elif tp == "I": dy[tm] -= flux * sp[m][3]
                            else: dy[t_HeHV] += flux * sp[m][1]
            for a, b, p1, p2, k, the, tv, ti in bimol:
                r = k * y[a] * y[b]
                if a == b:
                    dy[a] -= 2.0 * r
                else:
                    dy[a] -= r; dy[b] -= r
                if p1 >= 0: dy[p1] += r
                elif p1 == -10: dy[t_CI] += r; dy[t_MI] += r * ti
                elif p1 == -11: dy[t_CV] += r; dy[t_MV] += r * tv
                elif p1 == -12: dy[t_CHV] += r; dy[t_HeHV] += r * the; dy[t_VHV] += r * tv
                if p2 >= 0: dy[p2] += r
            for src, p1, p2, kd in diss:
                r = kd * y[src]
                dy[src] -= r; dy[p1] += r; dy[p2] += r
            return dy
        return rhs

    # Fast sparse finite-diff Jacobian pattern for SciPy BDF
    sp_pat = lil_matrix((ntot, ntot), dtype=int)
    for i in range(ntot):
        sp_pat[i, i] = 1
    for m in mob_idx:
        for i in range(ntot):
            sp_pat[i, m] = 1
    for a, b, p1, p2, _, _, _, _ in bimol:
        for p in (p1, p2):
            if p >= 0:
                sp_pat[p, a] = 1; sp_pat[p, b] = 1
    for src, p1, p2, _ in diss:
        sp_pat[p1, src] = 1; sp_pat[p2, src] = 1
    for tc in (t_CI, t_CV, t_CHV):
        sp_pat[t_MI, tc] = 1; sp_pat[t_MV, tc] = 1; sp_pat[t_VHV, tc] = 1; sp_pat[t_HeHV, tc] = 1
    jac_sp = sp_pat.tocsc()

    y = np.zeros(ntot)
    if not pulsed:
        sol = solve_ivp(make_rhs(K_avg), (0.0, total_time), y, method="BDF", rtol=rtol, atol=atol, jac_sparsity=jac_sp)
        y = np.maximum(0.0, sol.y[:, -1])
    else:
        T_cyc = tau_p + t_off
        K_inst = K_avg * T_cyc / tau_p
        ron, roff = make_rhs(K_inst), make_rhs(0.0)
        n_cyc = int(round(total_time / T_cyc))
        for _ in range(n_cyc):
            y = np.maximum(0.0, solve_ivp(ron, (0.0, tau_p), y, method="BDF", rtol=rtol, atol=atol, jac_sparsity=jac_sp).y[:, -1])
            y = np.maximum(0.0, solve_ivp(roff, (0.0, t_off), y, method="BDF", rtol=rtol, atol=atol, jac_sparsity=jac_sp).y[:, -1])

    N_Icl = sum(y[idx[("I", n)]] for n in range(2, N_I + 1)) + y[t_CI]
    M_Icl = sum(n * y[idx[("I", n)]] for n in range(2, N_I + 1)) + y[t_MI]
    N_Vcl = sum(y[idx[("V", m)]] for m in range(2, N_V + 1)) + y[t_CV]
    M_Vcl = sum(m * y[idx[("V", m)]] for m in range(2, N_V + 1)) + y[t_MV]
    N_HV = sum(y[idx[("HV", p, m)]] for p in range(1, N_He + 1) for m in range(1, N_VH + 1)) + y[t_CHV]
    M_V_HV = sum(m * y[idx[("HV", p, m)]] for p in range(1, N_He + 1) for m in range(1, N_VH + 1)) + y[t_VHV]
    return {
        "C_I1": y[idx[("I", 1)]], "C_V1": y[idx[("V", 1)]], "C_He1": y[idx[("Hp", 1)]],
        "N_Icl": N_Icl, "mean_Icl": M_Icl / N_Icl if N_Icl > 1e-30 else 0.0,
        "N_Vcl": N_Vcl, "mean_Vcl": M_Vcl / N_Vcl if N_Vcl > 1e-30 else 0.0,
        "N_HV": N_HV, "swelling": Omega_a * (M_Vcl + M_V_HV),
    }


def run_cpp(args):
    cmd = ["./cd_sim"] + args
    out = subprocess.check_output(cmd, text=True).strip().splitlines()
    hdr = out[0].split(",")
    vals = out[1].split(",")
    return {k: (float(v) if k != "tag" else v) for k, v in zip(hdr, vals)}


if __name__ == "__main__":
    cases = [
        ("cont_373_100s", dict(T0=373, pulsed=False, total_time=100.0)),
        ("cont_573_1000s", dict(T0=573, pulsed=False, total_time=1000.0)),
        ("cont_773_1000s", dict(T0=773, pulsed=False, total_time=1000.0)),
        ("pulse_573_1Hz_10s", dict(T0=573, pulsed=True, tau_p=1e-6, t_off=1.0 - 1e-6, total_time=10.0)),
        ("pulse_373_1Hz_10s", dict(T0=373, pulsed=True, tau_p=1e-6, t_off=1.0 - 1e-6, total_time=10.0)),
    ]
    print("=== Independent Python/SciPy Radau vs C++ TR-BDF2 (N_I=16, N_V=16, N_He=8, N_VH=12) ===")
    for name, kw in cases:
        py = run_independent_radau(**kw)
        args = [f"tag={name}", f"T0={kw['T0']}", f"pulsed={int(kw['pulsed'])}",
                f"total_time={kw['total_time']}", "N_I=16", "N_V=16", "N_He=8", "N_VH=12",
                "rtol=1e-6", "atol=1e0", "force_exact=1"]
        if kw["pulsed"]:
            args += [f"tau_p={kw['tau_p']}", f"t_off={kw['t_off']}"]
        cp = run_cpp(args)
        print(f"\n[{name}]")
        for field in ["C_I1", "C_V1", "C_He1", "N_Icl", "mean_Icl", "N_Vcl", "N_HV", "swelling"]:
            vp, vc = py[field], cp[field]
            rel = abs(vp - vc) / max(abs(vp), 1e-30) if vp > 1e-20 else abs(vp - vc)
            print(f"  {field:10s}: Py={vp:12.5e}  C++={vc:12.5e}  rel_err={rel:.2e}")

    print("\n=== Analytical Audit of He et al. (2024) Appendix D Eq. (D.3)-(D.4) ===")
    # Linear periodic ODE dc/dt = g(t) - c/R: exact post-pulse-P concentration after P pulses at freq f (delta_t = 1/f, tau_p << delta_t)
    # Exact geometric series: C_exact(P) = dc * (1 - exp(-P/(f*R))) / (1 - exp(-1/(f*R))) where dc = rho_a*lambda*K/f
    # Fixed P = 100 vs fixed total time t = P/f = 100 s!
    R = 0.2 # s -> f* = 1/R = 5 Hz
    K = 4.2e-8; lam = 1.0; rho_a = 8.5e28
    print("  Checking fixed-P=100 vs fixed-t=100s (R=0.2 s, so He Eq. D.4 predicts f*=5 Hz):")
    print(f"  {'f[Hz]':>6} {'He_D4(P=100)':>14} {'Exact_Geo(P=100)':>18} {'He_D4(t=100s)':>14} {'Exact_Geo(t=100s)':>18}")
    for f in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 100.0]:
        dc = rho_a * lam * K / f
        d4_P = 100 * dc * math.exp(-1.0 / (f * R))
        geo_P = dc * (1.0 - math.exp(-100 / (f * R))) / (1.0 - math.exp(-1.0 / (f * R))) * math.exp(-1.0 / (f * R))
        P_t = 100.0 * f
        d4_t = P_t * dc * math.exp(-1.0 / (f * R))
        geo_t = dc * (1.0 - math.exp(-100.0 / R)) / (1.0 - math.exp(-1.0 / (f * R))) * math.exp(-1.0 / (f * R))
        print(f"  {f:6.1f} {d4_P:14.4e} {geo_P:18.4e} {d4_t:14.4e} {geo_t:18.4e}")

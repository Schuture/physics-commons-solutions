#!/usr/bin/env python3
"""
Independent pure-Python unmerged-cohort reference check for cirrus_parcel.c.

Verifies that the fixed log-radius moving-center bin scheme in cirrus_parcel.c
(two strictly separate HOM/HET pools, N_R=160 per origin) matches a completely
independent pure-Python Lagrangian solver that keeps every nucleated ice cohort
unmerged (zero bin merging), at T=192 K, P=100 hPa, Si0=1.50, w=0.12 m/s,
n_dbin=1, enable_lh=0 across dt = 1.0, 0.5, 0.25, 0.1 s (both equilibrium and
kinetic droplet modes). Also checks mass conservation in the closed parcel.
"""
import argparse, ctypes, json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from validate_model import ParcelOut, load_lib, default_cfg

G_ACC = 9.80665
C_P = 1004.64
R_D = 287.05
R_V = 461.50
EPS_W = R_D / R_V
L_S = 2.834e6
L_V = 2.501e6
RHO_I = 917.0
RHO_W = 1000.0
A_W = 1.0e-9
A_I = 2.0e-9


def e_ice(T):
    return math.exp(9.550426 - 5723.265 / T + 3.53068 * math.log(T) - 0.00728332 * T)


def e_liq(T):
    return math.exp(
        54.842763 - 6763.22 / T - 4.21 * math.log(T) + 0.000367 * T
        + math.tanh(0.0415 * (T - 218.8))
        * (53.878 - 1331.22 / T - 9.44523 * math.log(T) + 0.014025 * T)
    )


def j_hom(daw):
    if daw <= 0.255:
        return 0.0
    x = min(daw, 0.34)
    l10 = -906.7 + 8502.0 * x - 26924.0 * x * x + 29180.0 * x * x * x
    if l10 < -30.0:
        return 0.0
    return 10.0 ** (min(l10, 16.0) + 6.0)


def eq_vol(Sw, Vsol, kappa):
    Sw = min(max(Sw, 0.01), 0.9999)
    Vw = max(Vsol * kappa * Sw / (1.0 - Sw), 0.05 * Vsol)
    for _ in range(25):
        rw = (3.0 * (Vw + Vsol) / (4.0 * math.pi)) ** (1.0 / 3.0)
        aw_t = min(max(Sw / math.exp(A_W / rw), 0.01), 0.9999)
        Vw_new = Vsol * kappa * aw_t / (1.0 - aw_t)
        if abs(Vw_new - Vw) < 1e-9 * (Vw + 1e-30):
            return Vw_new
        Vw = 0.5 * (Vw + Vw_new)
    return Vw


def run_python_unmerged(T0, P0, Si0, w, dt, t_max=1800.0, use_eq_drop=1):
    T, P = T0, P0
    rho0 = P / (R_D * T)
    ei0, ew0 = e_ice(T), e_liq(T)
    qv = Si0 * (EPS_W * ei0 / P)
    N_aer, r_dry, kappa, alpha_d, alpha_w = 500e6, 20e-9, 0.5, 0.7, 1.0
    Vsol = (4.0 / 3.0) * math.pi * r_dry ** 3
    eta_d = N_aer / rho0
    qw_d = eta_d * RHO_W * eq_vol((Si0 * ei0) / ew0, Vsol, kappa)
    q_tot0 = qv + qw_d

    cohorts = []  # list of [eta, q, r] — NEVER merged
    N_hom_cum = 0.0
    Si_peak = Si0
    nuc = False
    max_merr = 0.0
    n_steps = int(math.ceil(t_max / dt))
    inv_43pi_ri = 3.0 / (4.0 * math.pi * RHO_I)

    for _ in range(n_steps):
        T -= (G_ACC / C_P) * w * dt
        P *= math.exp(-(G_ACC / (R_D * T)) * w * dt)
        rho_a = P / (R_D * T)
        ei, ew = e_ice(T), e_liq(T)
        qsi, qsw = EPS_W * ei / P, EPS_W * ew / P
        Dv = 2.11e-5 * (T / 273.15) ** 1.94 * (101325.0 / P)
        Ka = 4.39e-3 + 7.1e-5 * T
        aw_ice = ei / ew
        vbar_v = math.sqrt(8.0 * R_V * T / math.pi)
        ell_v, lam_v = 4.0 * Dv / vbar_v, 3.0 * Dv / vbar_v
        vbar_a = math.sqrt(8.0 * R_D * T / math.pi)
        ell_t, lam_t = 4.0 * Ka / (rho_a * C_P * vbar_a), 3.0 * Ka / (rho_a * C_P * vbar_a)
        g_i1 = (R_V * T) / (Dv * ei)
        g_i2 = (L_S / (Ka * T)) * (L_S / (R_V * T) - 1.0)
        g_w1 = (R_V * T) / (Dv * ew)
        g_w2 = (L_V / (Ka * T)) * (L_V / (R_V * T) - 1.0)

        Si = qv / qsi
        if Si > Si_peak:
            Si_peak = Si

        sum_k = 0.0
        sum_keq = 0.0
        ks = []
        Kis = []
        for eta, q, r in cohorts:
            rr = max(r, 1e-10)
            Gi = 1.0 / (g_i1 * (rr / (rr + lam_v) + (ell_v / alpha_d) / rr)
                        + g_i2 * (rr / (rr + lam_t) + (ell_t / 0.7) / rr))
            kj = (4.0 * math.pi * r * eta * Gi) / qsi
            Ki = (1.0 + A_I / rr) if rr > 1e-6 else math.exp(A_I / max(r, 1e-9))
            ks.append(kj); Kis.append(Ki)
            sum_k += kj; sum_keq += kj * Ki * qsi

        km_lim = aw_cur = 0.0
        if not use_eq_drop and eta_d > 0.0:
            Vw = max(qw_d / (RHO_W * eta_d), 1e-30)
            kV = kappa * Vsol
            rw = (3.0 * (Vw + Vsol) / (4.0 * math.pi)) ** (1.0 / 3.0)
            aw = Vw / (Vw + kV)
            rr = max(rw, 1e-10)
            Kw = math.exp(A_W / max(rw, 1e-9))
            Gw = 1.0 / (g_w1 * (rr / (rr + lam_v) + (ell_v / alpha_w) / rr)
                        + g_w2 * (rr / (rr + lam_t) + ell_t / rr))
            km = (4.0 * math.pi * rw * eta_d * Gw) / qsw
            aw_cur = aw * Kw
            daw_dq = kV / ((Vw + kV) ** 2 * RHO_W * eta_d)
            km_lim = km / (1.0 + km * qsw * Kw * daw_dq * dt)
            sum_k += km_lim; sum_keq += km_lim * aw_cur * qsw

        qv_new = max((qv + dt * sum_keq) / (1.0 + dt * sum_k), 0.0)

        dq_dep = 0.0
        next_cohorts = []
        for (eta, q, r), kj, Ki in zip(cohorts, ks, Kis):
            dqj = dt * kj * (qv_new - Ki * qsi)
            if q + dqj <= 1e-30:
                dq_dep -= q
            else:
                q_n = q + dqj
                dq_dep += dqj
                next_cohorts.append([eta, q_n, (inv_43pi_ri * (q_n / eta)) ** (1.0 / 3.0)])
        cohorts = next_cohorts

        if not use_eq_drop:
            dqm = dt * km_lim * (qv_new - aw_cur * qsw)
            q_min = 0.01 * Vsol * RHO_W * eta_d
            if qw_d + dqm < q_min:
                dq_con = q_min - qw_d; qw_d = q_min
            else:
                qw_d += dqm; dq_con = dqm
        else:
            q_new = eta_d * RHO_W * eq_vol((qv_new * P) / (EPS_W * ew), Vsol, kappa)
            dq_con = q_new - qw_d; qw_d = q_new

        qv = max(qv - dq_dep - dq_con, 0.0)
        Si = qv / qsi
        if Si > Si_peak:
            Si_peak = Si

        if T <= 238.0 and eta_d > 0.0:
            Vw = qw_d / (RHO_W * eta_d)
            aw = Vw / (Vw + kappa * Vsol)
            J = j_hom(aw - aw_ice)
            if J > 0.0:
                jhom = Vw * J
                f_frz = 1.0 if (jhom * dt > 50.0) else (1.0 - math.exp(-jhom * dt))
                if f_frz > 1e-18 and (eta_d * f_frz * rho0) > 1e-6:
                    d_eta = eta_d * f_frz
                    d_qw = qw_d * f_frz
                    eta_d -= d_eta; qw_d -= d_qw
                    cohorts.append([d_eta, d_qw, (inv_43pi_ri * (d_qw / d_eta)) ** (1.0 / 3.0)])
                    N_hom_cum += d_eta * rho0

        qi = sum(c[1] for c in cohorts)
        max_merr = max(max_merr, abs((qv + qw_d + qi) - q_tot0) / q_tot0)
        if N_hom_cum >= 1.0:
            nuc = True
        if nuc and Si < Si_peak - 0.025:
            break

    return N_hom_cum * 1e-6, max_merr, len(cohorts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "data", "unmerged_ref_check.json"))
    args = ap.parse_args()
    lib = load_lib()
    out = {"eq_drop_192K_Si150": [], "kin_drop_192K_Si150": []}
    for label, eq in [("eq_drop_192K_Si150", 1), ("kin_drop_192K_Si150", 0)]:
        print(f"=== Independent Pure-Python Unmerged Reference Check ({label}) ===")
        for dt in [1.0, 0.5, 0.25, 0.1]:
            c = default_cfg()
            c.T0 = 192.0; c.P0 = 10000.0; c.Si0 = 1.50; c.het_mode = -1
            c.n_dbin = 1; c.enable_lh = 0; c.use_eq_drop = eq; c.alpha_d = 0.7
            c.w_mode = 0; c.w_bg = 0.12; c.dt = dt; c.t_max = 1800.0
            c.sim_mode = 0; c.dSi_stop = 0.025; c.max_coh = 160
            o = ParcelOut()
            lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(o))
            c_cm3 = float(o.N_hom_tot * 1e-6)
            py_cm3, py_merr, n_coh = run_python_unmerged(192.0, 10000.0, 1.50, 0.12, dt, 1800.0, eq)
            rel_pct = 100.0 * abs(c_cm3 - py_cm3) / py_cm3
            row = {
                "dt": dt, "c_bins_cm3": round(c_cm3, 4), "py_unmerged_cm3": round(py_cm3, 4),
                "rel_diff_pct": round(rel_pct, 4), "c_mass_err": float(o.mass_err_rel),
                "py_mass_err": float(py_merr), "n_unmerged_cohorts": n_coh,
            }
            out[label].append(row)
            print(f"  dt={dt:4.2f}s: C(N_R=160)={c_cm3:.4f} vs Py(unmerged,{n_coh} coh)={py_cm3:.4f} cm^-3 (diff={rel_pct:.3f}%, merr={o.mass_err_rel:.1e})")
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()

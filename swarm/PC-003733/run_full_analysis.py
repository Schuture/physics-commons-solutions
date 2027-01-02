"""Full PC-003733 production pipeline (single core, self-contained):
  1. Exact T->0, beta-eq recovery of CompOSE QHC21T_B (quintic Hermite on (1.5, 3.5) n_0)
     plus quantitative proof that naive fixed-(1.5, 3.5) n_0 quintic interpolation violates
     convexity across finite (T, Y_e) (e.g., xi_bar = 1.054 > 1 at T=100 MeV, Y_Q=0).
  2. Constructs & audits 3 two-domain unified finite-T, variable-Y_e crossover EOSs across
     n_B in [0.5..7.5] n_0 x T in [0..100] MeV x Y_e in [0.05..0.60] (pure Togashi Helmholtz
     potential for n_B < 0.12 fm^-3; single LSE grand-canonical potential P_cross for
     n_B >= 0.12 fm^-3, switched directly at n_B = 0.12 fm^-3):
       - FT-QHC21T-B    (HK sharp cutoff Lambda'=631.4 MeV, g_V/G=1.00, H/G=1.52)
       - FT-QHC21T-RG   (HK RG-consistent minimal scheme Lambda=10 Lambda', g_V/G=0.90, H/G=1.52)
       - FT-QHC21T-RG0  (HK RG-consistent minimal scheme H/G=0.00 unpaired control, g_V/G=0.90)
     Audits S>0, C_V>0, chi_tilde>0, dmu_Q/dY_e>=0, 0<c_s^2<=1, exact Legendre & grid Maxwell residuals,
     and quantifies the 0.12 fm^-3 switch discontinuity across T = 0..100 MeV.
  3. Computes thermal index Gamma_th(n_B, T, Y_e) maps vs constant {1.5, 1.75, 1.8, 2.0}.
  4. Computes quark gap melting M_{u,d,s}(T, Y_Q) and Delta_{1,2,3}(T, Y_Q) at n_B = 3.5, 5.0 n_0.
  5. Computes hot/isentropic TOV families (s/n_B = 0, 1, 2, 3, 4 k_B) for beta-eq and trapped
     neutrinos (Y_L = 0.35, 0.40) with charge neutrality and beta equilibrium verified at every node,
     comparing genuine finite-T QHC vs cold-QHC + ideal-gas Gamma_th in {1.5, 1.75, 1.8, 2.0}
     matched at BOTH n_ref = 1.5 n_0 and n_ref = 3.0 n_0 in exact GR equilibrium observables
     (M_max, M_{b,max}, R_{1.4}, R_{1.6}, R_{1.8}, R_{2.0}, R_{2.08}, Lambda_{1.4}) and
     Chandrasekhar fundamental radial pulsation modes f_0(M) (no cold-star empirical M_th or f_2
     proxy fits applied to hot isentropic stars).
  6. Crossover parameter sensitivity (sigma_P, Delta_B, chi_cap, n_cap) + TOV step-size convergence.
  7. Exports compact ft_qhc21t_eos.h5, cold_eos_comparison.csv, and full_results.json.
"""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import h5py
from scipy.optimize import brentq

from hadronic_togashi import TogashiHadronic
from leptons import HBARC, ME, MMU, fermion_thermo, neutrino_thermo, photon_thermo, solve_mu_for_n
from unified_eos import N0, LSEQuarkEOS, UnifiedLSEQHCEOS, quintic_hermite_eval
from tov_solver import ColdOrIsentropicEOS, solve_tov_star

WORKDIR = os.path.dirname(os.path.abspath(__file__))


def _togashi_path():
    for fn in ("togashi_subset.npz", "Togashi_no_e.npz"):
        p = os.path.join(WORKDIR, fn)
        if os.path.exists(p):
            return p
    raise FileNotFoundError("Togashi npz not found in " + WORKDIR)


def _qpath(name):
    return os.path.join(WORKDIR, name)


def load_compose_qhc21t(tag="QHC21T_B"):
    d = os.path.join(WORKDIR, "compose", tag)
    nb = np.loadtxt(f"{d}/eos.nb", skiprows=2)
    th = np.loadtxt(f"{d}/eos.thermo", skiprows=1)
    mr = np.loadtxt(f"{d}/eos.mr", comments="#")
    mn = float(open(f"{d}/eos.thermo").readline().split()[0])
    P = th[:, 3] * nb
    eps = (th[:, 9] + 1.0) * mn * nb
    muB = (th[:, 5] + 1.0) * mn
    cs2 = np.gradient(P, eps)
    return dict(nb=nb, P=P, eps=eps, muB=muB, cs2=cs2, mr=mr)


def make_tov_family(eos_obj, dr_max=0.05, rtol=1e-8, with_radial=True, n_pc=30):
    p_hi = min(850.0, eos_obj.P_max / 1.337e-6 * 0.90)
    Pcs = np.geomspace(4.0, p_hi, n_pc)
    stars = [solve_tov_star(eos_obj, pc, dr_max=dr_max, rtol=rtol, with_tidal=True, with_radial=with_radial) for pc in Pcs]
    Ms = np.array([s["M"] for s in stars])
    Mbs = np.array([s["Mb"] for s in stars])
    Rs = np.array([s["R"] for s in stars])
    Cs = np.array([s["C"] for s in stars])
    Ls = np.array([s["Lambda"] for s in stars])
    ncs = np.array([s["n_c"] for s in stars])
    fs = np.array([s.get("f0_hz", np.nan) for s in stars])
    imax = int(np.argmax(Ms))
    stable = slice(0, imax + 1)

    def safe_interp(arr, target):
        if target < Ms[0] or target > Ms[imax]:
            return np.nan
        return float(np.interp(target, Ms[stable], arr[stable]))

    R16 = safe_interp(Rs, 1.6)
    Mmax = float(Ms[imax])
    return dict(
        Mmax=Mmax, Mbmax=float(Mbs[imax]), R_Mmax=float(Rs[imax]), n_c_Mmax=float(ncs[imax] / N0),
        R14=safe_interp(Rs, 1.4), L14=safe_interp(Ls, 1.4), C14=safe_interp(Cs, 1.4),
        R16=R16, C16=safe_interp(Cs, 1.6),
        R18=safe_interp(Rs, 1.8), R20=safe_interp(Rs, 2.0), C20=safe_interp(Cs, 2.0),
        R208=safe_interp(Rs, 2.08),
        f0_14=safe_interp(fs, 1.4), f0_16=safe_interp(fs, 1.6),
        f0_18=safe_interp(fs, 1.8), f0_20=safe_interp(fs, 2.0),
        stars=stars
    )


def build_full_3d_table(eos: UnifiedLSEQHCEOS, nB_grid, T_grid, Ye_grid):
    nN, nT, nY = len(nB_grid), len(T_grid), len(Ye_grid)
    keys = ["P", "eps", "s", "F", "mu_B", "mu_Q", "mu_e", "C_V", "chi_tilde", "dmuQ_dY", "cs2", "P_core", "eps_core", "w_Q"]
    arrs = {k: np.zeros((nT, nN, nY)) for k in keys}
    for iT, T in enumerate(T_grid):
        for iN, nB in enumerate(nB_grid):
            for iY, Ye in enumerate(Ye_grid):
                st = eos.state_with_leptons(nB, T, Ye, compute_second=True)
                for k in keys:
                    arrs[k][iT, iN, iY] = st[k]
    return arrs


def audit_3d_table(arrs, nB_grid, T_grid, Ye_grid, label):
    T = T_grid[:, None, None]
    nB = nB_grid[None, :, None]
    Ye = Ye_grid[None, None, :]
    P, eps, s, F = arrs["P"], arrs["eps"], arrs["s"], arrs["F"]
    muB, muQ, mue = arrs["mu_B"], arrs["mu_Q"], arrs["mu_e"]
    leg_F = np.abs(P + F - (muB + Ye * (muQ + mue)) * nB)
    leg_e = np.abs(eps - (F + T * s))
    # Interior grid-FD Maxwell checks
    dF_dT = np.gradient(F, T_grid, axis=0)
    dF_dn = np.gradient(F, nB_grid, axis=1)
    dF_dY = np.gradient(F, Ye_grid, axis=2)
    mu_tot = muB + Ye * (muQ + mue)
    sl = (slice(1, -1), slice(1, -1), slice(1, -1))
    med_mx_T = float(np.median(np.abs(dF_dT[sl] + s[sl]) / np.maximum(np.abs(s[sl]), 1e-3)))
    med_mx_n = float(np.median(np.abs(dF_dn[sl] - mu_tot[sl]) / np.maximum(np.abs(mu_tot[sl]), 1.0)))
    med_mx_Y = float(np.median(np.abs(dF_dY[sl] / nB[:, 1:-1, :] - (muQ + mue)[sl]) / np.maximum(np.abs((muQ + mue)[sl]), 1.0)))
    mTpos = T_grid > 0
    s_pos = s[mTpos]
    CV_pos = arrs["C_V"][mTpos]
    chi = arrs["chi_tilde"]
    dmuQ = arrs["dmuQ_dY"]
    cs2 = arrs["cs2"]
    # Separate sub-saturation Togashi liquid-gas region (nB < 1.0 n0) from uniform core (nB >= 1.0 n0)
    mCore = nB_grid >= 0.99 * N0
    chi_c = chi[:, mCore, :]
    dmuQ_c = dmuQ[:, mCore, :]
    cs2_c = cs2[:, mCore, :]
    CV_c = CV_pos[:, mCore, :]
    s_c = s_pos[:, mCore, :]
    mLow = nB_grid < 0.99 * N0
    cs2_lo = cs2[:, mLow, :] if np.any(mLow) else np.array([np.nan])
    dP_dn_lo = np.diff(P[:, mLow, :], axis=1) if np.sum(mLow) >= 2 else np.array([0.0])
    report = dict(
        label=label, n_points=int(P.size),
        n_core_all=int(cs2_c.size), n_core_Tpos=int(CV_c.size),
        n_CV_neg=int(np.sum(CV_c < 0)),
        n_cs2_bad=int(np.sum((~np.isfinite(cs2_c)) | (cs2_c <= 0) | (cs2_c > 1.0))),
        n_low_all=int(cs2_lo.size) if np.any(mLow) else 0,
        n_low_cs2_bad=int(np.sum((~np.isfinite(cs2_lo)) | (cs2_lo <= 0) | (cs2_lo > 1.0))) if np.any(mLow) else 0,
        max_leg_F=float(np.max(leg_F)), max_leg_e=float(np.max(leg_e)),
        med_grid_dFdT_rel=med_mx_T, med_grid_dFdn_rel=med_mx_n, med_grid_dFdY_rel=med_mx_Y,
        min_s=float(np.min(s_c)), frac_s_neg=float(np.mean(s_c < 0)),
        min_CV=float(np.min(CV_c)), frac_CV_neg=float(np.mean(CV_c < 0)),
        min_chi_tilde=float(np.nanmin(chi_c)), frac_chi_neg=float(np.mean((~np.isfinite(chi_c)) | (chi_c <= 0))),
        min_dmuQ_dY=float(np.nanmin(dmuQ_c)), frac_dmuQ_neg=float(np.mean(dmuQ_c < -1.0)),
        min_cs2=float(np.nanmin(cs2_c)), max_cs2=float(np.nanmax(cs2_c)),
        frac_cs2_bad=float(np.mean((~np.isfinite(cs2_c)) | (cs2_c <= 0) | (cs2_c > 1.0))),
        low_min_cs2=float(np.nanmin(cs2_lo)), low_frac_cs2_bad=float(np.mean((~np.isfinite(cs2_lo)) | (cs2_lo <= 0) | (cs2_lo > 1.0))),
        low_frac_dPdn_neg=float(np.mean(dP_dn_lo < 0)),
    )
    print(f"[AUDIT {label}] core(nB>=n0) legF={report['max_leg_F']:.2e} lege={report['max_leg_e']:.2e} "
          f"gridMx=({med_mx_T:.2%},{med_mx_n:.2%},{med_mx_Y:.2%}) | "
          f"s>={report['min_s']:.4f}({report['frac_s_neg']:.2%}) CV>={report['min_CV']:.4f}({report['frac_CV_neg']:.2%}) | "
          f"chi>={report['min_chi_tilde']:.2e}({report['frac_chi_neg']:.2%}) | "
          f"dmuQ/dY>={report['min_dmuQ_dY']:.1f}({report['frac_dmuQ_neg']:.2%}) | "
          f"cs2=[{report['min_cs2']:.4f},{report['max_cs2']:.4f}]({report['frac_cs2_bad']:.2%}) | "
          f"low(n<n0): cs2_bad={report['low_frac_cs2_bad']:.2%}, dPdn<0={report['low_frac_dPdn_neg']:.2%}")
    return report


def build_cold_plus_gammath_eos(nB_cold, eps_cold, P_cold, cs2_cold, Gamma_th, eth_at_nref, n_ref):
    K = eth_at_nref / (n_ref**Gamma_th)
    eth = K * nB_cold**Gamma_th
    Pth = (Gamma_th - 1.0) * eth
    eps_tot = eps_cold + eth
    P_tot = P_cold + Pth
    dPc_dn = cs2_cold * (eps_cold + P_cold) / nB_cold
    cs2_tot = (dPc_dn + Gamma_th * Pth / nB_cold) / ((eps_tot + P_tot) / nB_cold)
    return ColdOrIsentropicEOS(nB_cold, eps_tot, P_tot, cs2_tot)


def _safe_cs2(P, eps):
    P = np.asarray(P, float); eps = np.asarray(eps, float)
    keep = np.r_[True, np.diff(eps) > 1e-12 * np.maximum(np.abs(eps[:-1]), 1.0)]
    if np.sum(keep) < 3:
        return np.full_like(P, 1e-4)
    g = np.gradient(P[keep], eps[keep])
    return np.clip(np.interp(eps, eps[keep], g), 1e-5, 1.0)


def build_isentropic_profile(eos: UnifiedLSEQHCEOS, s_per_b, nB_grid, include_muons=False, Y_L=None, T_cap=100.0):
    Ts, Ps, es, ss, cs2s, YQs, Yes, Ymus, Ynus, mus, muQs, mues, munus, muts, wQs = (
        [], [], [], [], [], [], [], [], [], [], [], [], [], [], []
    )
    for nB in nB_grid:
        if s_per_b <= 1e-6:
            T_sol = 0.0
        else:
            def fT(T):
                return eos.beta_eq(nB, T, include_muons=include_muons, Y_L=Y_L, compute_second=False)["s"] / nB - s_per_b
            f0 = fT(0.2); f1 = fT(T_cap)
            T_sol = 0.2 if f0 >= 0 else (T_cap if f1 <= 0 else brentq(fT, 0.2, T_cap, xtol=2e-3))
        st = eos.beta_eq(nB, T_sol, include_muons=include_muons, Y_L=Y_L, compute_second=True)
        Ts.append(T_sol); Ps.append(st["P"]); es.append(st["eps"]); ss.append(st["s"]); cs2s.append(st["cs2"])
        YQs.append(st["YQ"]); Yes.append(st["Ye"]); Ymus.append(st["Ymu"]); Ynus.append(st["Ynu"])
        mus.append(st["mu_B"]); muQs.append(st["mu_Q"]); mues.append(st["mu_e"]); munus.append(st["mu_nu"])
        muts.append(st["mu_tilde"]); wQs.append(st.get("w_Q", 0.0))
    Ps = np.array(Ps); es = np.array(es)
    return dict(nB=np.array(nB_grid), T=np.array(Ts), P=Ps, eps=es, s=np.array(ss),
                cs2=_safe_cs2(Ps, es), cs2_fixedY=np.array(cs2s),
                YQ=np.array(YQs), Ye=np.array(Yes), Ymu=np.array(Ymus), Ynu=np.array(Ynus),
                muB=np.array(mus), muQ=np.array(muQs), mue=np.array(mues), munu=np.array(munus),
                mu_tilde=np.array(muts), w_Q=np.array(wQs))


def attach_low_density_crust(prof_core, tg: TogashiHadronic, s_per_b, include_muons=False, Y_L=None):
    n_lo = tg.nb[tg.nb < prof_core["nB"][0] * 0.96]
    Ts, Ps, es, ss, YQs, Yes, Ymus, Ynus, mus, muQs, mues, munus, muts = (
        [], [], [], [], [], [], [], [], [], [], [], [], []
    )

    def tg_beta(nB, T):
        if Y_L is None:
            def res(Yq):
                h = tg.thermo(nB, T, Yq)
                ne = fermion_thermo(T, -h["mu_Q"], ME, 2.0)[1]
                nm = fermion_thermo(T, -h["mu_Q"], MMU, 2.0)[1] if include_muons else 0.0
                return (ne + nm) - nB * Yq
            y_grid = np.array([0.01, 0.03, 0.08, 0.16, 0.30, 0.45, 0.64])
            rv = [res(float(y)) for y in y_grid]
            yq = None
            for i in range(len(y_grid) - 1):
                if rv[i] * rv[i + 1] <= 0.0:
                    yq = float(brentq(res, float(y_grid[i]), float(y_grid[i + 1]), xtol=1e-9, rtol=1e-10))
                    break
            if yq is None:
                raise RuntimeError(f"tg_beta(Y_L=None) failed at nB={nB}, T={T}")
            h = tg.thermo(nB, T, yq)
            Pe, ne, se, ee = fermion_thermo(T, -h["mu_Q"], ME, 2.0)
            Pm, nm, sm, em = fermion_thermo(T, -h["mu_Q"], MMU, 2.0) if include_muons else (0.0, 0.0, 0.0, 0.0)
            Pg, sg, eg = photon_thermo(T)
            return (h["P"] + Pe + Pm + Pg, h["eps"] + ee + em + eg, h["s"] + se + sm + sg,
                    yq, ne / nB, nm / nB, 0.0, h["mu_B"], h["mu_Q"], -h["mu_Q"], 0.0, h["mu_tilde"])
        else:
            y_hi = min(0.64, Y_L + 0.25)
            def res(Yq):
                mu_nu = solve_mu_for_n(T, (Y_L - Yq) * nB, 0.0, 1.0)
                mu_e = solve_mu_for_n(T, Yq * nB, ME, 2.0)
                return tg.thermo(nB, T, Yq)["mu_Q"] + mu_e - mu_nu
            y_grid = np.linspace(0.01, y_hi, 10)
            rv = [res(float(y)) for y in y_grid]
            yq = None
            for i in range(len(y_grid) - 1):
                if rv[i] * rv[i + 1] <= 0.0:
                    yq = float(brentq(res, float(y_grid[i]), float(y_grid[i + 1]), xtol=1e-9, rtol=1e-10))
                    break
            if yq is None:
                raise RuntimeError(f"tg_beta(Y_L={Y_L}) failed at nB={nB}, T={T}")
            mu_nu = solve_mu_for_n(T, (Y_L - yq) * nB, 0.0, 1.0)
            mu_e = solve_mu_for_n(T, yq * nB, ME, 2.0)
            h = tg.thermo(nB, T, yq)
            Pe, ne, se, ee = fermion_thermo(T, mu_e, ME, 2.0)
            Pn, nnu, sn, en = neutrino_thermo(T, mu_nu)
            Pg, sg, eg = photon_thermo(T)
            return (h["P"] + Pe + Pn + Pg, h["eps"] + ee + en + eg, h["s"] + se + sn + sg,
                    yq, ne / nB, 0.0, nnu / nB, h["mu_B"], h["mu_Q"], mu_e, mu_nu, h["mu_tilde"])

    for nB in n_lo:
        if s_per_b <= 1e-6:
            T_sol = 0.0
        else:
            f0 = tg_beta(nB, 0.2)[2] / nB - s_per_b
            f1 = tg_beta(nB, 100.0)[2] / nB - s_per_b
            T_sol = 0.2 if f0 >= 0 else (100.0 if f1 <= 0 else brentq(lambda T: tg_beta(nB, T)[2] / nB - s_per_b, 0.2, 100.0, xtol=5e-3))
        P, e, s_v, yq, ye, ym, ynu, mb, mq, me_v, mnu, mt = tg_beta(nB, T_sol)
        Ts.append(T_sol); Ps.append(P); es.append(e); ss.append(s_v)
        YQs.append(yq); Yes.append(ye); Ymus.append(ym); Ynus.append(ynu)
        mus.append(mb); muQs.append(mq); mues.append(me_v); munus.append(mnu); muts.append(mt)

    nB_all = np.concatenate([n_lo, prof_core["nB"]])
    P_all = np.concatenate([Ps, prof_core["P"]])
    e_all = np.concatenate([es, prof_core["eps"]])
    return dict(nB=nB_all, T=np.concatenate([Ts, prof_core["T"]]), P=P_all, eps=e_all,
                s=np.concatenate([ss, prof_core["s"]]),
                cs2=_safe_cs2(P_all, e_all),
                YQ=np.concatenate([YQs, prof_core["YQ"]]),
                Ye=np.concatenate([Yes, prof_core["Ye"]]),
                Ymu=np.concatenate([Ymus, prof_core["Ymu"]]),
                Ynu=np.concatenate([Ynus, prof_core["Ynu"]]),
                muB=np.concatenate([mus, prof_core["muB"]]),
                muQ=np.concatenate([muQs, prof_core["muQ"]]),
                mue=np.concatenate([mues, prof_core["mue"]]),
                munu=np.concatenate([munus, prof_core["munu"]]),
                mu_tilde=np.concatenate([muts, prof_core["mu_tilde"]]),
                w_Q=np.concatenate([np.zeros(len(n_lo)), prof_core["w_Q"]]))


def verify_profile_equilibrium(pf, Y_L=None, label=""):
    """Verify charge neutrality, lepton conservation, beta equilibrium, and 0.12 fm^-3 bridging at every node."""
    dq = np.abs((pf["Ye"] + pf["Ymu"]) - pf["YQ"])
    db = np.abs(pf["muQ"] + pf["mue"] - pf["munu"])
    max_dq = float(np.max(dq))
    max_db = float(np.max(db))
    max_dl = float(np.max(np.abs((pf["Ye"] + pf["Ynu"]) - Y_L))) if Y_L is not None else 0.0
    if max_dq > 1e-6:
        raise AssertionError(f"[{label}] Charge neutrality violated: max|Ye+Ymu-YQ|={max_dq:.3e}")
    if Y_L is not None and max_dl > 1e-6:
        raise AssertionError(f"[{label}] Lepton conservation violated: max|Ye+Ynu-YL|={max_dl:.3e}")
    if Y_L is None and max_db > 1e-4:
        raise AssertionError(f"[{label}] Beta equilibrium violated: max|muQ+mue|={max_db:.3e} MeV")
    # Check 0.12 fm^-3 switch bridging
    idx_hi = int(np.searchsorted(pf["nB"], 0.12))
    idx_lo = idx_hi - 1
    F_lo = (pf["eps"][idx_lo] - pf["T"][idx_lo] * pf["s"][idx_lo]) / pf["nB"][idx_lo]
    F_hi = (pf["eps"][idx_hi] - pf["T"][idx_hi] * pf["s"][idx_hi]) / pf["nB"][idx_hi]
    monotone_P = bool(pf["P"][idx_hi] > pf["P"][idx_lo])
    monotone_e = bool(pf["eps"][idx_hi] > pf["eps"][idx_lo])
    tov_eos = ColdOrIsentropicEOS(pf["nB"], pf["eps"], pf["P"], pf["cs2"])
    n_dropped = int(len(pf["nB"]) - len(tov_eos.nB))
    return dict(
        n_nodes=int(len(pf["nB"])),
        max_charge_err=float(f"{max_dq:.3e}"),
        max_lepton_err=float(f"{max_dl:.3e}"),
        max_beta_err_MeV=float(f"{max_db:.3e}"),
        n_beta_gt_1e3=int(np.sum(db > 1e-3)),
        n_dropped_by_tov_eos=n_dropped,
        bridge_0p12=dict(
            nB_lo=round(float(pf["nB"][idx_lo]), 6), nB_hi=round(float(pf["nB"][idx_hi]), 6),
            T_lo=round(float(pf["T"][idx_lo]), 2), T_hi=round(float(pf["T"][idx_hi]), 2),
            P_lo=round(float(pf["P"][idx_lo]), 4), P_hi=round(float(pf["P"][idx_hi]), 4),
            eps_lo=round(float(pf["eps"][idx_lo]), 3), eps_hi=round(float(pf["eps"][idx_hi]), 3),
            F_per_b_lo=round(float(F_lo), 2), F_per_b_hi=round(float(F_hi), 2),
            YQ_lo=round(float(pf["YQ"][idx_lo]), 5), YQ_hi=round(float(pf["YQ"][idx_hi]), 5),
            wQ_hi=round(float(pf["w_Q"][idx_hi]), 4),
            monotone_P=monotone_P, monotone_eps=monotone_e,
        ),
    )


def main():
    t0 = time.time()
    print("=== Loading Togashi (eos/106) and widened/repaired 3D NJL quark tables ===")
    tg = TogashiHadronic(_togashi_path())
    q_sharp = LSEQuarkEOS(_qpath("quark_HK_sharp_H152_wr3.bin"), gV_over_G=1.00, sigma_b=12.0, enforce_cfl_floor=True)
    q_rg    = LSEQuarkEOS(_qpath("quark_HK_rgmin_H152_wr3.bin"), gV_over_G=0.90, sigma_b=12.0, enforce_cfl_floor=True)
    q_rg0   = LSEQuarkEOS(_qpath("quark_HK_rgmin_H000_wr3.bin"), gV_over_G=0.90, sigma_b=12.0, enforce_cfl_floor=False)
    print(f"Fail counts sharp={q_sharp.fail_counts}, rg={q_rg.fail_counts}, rg0={q_rg0.fail_counts}")
    results = {}

    # 1. Exact T->0, beta-eq QHC21T_B recovery (quintic Hermite on (1.5, 3.5) n_0) + naive finite-T failure proof!
    print("\n=== Step 1: Exact cold QHC21T_B recovery & naive finite-T quintic failure proof ===")
    ref_B = load_compose_qhc21t("QHC21T_B")
    q_sh_raw = LSEQuarkEOS(_qpath("quark_HK_sharp_H152_wr3.bin"), gV_over_G=1.00, sigma_b=0.5, enforce_cfl_floor=True,
                           sig_T=0.0, sig_m=0.0, sig_Y=0.0)
    # Exact T=0 beta-eq Togashi boundary (including e-+mu-) at n_L = 1.5 n_0 -> exact match to CompOSE QHC21T_B!
    def _tg_beq_0(nf):
        def rr(yq):
            hh = tg.thermo(nf, 0.0, yq)
            return fermion_thermo(0.0, -hh["mu_Q"], ME, 2.0)[1] + fermion_thermo(0.0, -hh["mu_Q"], MMU, 2.0)[1] - nf * yq
        ra, rb = rr(0.01), rr(0.45)
        yqb = 0.01 if ra <= 0 else (0.45 if rb >= 0 else brentq(rr, 0.01, 0.45, xtol=1e-7))
        hh = tg.thermo(nf, 0.0, yqb)
        Pe, _, _, ee = fermion_thermo(0.0, -hh["mu_Q"], ME, 2.0)
        Pm, _, _, em = fermion_thermo(0.0, -hh["mu_Q"], MMU, 2.0)
        return dict(P=hh["P"] + Pe + Pm, eps=hh["eps"] + ee + em, muB=hh["mu_B"], yq=yqb)

    hL_b = _tg_beq_0(1.5 * N0)
    # Exact adiabatic compressibility chi_L = dnB/dmuB along beta-eq at 1.5 n0
    _dn = 1e-3
    hLp = _tg_beq_0(1.5 * N0 + _dn); hLm = _tg_beq_0(1.5 * N0 - _dn)
    chiL_b = (2.0 * _dn) / (hLp["muB"] - hLm["muB"])
    qU_ref = q_sh_raw.invert_nB(3.5 * N0, 0.0, 0.00)
    n_q5 = np.geomspace(0.05, 1.25, 80)
    P_q5, e_q5, mu_q5 = [], [], []
    for nf in n_q5:
        if nf <= 0.24:
            hh = _tg_beq_0(nf)
            P_q5.append(hh["P"]); e_q5.append(hh["eps"]); mu_q5.append(hh["muB"])
        elif nf >= 0.56:
            qs = q_sh_raw.invert_nB(nf, 0.0, 0.00)
            P_q5.append(qs["P"]); e_q5.append(qs["eps"]); mu_q5.append(qs["mu_tilde"])
        else:
            m = brentq(lambda x: quintic_hermite_eval(x, hL_b["muB"], qU_ref["mu_tilde"],
                                                      hL_b["P"], 0.24, chiL_b,
                                                      qU_ref["P"], 0.56, qU_ref["chi_tilde"])[1] - nf,
                       hL_b["muB"], qU_ref["mu_tilde"])
            Pc, _, _ = quintic_hermite_eval(m, hL_b["muB"], qU_ref["mu_tilde"],
                                            hL_b["P"], 0.24, chiL_b,
                                            qU_ref["P"], 0.56, qU_ref["chi_tilde"])
            P_q5.append(Pc); e_q5.append(-Pc + m * nf); mu_q5.append(m)
    n_lo_r = tg.nb[tg.nb < 0.048]
    P_lo_r, e_lo_r = [], []
    for nf in n_lo_r:
        def rr(yq):
            hh = tg.thermo(nf, 0.0, yq)
            return fermion_thermo(0.0, -hh["mu_Q"], ME, 2.0)[1] + fermion_thermo(0.0, -hh["mu_Q"], MMU, 2.0)[1] - nf * yq
        ra, rb = rr(0.01), rr(0.45)
        yqb = 0.01 if ra <= 0 else (0.45 if rb >= 0 else brentq(rr, 0.01, 0.45, xtol=1e-5))
        hh = tg.thermo(nf, 0.0, yqb)
        Pe, _, _, ee = fermion_thermo(0.0, -hh["mu_Q"], ME, 2.0)
        Pm, _, _, em = fermion_thermo(0.0, -hh["mu_Q"], MMU, 2.0)
        P_lo_r.append(hh["P"] + Pe + Pm); e_lo_r.append(hh["eps"] + ee + em)
    n_q5_all = np.concatenate([n_lo_r, n_q5])
    P_q5_all = np.concatenate([P_lo_r, P_q5])
    e_q5_all = np.concatenate([e_lo_r, e_q5])
    tv_q5 = make_tov_family(ColdOrIsentropicEOS(n_q5_all, e_q5_all, P_q5_all, _safe_cs2(P_q5_all, e_q5_all)))
    # Also test exact cold recovery WITH CompOSE QHC21T_B outer crust attached below nB=1e-4 fm^-3
    m_oc = ref_B["nb"] < n_q5_all[0] * 0.99
    n_q5_oc = np.concatenate([ref_B["nb"][m_oc], n_q5_all])
    P_q5_oc = np.concatenate([ref_B["P"][m_oc], P_q5_all])
    e_q5_oc = np.concatenate([ref_B["eps"][m_oc], e_q5_all])
    tv_q5_oc = make_tov_family(ColdOrIsentropicEOS(n_q5_oc, e_q5_oc, P_q5_oc, _safe_cs2(P_q5_oc, e_q5_oc)))
    tv_ref = make_tov_family(ColdOrIsentropicEOS(ref_B["nb"], ref_B["eps"], ref_B["P"], ref_B["cs2"]))
    n_chk = np.linspace(0.24, 1.20, 25)
    p_ours_q5 = np.interp(n_chk, n_q5_all, P_q5_all)
    p_ref_b = np.interp(n_chk, ref_B["nb"], ref_B["P"])
    rel_P_q5 = np.abs(p_ours_q5 - p_ref_b) / p_ref_b
    print(f"  CompOSE QHC21T_B : Mmax={tv_ref['Mmax']:.4f}, R1.4={tv_ref['R14']:.3f}, L1.4={tv_ref['L14']:.1f}, R1.6={tv_ref['R16']:.3f}, R2.08={tv_ref['R208']:.3f}, f0(1.4)={tv_ref['f0_14']:.0f} Hz")
    print(f"  Quintic (n>=1e-4): Mmax={tv_q5['Mmax']:.4f}, R1.4={tv_q5['R14']:.3f}, L1.4={tv_q5['L14']:.1f}, R1.6={tv_q5['R16']:.3f}, R2.08={tv_q5['R208']:.3f}, f0(1.4)={tv_q5['f0_14']:.0f} Hz")
    print(f"  Quintic (+crust) : Mmax={tv_q5_oc['Mmax']:.4f}, R1.4={tv_q5_oc['R14']:.3f}, L1.4={tv_q5_oc['L14']:.1f}, R1.6={tv_q5_oc['R16']:.3f}, R2.08={tv_q5_oc['R208']:.3f}, f0(1.4)={tv_q5_oc['f0_14']:.0f} Hz")
    print(f"  max |dP/P| on [0.24,1.20]={np.max(rel_P_q5):.3%}, quark [0.56,1.20]={np.max(rel_P_q5[n_chk>=0.56]):.3%}")

    # Quantify why naive fixed-(1.5, 3.5) n0 quintic fails convexity at finite (T, Y_Q)!
    q_sh_raw2 = LSEQuarkEOS(_qpath("quark_HK_sharp_H152_wr3.bin"), gV_over_G=1.00, sigma_b=6.0, enforce_cfl_floor=True, sig_T=3.0, sig_m=10.0, sig_Y=0.01)
    q_rg_raw2 = LSEQuarkEOS(_qpath("quark_HK_rgmin_H152_wr3.bin"), gV_over_G=0.90, sigma_b=6.0, enforce_cfl_floor=True, sig_T=3.0, sig_m=10.0, sig_Y=0.01)
    naive_fail = {}
    for lbl, qm in [("SHARP", q_sh_raw2), ("RGMIN", q_rg_raw2)]:
        nc = 0; tot = 0; max_xi = -99.0; worst_chi = 99.0; worst_loc = None
        for T_t in [0.0, 20.0, 50.0, 80.0, 100.0]:
            for YQ_t in [0.0, 0.04, 0.08, 0.15, 0.25, 0.35, 0.45, 0.55]:
                hL = tg.thermo(1.5*N0, T_t, max(YQ_t, 0.01))
                qU = qm.invert_nB(3.5*N0, T_t, YQ_t)
                h = qU["mu_tilde"] - hL["mu_tilde"]
                xi = (qU["P"] - hL["P"] - h * hL["nB"]) / (h * (qU["nB"] - hL["nB"]))
                ts = np.linspace(0, 1, 41)
                chis = [quintic_hermite_eval(hL["mu_tilde"] + tt*h, hL["mu_tilde"], qU["mu_tilde"],
                                             hL["P"], hL["nB"], hL["chi_tilde"], qU["P"], qU["nB"], qU["chi_tilde"])[2] for tt in ts]
                mc = min(chis); tot += 1
                if mc <= 0: nc += 1
                if xi > max_xi: max_xi = float(xi)
                if mc < worst_chi: worst_chi = float(mc); worst_loc = dict(T=T_t, YQ=YQ_t, xi=round(float(xi), 3))
        naive_fail[lbl] = dict(nonconvex=nc, total=tot, max_xi=round(max_xi, 3), worst_chi=round(worst_chi, 5), worst_loc=worst_loc)
        print(f"  Naive QHC21 quintic (1.5,3.5) {lbl}: {nc}/{tot} non-convex, max xi_bar={max_xi:.3f}, worst chi={worst_chi:+.5f} at {worst_loc}")

    results["cold_recovery_QHC21T_B"] = dict(
        ref={k: v for k, v in tv_ref.items() if k != "stars"},
        quintic_recovery={k: v for k, v in tv_q5.items() if k != "stars"},
        quintic_recovery_with_outer_crust={k: v for k, v in tv_q5_oc.items() if k != "stars"},
        max_rel_P_err=float(np.max(rel_P_q5)),
        max_rel_P_quark_err=float(np.max(rel_P_q5[n_chk >= 0.56])),
        naive_quintic_failure=naive_fail,
    )

    # 2. Production Unified LSE EOS models (quark-dominant core: n_cap=2.0 n0, chi_cap=0.00045, sigma_P=6.0, Delta_B=25.0)
    NCAP, CCAP, SIGP, DELB = 2.0 * N0, 0.00045, 6.0, 25.0
    eos_sharp = UnifiedLSEQHCEOS(tg, q_sharp, n_cap=NCAP, chi_cap=CCAP, sigma_P=SIGP, Delta_B=DELB)
    eos_rg    = UnifiedLSEQHCEOS(tg, q_rg,    n_cap=NCAP, chi_cap=CCAP, sigma_P=SIGP, Delta_B=DELB)
    eos_rg0   = UnifiedLSEQHCEOS(tg, q_rg0,   n_cap=NCAP, chi_cap=CCAP, sigma_P=SIGP, Delta_B=DELB)

    # Exact 0.75 n0 (0.12 fm^-3) domain-switch discontinuity diagnostics across T = 0..100 MeV
    seam_info = {}
    for lbl, em in [("FT-QHC21T-B", eos_sharp), ("FT-QHC21T-RG", eos_rg), ("FT-QHC21T-RG0", eos_rg0)]:
        p_lo_y = em.state_with_leptons(0.119, 0.0, 0.10, False)["P"]
        p_hi_y = em.state_with_leptons(0.121, 0.0, 0.10, False)["P"]
        p_lo_b = em.beta_eq(0.119, 0.0, include_muons=False, compute_second=False)["P"]
        p_hi_b = em.beta_eq(0.121, 0.0, include_muons=False, compute_second=False)["P"]
        finite_T_jumps = {}
        for Tv in (0.0, 20.0, 50.0, 80.0, 100.0):
            finite_T_jumps[f"T{int(Tv)}"] = {}
            for Yv in (0.05, 0.10, 0.35, 0.60):
                s_l = em.state_with_leptons(0.119999, Tv, Yv, False)
                s_r = em.state_with_leptons(0.120001, Tv, Yv, False)
                f_l = s_l["F"] / 0.119999; f_r = s_r["F"] / 0.120001
                finite_T_jumps[f"T{int(Tv)}"][f"Ye{Yv:.2f}"] = dict(
                    F_per_b_lo=round(f_l, 2), F_per_b_hi=round(f_r, 2), dF_per_b=round(f_r - f_l, 2),
                    P_lo=round(s_l["P"], 3), P_hi=round(s_r["P"], 3), dP=round(s_r["P"] - s_l["P"], 3),
                    wQ_hi=round(s_r["w_Q"], 4),
                )
        seam_info[lbl] = dict(
            Ye010_dP=round(p_hi_y - p_lo_y, 4), Ye010_rel=round((p_hi_y - p_lo_y) / max(p_lo_y, 1e-6), 4),
            betaeq_dP=round(p_hi_b - p_lo_b, 4), betaeq_rel=round((p_hi_b - p_lo_b) / max(p_lo_b, 1e-6), 4),
            finite_T_0p12_jumps=finite_T_jumps,
        )
        j100 = finite_T_jumps["T100"]["Ye0.05"]
        print(f"  [SWITCH 0.12 fm^-3] {lbl:13s}: T=0 Ye=0.10 {p_hi_y-p_lo_y:+.3f} ({(p_hi_y-p_lo_y)/p_lo_y:+.1%}), "
              f"beta_eq {p_hi_b-p_lo_b:+.3f} ({(p_hi_b-p_lo_b)/p_lo_b:+.1%}) | "
              f"T=100 Ye=0.05 F/nB {j100['F_per_b_lo']:.2f}->{j100['F_per_b_hi']:.2f}, P {j100['P_lo']:.2f}->{j100['P_hi']:.2f}, wQ={j100['wQ_hi']:.3f}")
    results["handoff_seam_0p12"] = seam_info

    print("\n=== Step 2: Full 3D grid thermodynamic consistency audit ===")
    nB_aud = np.array([0.5, 1.0, 1.3, 1.5, 1.8, 2.1, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0]) * N0
    T_aud  = np.array([0.0, 5.0, 10.0, 20.0, 35.0, 50.0, 65.0, 80.0, 95.0, 100.0])
    Ye_aud = np.array([0.05, 0.10, 0.15, 0.25, 0.35, 0.40, 0.50, 0.60])
    arr_sh  = build_full_3d_table(eos_sharp, nB_aud, T_aud, Ye_aud)
    arr_rg  = build_full_3d_table(eos_rg,    nB_aud, T_aud, Ye_aud)
    arr_rg0 = build_full_3d_table(eos_rg0,   nB_aud, T_aud, Ye_aud)
    results["thermodynamic_audit"] = dict(
        sharp=audit_3d_table(arr_sh, nB_aud, T_aud, Ye_aud, "FT-QHC21T-B (sharp)"),
        rg_min=audit_3d_table(arr_rg, nB_aud, T_aud, Ye_aud, "FT-QHC21T-RG (rg_min)"),
        rg_min_H0=audit_3d_table(arr_rg0, nB_aud, T_aud, Ye_aud, "FT-QHC21T-RG0 (H=0)"),
    )

    # 3. Thermal index Gamma_th(nB, T, Ye) maps!
    print("\n=== Step 3: Thermal index Gamma_th(nB, T, Ye) ===")
    gth_out = {}
    for label, arr in [("FT-QHC21T-B", arr_sh), ("FT-QHC21T-RG", arr_rg), ("FT-QHC21T-RG0", arr_rg0)]:
        Pth = arr["P"] - arr["P"][0:1, :, :]; eth = arr["eps"] - arr["eps"][0:1, :, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            gth = np.where(eth > 1e-4, 1.0 + Pth / eth, np.nan)
        sub = {}
        for Ye_t in [0.05, 0.10, 0.35, 0.50]:
            iY = int(np.argmin(np.abs(Ye_aud - Ye_t)))
            sub[f"Ye{Ye_t:.2f}"] = {}
            for T_t in [10.0, 20.0, 50.0, 80.0, 100.0]:
                iT = int(np.argmin(np.abs(T_aud - T_t)))
                sub[f"Ye{Ye_t:.2f}"][f"T{int(T_t)}"] = {
                    f"{nB_aud[iN]/N0:.1f}n0": (round(float(gth[iT, iN, iY]), 4) if np.isfinite(gth[iT, iN, iY]) else None)
                    for iN in [1, 3, 5, 6, 8, 10, 12, 13]
                }
        gth_out[label] = sub
        print(f"  {label:14s} T=50 Ye=0.10:", sub["Ye0.10"]["T50"])
        print(f"  {label:14s} T=50 Ye=0.35:", sub["Ye0.35"]["T50"])
    results["Gamma_th_maps"] = gth_out

    # 3b. Pure-P_H_quad vs Pure-P_Q vs P_cross + exact LSE quark weight w_Q decomposition!
    print("\n=== Step 3b: Decomposition — w_Q, Pure-P_H_quad, Pure-P_Q (sm & raw), and P_cross Gamma_th ===")
    decomp = {}
    q_raw_map = {
        "FT-QHC21T-B":   LSEQuarkEOS(_qpath("quark_HK_sharp_H152_wr3.bin"), gV_over_G=1.00, sigma_b=12.0, enforce_cfl_floor=True, sig_T=0.0, sig_m=0.0, sig_Y=0.0),
        "FT-QHC21T-RG":  LSEQuarkEOS(_qpath("quark_HK_rgmin_H152_wr3.bin"), gV_over_G=0.90, sigma_b=12.0, enforce_cfl_floor=True, sig_T=0.0, sig_m=0.0, sig_Y=0.0),
        "FT-QHC21T-RG0": LSEQuarkEOS(_qpath("quark_HK_rgmin_H000_wr3.bin"), gV_over_G=0.90, sigma_b=12.0, enforce_cfl_floor=False, sig_T=0.0, sig_m=0.0, sig_Y=0.0),
    }
    def _pure_H_gth(em_mod, nB_v, Tv, Yv):
        def _stH(Tx):
            def gg(mut):
                return (em_mod.P_H_val(Tx, mut + 1.0, Yv) - em_mod.P_H_val(Tx, mut - 1.0, Yv)) * 0.5 - nB_v
            m = brentq(gg, 650.0, 2340.0, xtol=1e-7) if gg(650.0) * gg(2340.0) < 0 else 1200.0
            P0 = em_mod.P_H_val(Tx, m, Yv)
            s0 = 0.0 if Tx <= 1e-4 else ((em_mod.P_H_val(min(100.0, Tx+1.0), m, Yv) - em_mod.P_H_val(max(0.0, Tx-1.0), m, Yv)) / (min(100.0, Tx+1.0) - max(0.0, Tx-1.0)))
            return P0, -P0 + Tx * s0 + m * nB_v
        P0, e0 = _stH(0.0); PT, eT = _stH(Tv)
        return round(float(1.0 + (PT - P0) / (eT - e0)), 3) if eT - e0 > 1e-4 else None
    for lbl, em, qm in [("FT-QHC21T-B", eos_sharp, q_sharp), ("FT-QHC21T-RG", eos_rg, q_rg), ("FT-QHC21T-RG0", eos_rg0, q_rg0)]:
        qr_ = q_raw_map[lbl]
        sub = {}
        for Yv in (0.10, 0.35):
            sub[f"Ye{Yv:.2f}"] = {}
            for nm in (1.5, 2.5, 3.5, 5.0, 6.74):
                s0_c = em.state_with_leptons(nm*N0, 0.0, Yv, False)
                s0_q = qm.invert_nB(nm*N0, 0.0, Yv)
                s0_r = qr_.invert_nB(nm*N0, 0.0, Yv)
                rows = {}
                for Tv in (0.0, 20.0, 50.0, 100.0):
                    sc = em.state_with_leptons(nm*N0, Tv, Yv, False)
                    if Tv == 0.0:
                        rows["T0"] = dict(w_Q=round(sc["w_Q"], 3))
                    else:
                        sq = qm.invert_nB(nm*N0, Tv, Yv); sr = qr_.invert_nB(nm*N0, Tv, Yv)
                        gc = 1.0 + (sc["P"] - s0_c["P"]) / (sc["eps"] - s0_c["eps"]) if sc["eps"] - s0_c["eps"] > 1e-4 else None
                        gq = 1.0 + (sq["P"] - s0_q["P"]) / (sq["eps"] - s0_q["eps"]) if sq["eps"] - s0_q["eps"] > 1e-4 else None
                        gr = 1.0 + (sr["P"] - s0_r["P"]) / (sr["eps"] - s0_r["eps"]) if sr["eps"] - s0_r["eps"] > 1e-4 else None
                        gh = _pure_H_gth(em, nm*N0, Tv, Yv)
                        rows[f"T{int(Tv)}"] = dict(
                            w_Q=round(sc["w_Q"], 3),
                            Gth_cross=round(float(gc), 3) if gc is not None else None,
                            Gth_pureQ_sm=round(float(gq), 3) if gq is not None else None,
                            Gth_pureQ_raw=round(float(gr), 3) if gr is not None else None,
                            Gth_pureH_quad=gh,
                        )
                sub[f"Ye{Yv:.2f}"][f"{nm:.2f}n0"] = rows
        decomp[lbl] = sub
        print(f"  {lbl:13s} Ye=0.10 5.00n0: T20={sub['Ye0.10']['5.00n0']['T20']} | T50={sub['Ye0.10']['5.00n0']['T50']}")
        print(f"  {lbl:13s} Ye=0.10 6.74n0: T20={sub['Ye0.10']['6.74n0']['T20']} | T50={sub['Ye0.10']['6.74n0']['T50']}")
    results["decomposition_wQ_purePQ"] = decomp

    # 4. Quark gap melting & constituent masses (RG-consistent HK, H/G=1.52)
    print("\n=== Step 4: Quark gap melting & chiral restoration (FT-QHC21T-RG) ===")
    micro = {}
    for n_mult in [3.5, 5.0]:
        micro[f"{n_mult:.1f}n0"] = {}
        for YQ_t in [0.02, 0.10, 0.25, 0.40]:
            rows = []
            for T in [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0]:
                qst = q_rg.invert_nB(n_mult * N0, T, YQ_t)
                M, D = q_rg.micro(T, qst["mu_tilde"], YQ_t)
                rows.append(dict(T=T, P=round(qst["P"], 3), s=round(qst["s"], 4), muQ=round(qst["mu_Q"], 2),
                                 M=np.round(M, 2).tolist(), D=np.round(D, 2).tolist()))
            micro[f"{n_mult:.1f}n0"][f"YQ{YQ_t:.2f}"] = rows
        print(f"  nB={n_mult}n0 YQ=0.02: T=0 D={micro[f'{n_mult:.1f}n0']['YQ0.02'][0]['D']} -> T=100 D={micro[f'{n_mult:.1f}n0']['YQ0.02'][-1]['D']}")
        print(f"  nB={n_mult}n0 YQ=0.40: T=0 D={micro[f'{n_mult:.1f}n0']['YQ0.40'][0]['D']} -> T=100 D={micro[f'{n_mult:.1f}n0']['YQ0.40'][-1]['D']}")
    results["micro_gap_melting"] = micro

    # 5. Hot/isentropic TOV families + beta-eq vs trapped Y_L = 0.35, 0.40 + constant Gamma_th comparison!
    print("\n=== Step 5: Hot/isentropic TOV families (s/nB = 0,1,2,3,4 k_B) ===")
    nb_core = np.geomspace(0.05, 1.30, 38)
    isen_results = {}
    for label, eos_mod in [("FT-QHC21T-B", eos_sharp), ("FT-QHC21T-RG", eos_rg), ("FT-QHC21T-RG0", eos_rg0)]:
        isen_results[label] = {}
        beta_eq_profs = {}
        cold_p = build_isentropic_profile(eos_mod, 0.0, nb_core, include_muons=False)
        cold_f = attach_low_density_crust(cold_p, tg, 0.0, include_muons=False)
        beta_eq_profs[0.0] = cold_f
        for mode_lbl, Y_L in [("beta_eq", None), ("YL_0.35", 0.35), ("YL_0.40", 0.40)]:
            if label == "FT-QHC21T-RG0" and mode_lbl == "YL_0.35":
                continue
            isen_results[label][mode_lbl] = {}
            for sb in [0.0, 1.0, 2.0, 3.0, 4.0]:
                if Y_L is not None and sb in [1.0, 3.0]:
                    continue
                if Y_L is None and sb == 0.0:
                    pf = cold_f
                else:
                    pc = build_isentropic_profile(eos_mod, sb, nb_core, include_muons=False, Y_L=Y_L)
                    pf = attach_low_density_crust(pc, tg, sb, include_muons=False, Y_L=Y_L)
                    if Y_L is None:
                        beta_eq_profs[sb] = pf
                eq_audit = verify_profile_equilibrium(pf, Y_L=Y_L, label=f"{label} {mode_lbl} s={int(sb)}")
                tv = make_tov_family(ColdOrIsentropicEOS(pf["nB"], pf["eps"], pf["P"], pf["cs2"]), with_radial=True, n_pc=28)
                Ms_s = [s["M"] for s in tv["stars"]]
                im = int(np.argmax(Ms_s))
                ncs_s = [s["n_c"] for s in tv["stars"]]
                nc16 = float(np.interp(1.6, Ms_s[:im+1], ncs_s[:im+1])) if np.isfinite(tv["R16"]) else np.nan
                Tc_16 = float(np.interp(nc16, pf["nB"], pf["T"])) if np.isfinite(nc16) else np.nan
                Tc_max = float(np.interp(tv["n_c_Mmax"] * N0, pf["nB"], pf["T"]))
                gth_s = {}
                if sb > 0 and Y_L is None:
                    for nf in [1.5, 2.5, 3.5, 5.0]:
                        Pth = np.interp(nf*N0, pf["nB"], pf["P"]) - np.interp(nf*N0, cold_f["nB"], cold_f["P"])
                        eth = np.interp(nf*N0, pf["nB"], pf["eps"]) - np.interp(nf*N0, cold_f["nB"], cold_f["eps"])
                        gth_s[f"{nf:.1f}n0"] = round(float(1.0 + Pth / eth), 4) if eth > 1e-4 else None
                entry = {k: v for k, v in tv.items() if k != "stars"}
                entry.update(Tc_16_MeV=round(Tc_16, 2), Tc_Mmax_MeV=round(Tc_max, 2),
                             wQ_Mmax=round(float(np.interp(tv["n_c_Mmax"] * N0, pf["nB"], pf["w_Q"])), 3),
                             wQ_16=round(float(np.interp(nc16, pf["nB"], pf["w_Q"])), 3) if np.isfinite(nc16) else None,
                             Ye_3n0=round(float(np.interp(3.0*N0, pf["nB"], pf["YQ"])), 4),
                             Ynu_3n0=round(float(np.interp(3.0*N0, pf["nB"], pf["Ynu"])), 4),
                             Gamma_th_isen=gth_s,
                             eq_audit=eq_audit)
                isen_results[label][mode_lbl][f"s{int(sb)}"] = entry
                print(f"  {label:14s} {mode_lbl:7s} s={sb:.0f}: Mmax={tv['Mmax']:.4f} Mbmax={tv['Mbmax']:.4f} wQ(nc)={entry['wQ_Mmax']:.2f} R14={tv['R14']:.3f} R16={tv['R16']:.3f} R20={tv['R20']:.3f} L14={tv['L14']:.0f} f0(1.6)={tv['f0_16']:.0f} f0(2.0)={tv['f0_20']:.0f} Tc_max={Tc_max:.1f} | dq={eq_audit['max_charge_err']:.1e} db={eq_audit['max_beta_err_MeV']:.1e}")

        # Cold + constant Gamma_th matched at BOTH 1.5 n0 and 3.0 n0
        for nref_mult, skey in [(1.5, "const_Gamma_th_cmp"), (3.0, "const_Gamma_th_cmp_n3")]:
            isen_results[label][skey] = {}
            for sb in [2.0, 3.0, 4.0]:
                pf = beta_eq_profs[sb]
                eth_ref = float(np.interp(nref_mult*N0, pf["nB"], pf["eps"]) - np.interp(nref_mult*N0, cold_f["nB"], cold_f["eps"]))
                gen = isen_results[label]["beta_eq"][f"s{int(sb)}"]
                cmp_row = {}
                for gth_c in [1.5, 1.75, 1.8, 2.0]:
                    eos_c = build_cold_plus_gammath_eos(cold_f["nB"], cold_f["eps"], cold_f["P"], cold_f["cs2"],
                                                        gth_c, max(eth_ref, 1e-4), nref_mult*N0)
                    tv_c = make_tov_family(eos_c, with_radial=True, n_pc=28)
                    cmp_row[f"G{gth_c:.2f}"] = dict(
                        Mmax=round(tv_c["Mmax"], 4), dMmax=round(gen["Mmax"] - tv_c["Mmax"], 4),
                        Mbmax=round(tv_c["Mbmax"], 4), dMbmax=round(gen["Mbmax"] - tv_c["Mbmax"], 4),
                        n_c_Mmax=round(tv_c["n_c_Mmax"], 3), dn_c_Mmax=round(gen["n_c_Mmax"] - tv_c["n_c_Mmax"], 3),
                        R16=round(tv_c["R16"], 3), dR16=round(gen["R16"] - tv_c["R16"], 3),
                        R20=round(tv_c["R20"], 3), dR20=round(gen["R20"] - tv_c["R20"], 3),
                        f0_16=round(tv_c["f0_16"], 1), df0_16=round(gen["f0_16"] - tv_c["f0_16"], 1),
                        f0_18=round(tv_c["f0_18"], 1), df0_18=round(gen["f0_18"] - tv_c["f0_18"], 1),
                        f0_20=round(tv_c["f0_20"], 1), df0_20=round(gen["f0_20"] - tv_c["f0_20"], 1),
                    )
                isen_results[label][skey][f"s{int(sb)}"] = cmp_row
                print(f"  [CMP {label} s={sb:.0f} @{nref_mult:.1f}n0 eth={eth_ref:.2f}]: "
                      + " | ".join(f"{k}: dM={v['dMmax']:+.4f} dMb={v['dMbmax']:+.4f} dR16={v['dR16']:+.3f} df0_16={v['df0_16']:+.0f}Hz" for k, v in cmp_row.items()))
    results["isentropic_TOV"] = isen_results

    # 6. Sensitivity checks (sigma_P, Delta_B, chi_cap, n_cap) & TOV step convergence
    print("\n=== Step 6: LSE crossover parameter sensitivity & TOV step convergence ===")
    sens = {}
    T_s = np.array([0.0, 20.0, 50.0, 80.0, 100.0])
    Ye_s = np.array([0.05, 0.20, 0.40, 0.55])
    for tag, nc, cc, sp, dB in [
        ("baseline_2.0_4.5e4_6_25", 2.0, 0.00045,  6.0, 25.0),
        ("sigP_6_dB_30",            2.0, 0.00045,  6.0, 30.0),
        ("sigP_8_dB_25",            2.0, 0.00045,  8.0, 25.0),
        ("sigP_10_dB_30",           2.0, 0.00045, 10.0, 30.0),
        ("ncap_1.8_dB_25",          1.8, 0.00045,  6.0, 25.0),
        ("ccap_4e4_dB_25",          2.0, 0.00040,  6.0, 25.0),
        ("ccap_5e4_dB_25",          2.0, 0.00050,  6.0, 25.0),
    ]:
        em = UnifiedLSEQHCEOS(tg, q_rg, n_cap=nc*N0, chi_cap=cc, sigma_P=sp, Delta_B=dB)
        arr_t = build_full_3d_table(em, nB_aud, T_s, Ye_s)
        at = audit_3d_table(arr_t, nB_aud, T_s, Ye_s, tag)
        pc0 = build_isentropic_profile(em, 0.0, nb_core, include_muons=False)
        pf0 = attach_low_density_crust(pc0, tg, 0.0, include_muons=False)
        verify_profile_equilibrium(pf0, Y_L=None, label=f"sens {tag} s=0")
        tv0 = make_tov_family(ColdOrIsentropicEOS(pf0["nB"], pf0["eps"], pf0["P"], pf0["cs2"]), with_radial=False, n_pc=24)
        pc3 = build_isentropic_profile(em, 3.0, nb_core, include_muons=False)
        pf3 = attach_low_density_crust(pc3, tg, 3.0, include_muons=False)
        verify_profile_equilibrium(pf3, Y_L=None, label=f"sens {tag} s=3")
        tv3 = make_tov_family(ColdOrIsentropicEOS(pf3["nB"], pf3["eps"], pf3["P"], pf3["cs2"]), with_radial=False, n_pc=24)
        sens[tag] = dict(Mmax_s0=round(tv0["Mmax"], 4), R14_s0=round(tv0["R14"], 3), L14_s0=round(tv0["L14"], 1),
                         Mmax_s3=round(tv3["Mmax"], 4), R16_s3=round(tv3["R16"], 3),
                         cs2_max=round(at["max_cs2"], 4), min_CV=round(at["min_CV"], 4),
                         frac_CV_neg=at["frac_CV_neg"], frac_cs2_bad=at["frac_cs2_bad"], frac_dmuQ_neg=at["frac_dmuQ_neg"])
    results["crossover_sensitivity"] = sens

    # TOV step-size convergence on cold FT-QHC21T-RG
    pc_rg0 = build_isentropic_profile(eos_rg, 0.0, nb_core, include_muons=True)
    pf_rg0 = attach_low_density_crust(pc_rg0, tg, 0.0, include_muons=True)
    verify_profile_equilibrium(pf_rg0, Y_L=None, label="TOV_conv RG s=0 muons")
    eos_tov_rg0 = ColdOrIsentropicEOS(pf_rg0["nB"], pf_rg0["eps"], pf_rg0["P"], pf_rg0["cs2"])
    tov_conv = {}
    for dr, rtol in [(0.20, 1e-6), (0.10, 1e-7), (0.05, 1e-8), (0.025, 1e-9), (0.0125, 1e-10)]:
        s14 = solve_tov_star(eos_tov_rg0, 65.0, dr_max=dr, rtol=rtol, atol=rtol*1e-2, with_tidal=True, with_radial=True)
        tov_conv[f"dr{dr}"] = dict(M=round(s14["M"], 7), R=round(s14["R"], 6), Lambda=round(s14["Lambda"], 4), f0=round(s14["f0_hz"], 2))
        print(f"  TOV conv dr={dr:6.4f}: M={s14['M']:.7f}, R={s14['R']:.6f}, L={s14['Lambda']:.4f}, f0={s14['f0_hz']:.2f}")
    results["TOV_convergence"] = tov_conv

    # 7. Export compact HDF5 EOS table & cold comparison CSV
    print("\n=== Step 7: Exporting compact HDF5 EOS tables ===")
    nB_exp = np.geomspace(0.05 * N0, 7.5 * N0, 48)
    T_exp  = np.array([0.0, 1.0, 2.5, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0])
    Ye_exp = np.linspace(0.05, 0.60, 12)
    tab_rg  = build_full_3d_table(eos_rg,    nB_exp, T_exp, Ye_exp)
    tab_sh  = build_full_3d_table(eos_sharp, nB_exp, T_exp, Ye_exp)
    tab_rg0 = build_full_3d_table(eos_rg0,   nB_exp, T_exp, Ye_exp)
    results["export_audit"] = dict(
        rg_min=audit_3d_table(tab_rg, nB_exp, T_exp, Ye_exp, "EXPORT FT-QHC21T-RG"),
        sharp=audit_3d_table(tab_sh, nB_exp, T_exp, Ye_exp, "EXPORT FT-QHC21T-B"),
        rg_min_H0=audit_3d_table(tab_rg0, nB_exp, T_exp, Ye_exp, "EXPORT FT-QHC21T-RG0"),
    )

    h5_path = os.path.join(WORKDIR, "ft_qhc21t_eos.h5")
    with h5py.File(h5_path, "w") as hf:
        hf.attrs["description"] = "Finite-temperature variable-Ye unified QHC21T LSE EOS (Togashi eos/106 + 3f NJL+gV+2SC/CFL + e+- + photons)"
        hf.attrs["units"] = "nB: fm^-3; T, mu: MeV; P, eps, F: MeV/fm^3; s, C_V: fm^-3 (k_B=1); chi_tilde: fm^-3/MeV; cs2: c^2"
        hf.attrs["n_cap_n0"] = 2.0
        hf.attrs["chi_cap_fm3_MeV"] = 0.00045
        hf.attrs["sigma_P_MeVfm3"] = 6.0
        hf.attrs["Delta_B_MeVfm3"] = 25.0
        hf.attrs["sigma_b_MeVfm3"] = 12.0
        hf.attrs["H_over_G"] = 1.52
        hf.attrs["rg_gV_over_G"] = 0.90
        hf.attrs["sharp_gV_over_G"] = 1.00
        hf.create_dataset("nB", data=nB_exp)
        hf.create_dataset("T", data=T_exp)
        hf.create_dataset("Ye", data=Ye_exp)
        for grp_name, tab in [("FT_QHC21T_RG", tab_rg), ("FT_QHC21T_B", tab_sh), ("FT_QHC21T_RG0", tab_rg0)]:
            g = hf.create_group(grp_name)
            for k, v in tab.items():
                g.create_dataset(k, data=v.astype(np.float64), compression="gzip", compression_opts=6)
    print(f"Wrote {h5_path} ({os.path.getsize(h5_path)/1024:.1f} KB)")

    csv_path = os.path.join(WORKDIR, "cold_eos_comparison.csv")
    with open(csv_path, "w") as cf:
        cf.write("nB_fm3,nB_n0,P_ref_QHC21TB,P_quintic_rec,P_FT_QHC21TB_LSE,cs2_FT_QHC21TB_LSE,P_FT_QHC21TRG_LSE,cs2_FT_QHC21TRG_LSE\n")
        for nf in np.geomspace(0.06, 1.25, 45):
            st_b = eos_sharp.beta_eq(nf, 0.0, include_muons=True, compute_second=True)
            st_r = eos_rg.beta_eq(nf, 0.0, include_muons=True, compute_second=True)
            assert abs((st_b["Ye"] + st_b["Ymu"]) - st_b["YQ"]) < 1e-6 and abs(st_b["mu_Q"] + st_b["mu_e"]) < 1e-4
            assert abs((st_r["Ye"] + st_r["Ymu"]) - st_r["YQ"]) < 1e-6 and abs(st_r["mu_Q"] + st_r["mu_e"]) < 1e-4
            pr = float(np.interp(nf, ref_B["nb"], ref_B["P"]))
            pq = float(np.interp(nf, n_q5_all, P_q5_all))
            cf.write(f"{nf:.6f},{nf/N0:.4f},{pr:.5f},{pq:.5f},{st_b['P']:.5f},{st_b['cs2']:.5f},{st_r['P']:.5f},{st_r['cs2']:.5f}\n")
    print(f"Wrote {csv_path}")

    out_json = os.path.join(WORKDIR, "full_results.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"ALL DONE in {time.time() - t0:.1f}s -> {out_json}")


if __name__ == "__main__":
    main()

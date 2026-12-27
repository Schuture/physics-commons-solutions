#!/usr/bin/env python3
"""
Standalone cached runner for Exp 5 (180 imposed-amplitude c_B=1 full 5-mechanism runs,
trough-localization ablation, joint convergence table, and gfloor=1e-6 Dupree broadening
audit). Produces data/exp5_joint_nonsep.json. (Self-consistent HWI marginal-stability
runs solving for c_B^sat are in exp5b_mirror_gap.py.)
"""
from __future__ import annotations
import json, os, time
import numpy as np
import ce_operator_solver as cos

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def ql_broad_nofloor(y, xi, beta_e, eta_HWI, gfloor=1e-6):
    y_arr = y[:, None]
    xi_arr = xi[None, :]
    vpar = y_arr * xi_arr
    a = 0.23 / beta_e
    amp = np.sqrt(eta_HWI)
    k = np.exp(np.linspace(np.log(1e-3), np.log(12.0), 128))
    dk = np.gradient(np.log(k)) * k
    Gamma = np.maximum(k * amp * 0.5, gfloor)
    vf = vpar.ravel()
    out_tot = np.zeros_like(vf)
    for n in (-1, 0, 1):
        wn_dk = 2.0 * np.pi * cos.yerger_wn(k, n) * dk
        ak2n = a * k**2 + n
        for i0 in range(0, len(vf), 4096):
            delta = ak2n[None, :] - vf[i0:i0 + 4096, None] * k[None, :]
            out_tot[i0:i0 + 4096] += ((1.0 / np.pi) * Gamma[None, :] / (delta**2 + Gamma[None, :]**2)) @ wn_dk
    return out_tot.reshape(vpar.shape)


def main():
    t0 = time.time()
    orig_fn = cos.nu_hat_hwi
    eta_audit = []
    for eta in [1e-4, 1e-3, 1e-2, 0.04, 0.16, 0.5]:
        def _wrap(y, xi, beta_e, mode="QL_broad", alpha_w=0.23, eta_HWI=0.16, c_B=1.0, broad_factor=1.0, kmax_hwi=None, cold_dispersion=False):
            if mode == "QL_broad":
                return ql_broad_nofloor(y, xi, beta_e, eta_HWI, gfloor=1e-6)
            return orig_fn(y, xi, beta_e, mode, alpha_w, eta_HWI, c_B, broad_factor, kmax_hwi=kmax_hwi, cold_dispersion=cold_dispersion)
        cos.nu_hat_hwi = _wrap
        r_c = cos.solve_ce_2d(cos.OperatorConfig(Ny=64, Nxi_half=96, Z=1.0, beta_e=100.0, Lambda_c=0.3, hwi_mode="QL_broad", eta_HWI=eta))
        r_nc = cos.solve_ce_2d(cos.OperatorConfig(Ny=64, Nxi_half=96, Z=1.0, beta_e=100.0, Lambda_c=0.3, hwi_mode="QL_broad", eta_HWI=eta, include_Coulomb=False))
        eta_audit.append({"eta_HWI": eta, "bq_with_C": r_c["beta_q_over_qfs"], "bq_no_C": r_nc["beta_q_over_qfs"], "bq_adv_with_C": r_c["beta_q_adv_over_qfs"]})
    cos.nu_hat_hwi = orig_fn

    _fh_cache = {}
    orig_fh = cos.nu_hat_firehose_shape
    def fast_fh(y, xi, mode="isotropic"):
        if mode == "isotropic":
            return np.ones((len(y), len(xi)))
        key = (len(y), xi.tobytes(), mode)
        if key not in _fh_cache:
            _fh_cache[key] = orig_fh(y, xi, mode)
        return _fh_cache[key]
    cos.nu_hat_firehose_shape = fast_fh

    rows = []
    unif_hwi_cache, unif_fh_cache, lr_rel_cache = {}, {}, {}
    for label, shape, R in [("secular", "secular_trough", 2.87), ("saturated", "sin2", 2.57)]:
        rmir = cos.solve_ce_2d(cos.OperatorConfig(Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape, Z=1.0))
        S_mir = rmir["S_kappa_SH"]
        bs = cos.mirror_profile((np.arange(64) + 0.5) / 64, R, shape)
        f_lr = float(np.mean(bs <= 1.0 + 0.35 * (R - 1.0)))
        for lc in [0.03, 0.1, 0.3, 1.0, 3.0]:
            for hm in ["QL", "SE"]:
                hk = (lc, hm)
                if hk not in unif_hwi_cache:
                    unif_hwi_cache[hk] = cos.solve_ce_2d(cos.OperatorConfig(
                        Ny=64, Nxi_half=48, Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode=hm, eta_HWI=0.16
                    ))["S_kappa_SH"]
                S_hwi = unif_hwi_cache[hk]
                for Q in [0.0, 0.3, 0.9]:
                    fk = (lc, Q)
                    if fk not in unif_fh_cache:
                        unif_fh_cache[fk] = cos.solve_ce_2d(cos.OperatorConfig(
                            Ny=64, Nxi_half=48, Z=1.0, beta_e=100.0, Lambda_c=lc,
                            hwi_mode="none", Q_firehose=Q, fh_mode="oblique_resonant"
                        ))["S_kappa_SH"] if Q > 0 else 1.0
                    S_fh = unif_fh_cache[fk]
                    for alr in [0.0, 0.5, 2.0]:
                        lk = (label, lc, alr)
                        if lk not in lr_rel_cache:
                            lr_rel_cache[lk] = cos.solve_ce_2d(cos.OperatorConfig(
                                Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape,
                                Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="none",
                                alpha_LR=alr, b_crit_frac=0.35
                            ))["S_kappa_SH"] / S_mir if alr > 0 else 1.0
                        S_lr_rel = lr_rel_cache[lk]
                        rj = cos.solve_ce_2d(cos.OperatorConfig(
                            Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape,
                            Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode=hm, eta_HWI=0.16,
                            Q_firehose=Q, fh_mode="oblique_resonant", alpha_LR=alr, b_crit_frac=0.35
                        ))
                        S_joint = rj["S_kappa_SH"]
                        S_mult = S_mir * S_hwi * S_fh * S_lr_rel
                        S_matt = 1.0 / (1.0 / S_mir + (1.0 / S_hwi - 1.0) + (1.0 / S_fh - 1.0) + (1.0 / S_lr_rel - 1.0))
                        S_p25_mir = S_mir / (1.0 + (100.0 * lc) / 3.0)
                        rows.append({
                            "mirror": label, "R": R, "Lambda_c": lc, "beta_Lambda_c": 100.0 * lc,
                            "hwi_mode": hm, "Q": Q, "alpha_LR": alr, "f_lr_active": f_lr,
                            "S_mir": S_mir, "S_HWI": S_hwi, "S_FH": S_fh, "S_LR_rel": S_lr_rel,
                            "S_joint": S_joint, "bq_joint": rj["beta_q_over_qfs"],
                            "bq_adv_joint": rj["beta_q_adv_over_qfs"],
                            "S_mult": S_mult, "S_matt": S_matt, "S_P25_x_mir": S_p25_mir,
                            "ratio_joint_to_mult": S_joint / S_mult,
                            "ratio_joint_to_matt": S_joint / S_matt,
                            "ratio_joint_to_P25mir": S_joint / S_p25_mir,
                            "rel_res": rj["rel_residual"],
                        })

    lr_ablation = []
    for label, shape, R in [("secular", "secular_trough", 2.87), ("saturated", "sin2", 2.57)]:
        bs = cos.mirror_profile((np.arange(96) + 0.5) / 96, R, shape)
        b_crit = 1.0 + 0.35 * (R - 1.0)
        f_lr = float(np.mean(bs <= b_crit))
        w_loc = float(np.mean(np.where(bs <= b_crit, 1.0 / bs**2, 0.0)))
        w_uni = float(np.mean(1.0 / bs**2))
        for alr in [0.5, 2.0, 5.0]:
            r_loc = cos.solve_ce_2d(cos.OperatorConfig(
                Ny=64, Nxi_half=48, Ns=96, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="SE", alpha_LR=alr, b_crit_frac=0.35
            ))
            alr_spread = alr * (w_loc / w_uni)
            r_spr = cos.solve_ce_2d(cos.OperatorConfig(
                Ny=64, Nxi_half=48, Ns=96, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="SE", alpha_LR=alr_spread, b_crit_frac=1.01
            ))
            lr_ablation.append({
                "mirror": label, "R": R, "alpha_LR": alr, "f_active": f_lr,
                "alpha_spread_matched": alr_spread,
                "S_k_localized": r_loc["S_kappa_SH"], "S_k_spread": r_spr["S_kappa_SH"],
                "ratio_loc_to_spread": r_loc["S_kappa_SH"] / r_spr["S_kappa_SH"],
            })

    joint_conv = []
    for Ny, Nh, Ns in [(32, 24, 48), (48, 32, 64), (64, 48, 96), (96, 64, 128), (128, 96, 160)]:
        rj = cos.solve_ce_2d(cos.OperatorConfig(
            Ny=Ny, Nxi_half=Nh, Ns=Ns, R_mirror=2.87, mirror_shape="secular_trough",
            Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="QL", eta_HWI=0.16,
            Q_firehose=0.9, fh_mode="oblique_resonant", alpha_LR=2.0, b_crit_frac=0.35
        ))
        joint_conv.append({
            "Ny": Ny, "Nxi_half": Nh, "Ns": Ns,
            "S_joint": rj["S_kappa_SH"], "bq_joint": rj["beta_q_over_qfs"],
            "bq_adv": rj["beta_q_adv_over_qfs"], "rel_res": rj["rel_residual"],
        })

    path = os.path.join(OUT_DIR, "exp5_joint_nonsep.json")
    with open(path, "w") as f:
        json.dump({"rows": rows, "lr_ablation": lr_ablation, "joint_convergence": joint_conv, "eta_audit_gfloor_1e6": eta_audit}, f, indent=2)
    print(f"Saved {path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

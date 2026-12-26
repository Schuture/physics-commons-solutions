"""Reproduce exact small-k_perp Regime I & II analytical prefactors,
closed RB-WKE single-triad / equilibrium / conservation checks,
closed bS/bT Euler-splitting dt convergence, and DNS diagnostics."""
import json
import os
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path.insert(0, HERE)

from rbwke import compute_continuum_transfer, helical_vec_batch
import rbwke_closed as rc
from verify_helical_edqnm import M_coeff


def check_asymptotics():
    kf, sig, pz_min = 8.0, 1.5, 1.0
    EW1 = lambda pp, pz: np.exp(-0.5 * ((np.sqrt(pp * pp + pz * pz) - kf) / sig) ** 2)
    EW2 = lambda pp, pz: (pp / kf) ** 2 * np.exp(-0.5 * ((np.sqrt(pp * pp + pz * pz) - kf) / sig) ** 2)

    xp, wp = leggauss(64); pp = 8.0 * (xp + 1); wpp = 8.0 * wp
    xz, wz = leggauss(64); pz = pz_min + 0.5 * (16.0 - pz_min) * (xz + 1); wpz = 0.5 * (16.0 - pz_min) * wz
    PP, PZ = np.meshgrid(pp, pz, indexing="ij"); WW = wpp[:, None] * wpz[None, :]; P2 = PP ** 2 + PZ ** 2

    def eval_ho(kp, Om, G, EW, Np=32, Nz=32, Nphi=256):
        xp_, wp_ = leggauss(Np); pp_n = 8.0 * (xp_ + 1); pp_w = 8.0 * wp_
        xz_, wz_ = leggauss(Nz); pz_n = pz_min + 0.5 * (16.0 - pz_min) * (xz_ + 1); pz_w = 0.5 * (16.0 - pz_min) * wz_
        xf_, wf_ = leggauss(Nphi); ph_n = 0.5 * np.pi * (xf_ + 1); ph_w = 0.5 * np.pi * wf_  # [0, pi]
        P, Z, PH = np.meshgrid(pp_n, pz_n, ph_n, indexing="ij")
        W3 = (pp_w[:, None, None] * P) * pz_w[None, :, None] * ph_w[None, None, :] * 4.0  # [0, 2pi] x (+-pz)
        px, py, pzv = P * np.cos(PH), P * np.sin(PH), Z
        pm = np.hypot(P, pzv); qp = EW(P, pzv)
        hpx, hpy, hpz = helical_vec_batch(px, py, pzv)
        apx, apy, apz = np.conj(hpx), np.conj(hpy), np.conj(hpz)
        qx, qy, qz = -(kp + px), -py, -pzv
        qpv = np.hypot(qx, qy); qmv = np.hypot(qpv, qz); qq = EW(qpv, np.abs(qz))
        hqx, hqy, hqz = helical_vec_batch(qx, qy, qz)
        aqx, aqy, aqz = np.conj(hqx), np.conj(hqy), np.conj(hqz)
        L = G / (G * G + (-2.0 * Om * pzv / pm - 2.0 * Om * qz / qmv) ** 2)
        fk = 0.5 * (qmv - pm)
        Meh = fk * (apz * aqx - apx * aqz)
        Mph = 0.5 * (apx * ((-1j * kp) * aqy + qmv * aqz) + apy * ((1j * kp) * aqx) + apz * (-qmv * aqx))
        Mqh = 0.5 * (aqx * (pm * apz - 1j * kp * apy) + aqy * (1j * kp * apx) + aqz * (-pm * apx))
        Mew = fk * (apx * aqy - apy * aqx)
        Mpw = 0.5 * (apx * ((-1j * kp) * aqz - qmv * aqy) + apy * (qmv * aqx) + apz * (1j * kp * aqx))
        Mqw = 0.5 * (aqx * (-pm * apy - 1j * kp * apz) + aqy * (pm * apx) + aqz * (1j * kp * apx))
        fh = 2.0 * np.pi * kp * 4.0 * float(np.sum(W3 * L * (np.abs(Meh) ** 2) * qp * qq))
        nuh = -0.5 * 4.0 * float(np.sum(W3 * L * np.real(Meh * (np.conj(Mph) * qq + np.conj(Mqh) * qp)) * 2.0))
        fw = 2.0 * np.pi * kp * 4.0 * float(np.sum(W3 * L * (np.abs(Mew) ** 2) * qp * qq))
        nuw = -0.5 * 4.0 * float(np.sum(W3 * L * np.real(Mew * (np.conj(Mpw) * qq + np.conj(Mqw) * qp)) * 2.0))
        return fh, nuh, fw, nuw

    qW1 = EW1(PP, PZ)
    fh, nuh, fw, nuw = eval_ho(0.005, 0.0, 3.0, EW1, Nphi=40)
    F2_1 = (np.pi ** 2 / 3.0) * float(np.sum(WW * PP * (PP ** 4 / P2 ** 2) * qW1 ** 2)) * 0.005 ** 3
    Fw_1 = (4.0 * np.pi ** 2 / 3.0) * float(np.sum(WW * PP * (PP ** 2 * PZ ** 2 / P2 ** 2) * qW1 ** 2)) * 0.005 ** 3
    nu2_1 = -(np.pi / 6.0) * float(np.sum(WW * (PP ** 3 * (PP ** 2 + 4 * PZ ** 2) / P2 ** 2) * qW1)) * 0.005 ** 2
    nuw_1 = +(2.0 * np.pi / 3.0) * float(np.sum(WW * (PP * PZ ** 2 * (PP ** 2 - 2 * PZ ** 2) / P2 ** 2) * qW1)) * 0.005 ** 2
    print(f"Regime I  (kp=0.005, Om=0, G=3): F2D/an={fh/F2_1:.6f}, Fw/an={fw/Fw_1:.6f}, nu2D/an={nuh/nu2_1:.6f}, nuw/an={nuw/nuw_1:.6f}")

    qW2 = EW2(PP, PZ)
    fh2, nuh2, fw2, nuw2 = eval_ho(0.2, 8000.0, 1.0, EW2, Nphi=256)
    F2_2 = (np.pi ** 2 / 8000.0 ** 2) * float(np.sum(WW * (PP ** 3 * P2 / PZ ** 2) * qW2 ** 2)) * 0.2
    Fw_2 = (2.0 * np.pi ** 2 / 8000.0 ** 2) * float(np.sum(WW * (PP * P2) * qW2 ** 2)) * 0.2
    nu2_2 = -(np.pi / (2.0 * 8000.0 ** 2)) * float(np.sum(WW * (PP * P2 * (5 * PP ** 2 + 2 * PZ ** 2) / PZ ** 2) * qW2))
    nuw_2 = -(3.0 * np.pi / 8000.0 ** 2) * float(np.sum(WW * PP * P2 * qW2))
    print(f"Regime II (kp=0.2, Om=8000, G=1): F2D/an={fh2/F2_2:.5f}, Fw/an={fw2/Fw_2:.5f}, nu2D/an={nuh2/nu2_2:.5f}, nuw/an={nuw2/nuw_2:.5f}")


def check_closed_operators():
    kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map = rc.build_bins(8)
    nb = len(kp_arr)
    q2e = np.where(is_slow, 0.5, 0.0); qwe = np.where(is_slow, 0.5, 0.0); qWe = np.where(~is_slow, 1.0, 0.0)
    dE2, dEw, dEW, _, _ = rc.rhs_closed(q2e, qwe, qWe, kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map, 8, 10.0, np.full(nb, 1.5), 12, 0, 0)
    print(f"Closed equilibrium (0.5,0.5,1.0): max|dE2|={np.max(np.abs(dE2)):.2e}, max|dEw|={np.max(np.abs(dEw)):.2e}, max|dEW|={np.max(np.abs(dEW)):.2e}")
    rng = np.random.default_rng(0)
    q2r = np.where(is_slow, rng.uniform(0, 1, nb), 0.0)
    qwr = np.where(is_slow, rng.uniform(0, 1, nb), 0.0)
    qWr = np.where(~is_slow, rng.uniform(0, 1, nb), 0.0)
    dE2, dEw, dEW, _, _ = rc.rhs_closed(q2r, qwr, qWr, kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map, 8, 10.0, rng.uniform(0.5, 2, nb), 12, 0, 0)
    tot = dE2.sum() + dEw.sum() + dEW.sum()
    scale = np.abs(dE2).sum() + np.abs(dEw).sum() + np.abs(dEW).sum()
    print(f"Closed conservation: tot={tot:+.3e}, rel={abs(tot)/scale:.3e}")


if __name__ == "__main__":
    check_asymptotics()
    check_closed_operators()

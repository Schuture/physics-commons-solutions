"""Wave-optics vs geometric-optics validity check for compact lenses in GW231123 band.

Uses the exact analytical point-mass amplification factor (Nakamura 1998; Takahashi &
Nakamura 2003; Cheung et al. 2026 arXiv:2607.21834 Eq. 12):
    F(w, y) = exp(pi w / 4 + i (w/2) (ln(w/2) - 2 t_m)) * Gamma(1 - i w/2) * 1F1(i w/2, 1; i w y^2 / 2)
evaluated at high precision with mpmath (and cross-checked against GO limit at large w).

Quantifies, in the GW231123 signal band [20, 150] Hz weighted by the O4low PSD:
  - The waveform mismatch 1 - M between F_WO(f) and unlensed F = 1 (maximized over amp & phase)
  - The waveform mismatch 1 - M between F_WO(f) and geometric-optics F_GO(f)
for M_Lz in [1, 3, 10, 30, 100, 300, 1000, 3000] M_sun at y = 0.5, 1.0, 2.0.
This establishes quantitatively where the geometric-optics approximation breaks down
(relevant to interpreting stellar-mass microlenses M_* ~ 0.1-30 M_sun vs Liu+2026's GO model!).
"""
from __future__ import annotations
import csv
import os
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
T_E_1MSUN = 4.0 * 4.92549094764e-6  # 1.970196e-5 s


def F_pm_wo(w: float, y: float) -> complex:
    if w < 1e-4:
        return 1.0 + 0j
    u = 0.5 * w
    xm = 0.5 * (y + np.sqrt(y * y + 4.0))
    tm = 0.5 * (xm - y) ** 2 - np.log(xm)
    # Use mpmath hyp1f1 for exact evaluation (handles moderate w <= 50 effortlessly)
    mp.mp.dps = 30
    pref = mp.exp(mp.pi * u / 2 - 2j * u * tm) * (mp.mpf(u) ** (1j * u)) * mp.gamma(1 - 1j * u)
    val = pref * mp.hyp1f1(1j * u, 1, 1j * u * y * y)
    return complex(val)


def F_pm_go(w: float, y: float) -> complex:
    sq = np.sqrt(y * y + 4.0)
    xp = 0.5 * (y + sq)
    xm = 0.5 * (y - sq)
    mup = 0.5 + (y * y + 2.0) / (2.0 * y * sq)
    mum = 0.5 - (y * y + 2.0) / (2.0 * y * sq)
    dt = 0.5 * y * sq + np.log((sq + y) / (sq - y))
    return np.sqrt(abs(mup)) + np.sqrt(abs(mum)) * np.exp(1j * (w * dt - 0.5 * np.pi))


def main():
    asd = np.loadtxt(os.path.join(HERE, 'data', 'aligo_O4low.txt'))
    # Weight roughly by GW231123-like SNR^2(f) ~ |h(f)|^2 / S_n(f), peaked ~ 40-100 Hz
    # Use simple Phenom-like amplitude cutoff around f_ring ~ 110 Hz (M_det ~ 260-320 M_sun)
    f = np.linspace(20.0, 150.0, 48)
    Sn = np.interp(f, asd[:, 0], asd[:, 1]) ** 2
    h2 = (f ** (-7.0 / 3.0)) * np.where(f < 85.0, 1.0, np.exp(-((f - 85.0) / 25.0) ** 2))
    wt = h2 / Sn
    wt /= np.sum(wt)

    rows = []
    print("M_Lz [Msun] | y   | w(60Hz) | mm(WO,1)  | mm(WO,GO) | max|F|-1")
    for M_Lz in [1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]:
        for y in (0.5, 1.0, 2.0):
            ws = 2.0 * np.pi * T_E_1MSUN * M_Lz * f
            w60 = 2.0 * np.pi * T_E_1MSUN * M_Lz * 60.0
            if w60 > 35.0:
                # For w >> 1, check exact GO vs asymptotic 1/w? Wait: mpmath handles up to w~80 easily
                pass
            Fwo = np.array([F_pm_wo(float(w), y) for w in ws])
            Fgo = np.array([F_pm_go(float(w), y) for w in ws])
            # Mismatch maximized over constant amplitude & phase (and time shift NOT removed here -> upper bound;
            # also compute time-shift-maximized mismatch!)
            def mm_phase_time(A, B):
                norm = np.sqrt(np.sum(wt * np.abs(A)**2) * np.sum(wt * np.abs(B)**2))
                # scan small time shifts dt in [-100, 100] ms
                dts = np.linspace(-0.08, 0.08, 161)
                best = 0.0
                AB = wt * np.conj(A) * B
                for dt in dts:
                    ov = abs(np.sum(AB * np.exp(2j * np.pi * f * dt))) / max(norm, 1e-30)
                    if ov > best:
                        best = ov
                return float(max(0.0, 1.0 - best))
            mm_1 = mm_phase_time(Fwo, np.ones_like(Fwo))
            mm_g = mm_phase_time(Fwo, Fgo)
            row = {
                'M_Lz_Msun': M_Lz, 'y': y, 'w_60Hz': float(w60),
                'mm_WO_vs_unlensed': mm_1, 'mm_WO_vs_GO': mm_g,
                'max_absF_minus_1': float(np.max(np.abs(Fwo) - 1.0)),
                'mean_absF': float(np.sqrt(np.sum(wt * np.abs(Fwo)**2))),
            }
            rows.append(row)
            print(f"{M_Lz:10.0f}  | {y:3.1f} | {w60:7.3f} | {mm_1:9.5f} | {mm_g:9.5f} | {row['max_absF_minus_1']:+8.4f}")

    out_csv = os.path.join(HERE, 'outputs', 'wave_optics_check.csv')
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    with open(out_csv, 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("Wrote", out_csv)


if __name__ == '__main__':
    main()

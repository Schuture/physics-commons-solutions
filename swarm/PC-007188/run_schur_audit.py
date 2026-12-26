"""Exact real-symmetric Schur-complement Morse index & fluctuation-determinant audit
for (1+1)D finite-temperature Euclidean bounces (verifies n_neg=1 on 2nd-order and
lower 1st-order branches, n_neg=2 on upper unstable 1st-order branch, and exact
tau-translation zero mode).
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
from vortex_solver import make_z_grid, Potential, VortexSystem, find_fc, build_tau_mats


def schur_audit(label, eta, M=14, Lh=4.0, Nz=24, max_steps=60):
    z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
    pot = Potential("NP", 1.0, z, sigma_z=0.15, b_perp=4.0)
    fc = find_fc(z, dz, D2, pot)
    sv = VortexSystem(z, dz, D2, pot, eta * fc)
    xm, _, _ = sv.solve_min()
    xs, _, _ = sv.solve_sphaleron(xm)
    res = sv.continue_bounce(xm, xs, M=M, init_amp=0.06, ds=0.22, max_steps=max_steps,
                             T_min_frac=0.45, save_vecs=True)
    br = res["branch"]
    tm = build_tau_mats(M)
    Nt = 2 * M + 1  # odd -> no Nyquist mode
    ms_x = np.arange(M + 1)
    C_x_inv = np.linalg.inv(np.cos(np.outer(tm["th_x"], ms_x)))
    ms_y = np.arange(1, M)
    S_y_inv = np.linalg.inv(np.sin(np.outer(tm["th_y"], ms_y)))
    th_f = 2.0 * np.pi * np.arange(Nt) / Nt
    Cx_f = np.cos(np.outer(ms_x, th_f))
    Sy_f = np.sin(np.outer(ms_y, th_f))
    ks = np.fft.fftfreq(Nt, d=1.0 / Nt)
    F = np.fft.fft(np.eye(Nt), axis=0)
    D_th = np.real(np.fft.ifft((1j * ks)[:, None] * F, axis=0))

    idxs = sorted(set([0, len(br) // 4, len(br) // 2, 3 * len(br) // 4, len(br) - 1]))
    if "1st" in label:
        i_max = int(np.argmax([b["T_t"] for b in br]))
        idxs = sorted(set([0, max(1, i_max // 2), i_max, min(len(br) - 1, i_max + 2), len(br) - 1]))
    rows = []
    for idx in idxs:
        b = br[idx]
        x_h, y_h, _ = sv.unpack(b["vec"], M)
        xf = (x_h @ C_x_inv.T) @ Cx_f
        yf = (y_h[:, 1:M] @ S_y_inv.T) @ Sy_f
        Dt = b["Omega"] * D_th
        _, _, _, Vxx, Vyy, Vxy = pot.eval_all(xf, yf)
        _, _, _, Vxx_m, Vyy_m, _ = pot.eval_all(np.repeat(xm[:, None], Nt, axis=1), np.zeros((Nz, Nt)))
        n = Nz * Nt
        Ax = np.zeros((n, n)); Ay = np.zeros((n, n)); C = np.zeros((n, n))
        Axm = np.zeros((n, n)); Aym = np.zeros((n, n)); Dt_big = np.zeros((n, n))
        for i in range(Nz):
            s_i = slice(i * Nt, (i + 1) * Nt)
            Ax[s_i, s_i] = -D2[i, i] * np.eye(Nt) + np.diag(Vxx[i, :])
            Ay[s_i, s_i] = -D2[i, i] * np.eye(Nt) - np.diag(Vyy[i, :])
            C[s_i, s_i] = Dt + np.diag(Vxy[i, :])
            Axm[s_i, s_i] = -D2[i, i] * np.eye(Nt) + np.diag(Vxx_m[i, :])
            Aym[s_i, s_i] = -D2[i, i] * np.eye(Nt) - np.diag(Vyy_m[i, :])
            Dt_big[s_i, s_i] = Dt
            for j in (i - 1, i + 1):
                if 0 <= j < Nz:
                    s_j = slice(j * Nt, (j + 1) * Nt)
                    Ax[s_i, s_j] = -D2[i, j] * np.eye(Nt)
                    Ay[s_i, s_j] = -D2[i, j] * np.eye(Nt)
                    Axm[s_i, s_j] = -D2[i, j] * np.eye(Nt)
                    Aym[s_i, s_j] = -D2[i, j] * np.eye(Nt)
        # Schur complement of H_B = [[Ax, i(Dt-Vxy)], [-i(Dt+Vxy), Ay]]:
        #   since (Dt-Vxy)^T = -(Dt+Vxy), S_B = Ax + C^T Ay^{-1} C (exact real symmetric!)
        S_B = Ax + C.T @ np.linalg.solve(Ay, C)
        S_B = 0.5 * (S_B + S_B.T)
        S_m = Axm + Dt_big.T @ np.linalg.solve(Aym, Dt_big)
        S_m = 0.5 * (S_m + S_m.T)
        min_ev_Ay = float(np.min(eigvalsh(Ay)))
        ev_SB = eigvalsh(S_B)
        ev_Sm = eigvalsh(S_m)
        iz = int(np.argmin(np.abs(ev_SB)))
        ev_SBp = np.delete(ev_SB, iz)
        n_neg = int(np.sum(ev_SBp < -1e-7))
        log_det_Ay = float(np.sum(np.log(eigvalsh(Aym))) - np.sum(np.log(np.abs(eigvalsh(Ay)))))
        log_det_S = float(np.sum(np.log(ev_Sm)) - np.sum(np.log(np.abs(ev_SBp))))
        dxdt = (xf @ Dt.T).ravel()
        zm_res = float(np.linalg.norm(S_B @ dxdt) / np.linalg.norm(dxdt))
        rows.append(dict(idx=idx, T_over_T0=float(b["T_t"] / res["T0"]),
                         SB_minus_Sth=float(b["S_B"] - b["S_th"]), min_ev_Ay=min_ev_Ay,
                         n_neg=n_neg, ev_low=ev_SB[:4].tolist(), ev0=float(ev_SB[iz]),
                         zm_res=zm_res, log_det_total=log_det_Ay + log_det_S,
                         Hs_frac=float(b["H_spread"] / res["dE_sp"])))
        print(f"  [{label}] idx={idx:2d} T/T0={rows[-1]['T_over_T0']:.4f} SB-Sth={rows[-1]['SB_minus_Sth']:+.5f} "
              f"minAy={min_ev_Ay:.3f} n_neg={n_neg} zm_res={zm_res:.1e} Hs={rows[-1]['Hs_frac']:.1e}")
    return rows


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    out = dict(
        NP_g1_eta090_2nd=schur_audit("NP_g1_eta090_2nd", 0.90),
        NP_g1_eta050_1st=schur_audit("NP_g1_eta050_1st", 0.50),
    )
    with open(data_dir / "schur_morse_audit.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"Saved {data_dir / 'schur_morse_audit.json'}")

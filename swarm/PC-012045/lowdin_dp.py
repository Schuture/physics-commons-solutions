"""Auxiliary diagonal-ligand Löwdin estimate, Luo et al. Table 2.

Only the no-pp approximation is retained. Positive d_eps_d lowers all ligand
levels at fixed d and fixed reference energy. This example does not compute
the change in the chemical potential or the interacting pocket position.
"""
import json
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent


def build_11orb_hk(kx: float, ky: float, d_eps_d: float = 0.0) -> np.ndarray:
    t1, t2, t3, t6 = -1.564, 0.747, -1.625, 1.366
    ex, ez = -1.057, -1.161
    # Vary the p-to-d separation in the ligand denominators.
    ep = -4.936 - d_eps_d
    epz_in = -4.294 - d_eps_d
    epz_out = -3.772 - d_eps_d

    H = np.diag([ex, ez, ex, ez, ep, ep, ep, ep, epz_in, epz_out, epz_out]).astype(np.complex128)
    fx = 1.0 - np.exp(-1j * kx)
    fy = 1.0 - np.exp(-1j * ky)
    for d_off, p_off, p_out in ((0, 4, 9), (2, 6, 10)):
        H[d_off, p_off] = t1 * fx
        H[d_off, p_off + 1] = -t1 * fy
        H[d_off + 1, p_off] = t2 * fx
        H[d_off + 1, p_off + 1] = t2 * fy
        H[d_off + 1, p_out] = t6 if d_off == 0 else -t6
    H[1, 8] = t3
    H[3, 8] = -t3
    return np.triu(H) + np.triu(H, 1).conj().T


def lowdin_4x4(kx: float, ky: float, E_ref: float = 0.0, d_eps_d: float = 0.0) -> np.ndarray:
    H = build_11orb_hk(kx, ky, d_eps_d=d_eps_d)
    return H[:4, :4] + H[:4, 4:] @ np.linalg.solve(E_ref * np.eye(7) - H[4:, 4:], H[:4, 4:].conj().T)


def extract_effective_params(d_eps_d: float = 0.0, nk: int = 24):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    H_avg = np.zeros((4, 4), dtype=np.complex128)
    t1x_acc = t1z_acc = t3xz_acc = 0.0
    for kx in ks:
        for ky in ks:
            h4 = lowdin_4x4(kx, ky, E_ref=0.0, d_eps_d=d_eps_d)
            H_avg += h4
            c = np.cos(kx)
            t1x_acc += h4[0, 0].real * c
            t1z_acc += h4[1, 1].real * c
            t3xz_acc += h4[0, 1].real * (np.cos(kx) - np.cos(ky))
    N = nk * nk
    H_avg /= N
    ex, ez = float(H_avg[0, 0].real), float(H_avg[1, 1].real)
    tpz = float(H_avg[1, 3].real)
    s2 = 1.0 / np.sqrt(2.0)
    U = np.array([[s2, 0, s2, 0], [0, s2, 0, s2], [s2, 0, -s2, 0], [0, s2, 0, -s2]])
    hM_ba = U.T @ lowdin_4x4(np.pi, np.pi, E_ref=0.0, d_eps_d=d_eps_d) @ U
    eM_zp, eM_zm = float(hM_ba[1, 1].real), float(hM_ba[3, 3].real)
    if eM_zm < eM_zp:
        eM_zp, eM_zm = eM_zm, eM_zp
        tpz = -abs(tpz)
    # Note: eM_zp_minus_ex measures bonding z+ top relative to d_{x^2-y^2} center
    return dict(
        d_eps_d=d_eps_d,
        include_pp=False,
        dE_eff=ex - ez,
        tpz=tpz,
        t1x=float(t1x_acc / N),
        t1z=float(t1z_acc / N),
        t3xz=float(t3xz_acc / (2.0 * N)),
        eM_zp_minus_ex=eM_zp - ex,
        eM_zp_minus_ez=eM_zp - ez,
    )


if __name__ == "__main__":
    out = {}
    for tag in ["no_pp"]:
        rows = [extract_effective_params(d) for d in [-1.0, -0.5, 0.0, 0.5, 1.0]]
        rp = extract_effective_params(0.1)
        rm = extract_effective_params(-0.1)
        slopes = {k: (rp[k] - rm[k]) / 0.2 for k in ["dE_eff", "tpz", "t1x", "t1z", "eM_zp_minus_ex"]}
        out[tag] = dict(rows=rows, slopes_at_0=slopes)
        print(f"=== {tag} ===")
        for r in rows:
            print(f"  d={r['d_eps_d']:+.1f}: dE={r['dE_eff']:+.4f} tpz={r['tpz']:+.4f} t1x={r['t1x']:+.4f} t1z={r['t1z']:+.4f} t3xz={r['t3xz']:+.4f} eM-ex={r['eM_zp_minus_ex']:+.4f}")
        print("  slopes:", {k: round(v, 4) for k, v in slopes.items()})
    with open(HERE / "lowdin_dp_results.json", "w") as f:
        json.dump(out, f, indent=2)

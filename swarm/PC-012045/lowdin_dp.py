"""Exact 11-orbital d-p model (Luo et al. PRL 131, 126001 [2023], Table 2) Löwdin downfolding.

Quantifies how a d-p double-counting shift delta_eps_d (as in FLL vs AMF vs nominal DFT+DMFT
in full d-p/5-orbital frameworks) translates into an effective e_g crystal-field shift
delta(eps_x^eff - eps_z^eff) and effective gamma-pocket shift delta(E_z+(M) - eps_x^eff).
Compares t4=0, t5=0 (analytic diagonal-p limit matching Table 1 hoppings to ~2-3%) and
t4=-0.577, t5=-0.487 (matching Table 1 M-point band ordering: z+ < z- < x+-).
"""
import json
import numpy as np


def build_11orb_hk(kx: float, ky: float, d_eps_d: float = 0.0, include_pp: bool = False) -> np.ndarray:
    t1, t2, t3, t4, t5, t6 = -1.564, 0.747, -1.625, (-0.577 if include_pp else 0.0), (-0.487 if include_pp else 0.0), 1.366
    ex, ez = -1.057, -1.161
    # Shifting eps_d by +d_eps_d at fixed E_ref=0 is equivalent to shifting eps_p by -d_eps_d.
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
        if include_pp:
            H[p_off, p_off + 1] = t4 * (1.0 - np.exp(1j * kx)) * (1.0 - np.exp(-1j * ky))
        H[d_off + 1, p_out] = t6 if d_off == 0 else -t6
    H[1, 8] = t3
    H[3, 8] = -t3
    if include_pp:
        H[8, 4] = t5 * fx
        H[8, 5] = t5 * fy
        H[8, 6] = -t5 * fx
        H[8, 7] = -t5 * fy
    return np.triu(H) + np.triu(H, 1).conj().T


def lowdin_4x4(kx: float, ky: float, E_ref: float = 0.0, d_eps_d: float = 0.0, include_pp: bool = False) -> np.ndarray:
    H = build_11orb_hk(kx, ky, d_eps_d=d_eps_d, include_pp=include_pp)
    return H[:4, :4] + H[:4, 4:] @ np.linalg.solve(E_ref * np.eye(7) - H[4:, 4:], H[:4, 4:].conj().T)


def extract_effective_params(d_eps_d: float = 0.0, include_pp: bool = False, nk: int = 24):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    H_avg = np.zeros((4, 4), dtype=np.complex128)
    t1x_acc = t1z_acc = t3xz_acc = 0.0
    for kx in ks:
        for ky in ks:
            h4 = lowdin_4x4(kx, ky, E_ref=0.0, d_eps_d=d_eps_d, include_pp=include_pp)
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
    hM_ba = U.T @ lowdin_4x4(np.pi, np.pi, E_ref=0.0, d_eps_d=d_eps_d, include_pp=include_pp) @ U
    eM_zp, eM_zm = float(hM_ba[1, 1].real), float(hM_ba[3, 3].real)
    if eM_zm < eM_zp:
        eM_zp, eM_zm = eM_zm, eM_zp
        tpz = -abs(tpz)
    # Note: eM_zp_minus_ex measures bonding z+ top relative to d_{x^2-y^2} center
    return dict(
        d_eps_d=d_eps_d,
        include_pp=include_pp,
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
    for inc, tag in [(False, "no_pp"), (True, "with_pp_neg_t4")]:
        rows = [extract_effective_params(d, include_pp=inc) for d in [-1.0, -0.5, 0.0, 0.5, 1.0]]
        rp = extract_effective_params(0.1, include_pp=inc)
        rm = extract_effective_params(-0.1, include_pp=inc)
        slopes = {k: (rp[k] - rm[k]) / 0.2 for k in ["dE_eff", "tpz", "t1x", "t1z", "eM_zp_minus_ex"]}
        out[tag] = dict(rows=rows, slopes_at_0=slopes)
        print(f"=== {tag} ===")
        for r in rows:
            print(f"  d={r['d_eps_d']:+.1f}: dE={r['dE_eff']:+.4f} tpz={r['tpz']:+.4f} t1x={r['t1x']:+.4f} t1z={r['t1z']:+.4f} t3xz={r['t3xz']:+.4f} eM-ex={r['eM_zp_minus_ex']:+.4f}")
        print("  slopes:", {k: round(v, 4) for k, v in slopes.items()})
    with open("submission/PC-012045/lowdin_dp_results.json", "w") as f:
        json.dump(out, f, indent=2)

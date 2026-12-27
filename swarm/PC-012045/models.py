"""Published Wannier tight-binding models for pressurized bulk La3Ni2O7.

Sources (all verified directly from primary papers):
1. Luo, Hu, Wang, Wu, Yao, PRL 131, 126001 (2023) [arXiv:2305.15564], Table 1 & Table 2.
2. Sakakibara, Kitamine, Ochi, Kuroki, PRL 132, 106002 (2024) [arXiv:2306.06039], Table 1.

All energies are in eV. Total filling per bilayer Ni dimer unit cell is n = 3.0
(1.5 e_g electrons per Ni site, corresponding to Ni2.5+ d7.5).
Basis order in bonding/antibonding (BA) representation: (x+, z+, x-, z-),
where d_{±, m} = (d_{A, m} ± d_{B, m}) / sqrt(2).
"""
from __future__ import annotations
import numpy as np


def model_luo2023(
    t_perp_z: float = -0.635,
    t_perp_x: float = 0.005,
    dE_shift: float = 0.0,
    hop_scale: float = 1.0,
    t_ib1_z: float = 0.0,
    t_ib1_x: float = 0.0,
    t_ibc_z: float = 0.0,
    t_ibc_AB_z: float = 0.0,
) -> dict:
    """Luo et al., PRL 131, 126001 (2023), Table 1 (eV).

    dE_shift shifts (eps_x - eps_z) symmetrically: eps_x += dE_shift/2, eps_z -= dE_shift/2.
    hop_scale scales all intralayer hoppings (t1x, t1z, t2x, t2z, t3xz, t4xz).
    t_ib1_z, t_ib1_x: I4/mmm nearest interbilayer A-B hopping at (±a/2, ±a/2, ±c/2).
      Gives 4*t_ib1*cos(kx/2)*cos(ky/2)*exp(±i*kz*c/2) in H_AB(k).
      Vanishes identically at M=(pi,pi) by body-centered symmetry!
    t_ibc_z: direct vertical A-A (same sublayer) hopping at (0,0,±c), gives 2*t_ibc_z*cos(kz*c).
    t_ibc_AB_z: effective vertical A-B interbilayer hopping at (0,0,±c), gives 2*t_ibc_AB_z*cos(kz*c).
    """
    return dict(
        name="Luo2023",
        t1x=-0.483 * hop_scale,
        t1z=-0.110 * hop_scale,
        t2x=0.069 * hop_scale,
        t2z=-0.017 * hop_scale,
        t3xz=0.239 * hop_scale,
        t4xz=-0.034 * hop_scale,
        tpx=t_perp_x,
        tpz=t_perp_z,
        ex=0.776 + 0.5 * dE_shift,
        ez=0.409 - 0.5 * dE_shift,
        t_ib1_z=t_ib1_z,
        t_ib1_x=t_ib1_x,
        t_ibc_z=t_ibc_z,
        t_ibc_AB_z=t_ibc_AB_z,
    )


def model_sakakibara2024(
    t_perp_z: float = -0.664,
    dE_shift: float = 0.0,
    hop_scale: float = 1.0,
    t_ib1_z: float = 0.0,
    t_ibc_z: float = 0.0,
) -> dict:
    """Sakakibara et al., PRL 132, 106002 (2024), Table 1 (eV).

    Only NN intralayer hoppings, t_perp_z, and ΔE = eps_x - eps_z = 0.372 eV
    are tabulated in Table 1. We shift eps_z = 0.409 (arbitrary zero of energy).
    """
    return dict(
        name="Sakakibara2024",
        t1x=-0.491 * hop_scale,
        t1z=-0.117 * hop_scale,
        t2x=0.0,
        t2z=0.0,
        t3xz=-0.242 * hop_scale,
        t4xz=0.0,
        tpx=0.0,
        tpz=t_perp_z,
        ex=0.409 + 0.372 + 0.5 * dE_shift,
        ez=0.409 - 0.5 * dE_shift,
        t_ib1_z=t_ib1_z,
        t_ib1_x=0.0,
        t_ibc_z=t_ibc_z,
        t_ibc_AB_z=0.0,
    )


def make_kgrid_2d_irred(nk: int):
    """Irreducible wedge of the 2D square BZ [0, pi]^2 with C4v symmetry weights.

    Returns kx, ky, weights (summing to 1.0).
    Uses a Gamma-centered grid. Standard endpoint=False
    on [-pi, pi) folded to [0, pi] preserves M=(pi,pi), X=(pi,0), G=(0,0) exactly.
    """
    # Exact folding of uniform periodic grid of size nk (nk even) on [-pi, pi).
    assert nk % 2 == 0
    m = nk // 2
    idx = np.arange(m + 1)
    k1 = idx * (2.0 * np.pi / nk)
    # Full grid multiplicity of |k_i|: 0 and pi appear once; others appear twice.
    w1 = np.full(m + 1, 2.0)
    w1[0] = 1.0
    w1[m] = 1.0
    kxs, kys, ws = [], [], []
    for i in range(m + 1):
        for j in range(i + 1):
            mult = w1[i] * w1[j] * (2.0 if i != j else 1.0)
            kxs.append(k1[i])
            kys.append(k1[j])
            ws.append(mult)
    ws = np.array(ws, dtype=np.float64)
    ws /= ws.sum()
    return np.array(kxs), np.array(kys), ws


def make_kgrid_3d_irred(nk: int, nkz: int):
    """C4v in plane, kz -> -kz paired, dimensionless kz in [-2*pi,2*pi).

    At fixed kx,ky the body-centered hopping exp(i*kz/2) has period
    4*pi. The full period keeps its on-site Fourier component zero.
    Fold only the even (real diagonal) quantities under kz inversion.
    """
    kx2, ky2, w2 = make_kgrid_2d_irred(nk)
    assert nkz % 2 == 0
    mz = nkz // 2
    kz1 = np.arange(mz + 1) * (4.0 * np.pi / nkz)
    wz1 = np.full(mz + 1, 2.0)
    wz1[0] = 1.0
    wz1[mz] = 1.0
    wz1 /= wz1.sum()
    kx = np.repeat(kx2, mz + 1)
    ky = np.repeat(ky2, mz + 1)
    kz = np.tile(kz1, len(kx2))
    w = np.repeat(w2, mz + 1) * np.tile(wz1, len(kx2))
    return kx, ky, kz, w


def local_h0_ba(p: dict) -> np.ndarray:
    """Local 4-orbital energy vector h_loc in BA basis (x+, z+, x-, z-)."""
    return np.array(
        [p["ex"] + p["tpx"], p["ez"] + p["tpz"], p["ex"] - p["tpx"], p["ez"] - p["tpz"]],
        dtype=np.float64,
    )


def build_hk_ba_2d(p: dict, kx: np.ndarray, ky: np.ndarray) -> np.ndarray:
    """Build (N, 4, 4) real symmetric H(k) in BA basis (x+, z+, x-, z-) for 2D model."""
    c = np.cos(kx) + np.cos(ky)
    cc = np.cos(kx) * np.cos(ky)
    cm = np.cos(kx) - np.cos(ky)
    Tx = 2.0 * p["t1x"] * c + 4.0 * p["t2x"] * cc + p["ex"]
    Tz = 2.0 * p["t1z"] * c + 4.0 * p["t2z"] * cc + p["ez"]
    V = 2.0 * p["t3xz"] * cm
    Vp = 2.0 * p["t4xz"] * cm
    H = np.zeros((len(kx), 4, 4), dtype=np.float64)
    H[:, 0, 0] = Tx + p["tpx"]
    H[:, 1, 1] = Tz + p["tpz"]
    H[:, 0, 1] = H[:, 1, 0] = V + Vp
    H[:, 2, 2] = Tx - p["tpx"]
    H[:, 3, 3] = Tz - p["tpz"]
    H[:, 2, 3] = H[:, 3, 2] = V - Vp
    return H


def build_hk_ba_3d(p: dict, kx: np.ndarray, ky: np.ndarray, kz: np.ndarray) -> np.ndarray:
    """Build (N, 4, 4) complex Hermitian H(k) in BA basis (x+, z+, x-, z-) with I4/mmm kz hopping.

    In the site basis (Ax, Az, Bx, Bz):
      H_AA = H_BB = H_A(kx,ky) + diag(0, 2*t_ibc_z*cos(kz))
      H_AB = H_AB_2d(kx,ky) + diag(4*t_ib1_x*cos(kx/2)*cos(ky/2)*exp(i*kz/2),
                                   4*t_ib1_z*cos(kx/2)*cos(ky/2)*exp(i*kz/2) + 2*t_ibc_AB_z*cos(kz))
    In the BA basis, a complex H_AB = R + i*I transforms to:
      U^dag [[A, R+iI], [R-iI, A]] U = [[A+R, -iI], [iI, A-R]]
    Check: for U = (1/sqrt(2))[[I, I], [I, -I]]:
      (1/2) [[I, I], [I, -I]] [[A, R+iI], [R-iI, A]] [[I, I], [I, -I]]
      = [[A + R, -iI], [iI, A - R]]!
    Because I is odd under kz -> -kz, sum_k G_loc(k) remains strictly diagonal in BA!
    Here c=1 and kz covers [-2*pi,2*pi) at fixed in-plane momentum.
    """
    H2 = build_hk_ba_2d(p, kx, ky)
    H = H2.astype(np.complex128)
    ck = 4.0 * np.cos(0.5 * kx) * np.cos(0.5 * ky)
    re_z = ck * p["t_ib1_z"] * np.cos(0.5 * kz) + 2.0 * p["t_ibc_AB_z"] * np.cos(kz)
    im_z = ck * p["t_ib1_z"] * np.sin(0.5 * kz)
    re_x = ck * p["t_ib1_x"] * np.cos(0.5 * kz)
    im_x = ck * p["t_ib1_x"] * np.sin(0.5 * kz)
    aa_z = 2.0 * p["t_ibc_z"] * np.cos(kz)

    H[:, 0, 0] += aa_z * 0.0 + re_x
    H[:, 2, 2] -= re_x
    H[:, 0, 2] += -1j * im_x
    H[:, 2, 0] += 1j * im_x

    H[:, 1, 1] += aa_z + re_z
    H[:, 3, 3] += aa_z - re_z
    H[:, 1, 3] += -1j * im_z
    H[:, 3, 1] += 1j * im_z
    return H


def bare_properties(p: dict, nk: int = 80, nkz: int = 0, n_tot: float = 3.0, beta: float = 1e6):
    """Discrete mesh mu, occupations and band maxima.

    With beta>1e4 the step approximation may not give exactly n_tot on
    a mesh with degeneracies. The matched comparison uses beta=145.
    """
    if nkz == 0:
        kx, ky, w = make_kgrid_2d_irred(nk)
        H = build_hk_ba_2d(p, kx, ky)
    else:
        kx, ky, kz, w = make_kgrid_3d_irred(nk, nkz)
        H = build_hk_ba_3d(p, kx, ky, kz)
    evals, evecs = np.linalg.eigh(H)

    def occ_at(mu):
        if beta > 1e4:
            f = (evals <= mu).astype(np.float64)
        else:
            x = np.clip(beta * (evals - mu), -500.0, 500.0)
            f = 1.0 / (np.exp(x) + 1.0)
        return 2.0 * np.sum(w[:, None] * f)

    from scipy.optimize import brentq
    mu = brentq(lambda m: occ_at(m) - n_tot, evals.min() - 1.0, evals.max() + 1.0, xtol=1e-12)
    if beta > 1e4:
        f = (evals <= mu).astype(np.float64)
    else:
        x = np.clip(beta * (evals - mu), -500.0, 500.0)
        f = 1.0 / (np.exp(x) + 1.0)
    # orbital occupations (both spins combined)
    prob = np.abs(evecs) ** 2  # (Nk, orb, band)
    n_orb = 2.0 * np.einsum("k,kob,kb->o", w, prob, f)
    # M point energy of z+
    kz_list = np.array([0.0]) if nkz == 0 else np.linspace(0, np.pi, nkz // 2 + 1)
    if nkz == 0:
        HM = build_hk_ba_2d(p, np.array([np.pi]), np.array([np.pi]))[0]
        eM_zp = float(HM[1, 1] - mu)
        eM_zp_range = (eM_zp, eM_zp)
    else:
        HM = build_hk_ba_3d(p, np.full_like(kz_list, np.pi), np.full_like(kz_list, np.pi), kz_list)
        # In BA basis at M, V=Vp=0 and t_ib1=0, so x± decouple from z±; z+ mixes with z- via t_ib1=0 so diagonal!
        evM = np.linalg.eigvalsh(HM)
        # Find band with highest z+ weight at kz=0
        _, vec0 = np.linalg.eigh(HM[0])
        ib = int(np.argmax(np.abs(vec0[1, :])))
        eM_zp_list = np.linalg.eigvalsh(HM)[:, ib] - mu
        eM_zp = float(eM_zp_list[0])
        eM_zp_range = (float(eM_zp_list.min()), float(eM_zp_list.max()))

    # Band index 0 is the lowest band across the entire BZ; at M=(pi,pi) it is pure z+
    # (and elsewhere it is the bonding x+/z+ band whose global maximum gives the gamma top
    # as long as band 0 stays below band 1; check z+ weight > 0.5 too).
    e_gamma_bz_max = float(evals[:, 0].max() - mu)
    return dict(
        mu=mu,
        n_orb_ba=n_orb,
        n_x=float(n_orb[0] + n_orb[2]) / 2.0,  # per Ni site, both spins
        n_z=float(n_orb[1] + n_orb[3]) / 2.0,  # per Ni site, both spins
        eM_zp=eM_zp,
        eM_zp_range=eM_zp_range,
        e_gamma_bz_max=e_gamma_bz_max,
    )


def lowdin_11orb_check(d_eps_d: float = 0.0):
    """Diagonal-p check of lowdin_dp.py at reference energy zero.

    Positive shift lowers all ligand levels relative to the d levels.
    The two inner-pz amplitudes cancel in the even dimer combination.
    """
    t1, t2, t3, t6 = -1.564, 0.747, -1.625, 1.366
    ex, ez = -1.057, -1.161

    def eval_eff(shift):
        ep, inner, outer = 4.936 + shift, 4.294 + shift, 3.772 + shift
        sx = 4*t1**2/ep
        sz = 4*t2**2/ep + t3**2/inner + t6**2/outer
        return dict(shift=shift, dE_eff=(ex+sx)-(ez+sz), t1x_eff=-t1**2/ep,
                    t1z_eff=-t2**2/ep, tpz_eff=-t3**2/inner, t3xz_eff=-t1*t2/ep,
                    eM_zp_rel_ex=ez + 8*t2**2/ep + t6**2/outer - (ex+sx))

    return eval_eff(d_eps_d), eval_eff(0.0)


if __name__ == "__main__":
    pL = model_luo2023()
    bL = bare_properties(pL, nk=120)
    print("Luo2023 bare (nk=120):", {k: (round(v, 5) if isinstance(v, float) else np.round(v, 5).tolist()) for k, v in bL.items()})
    pS = model_sakakibara2024()
    bS = bare_properties(pS, nk=120)
    print("Sakakibara2024 bare (nk=120):", {k: (round(v, 5) if isinstance(v, float) else np.round(v, 5).tolist()) for k, v in bS.items()})
    # Check 3D I4/mmm
    pL3 = model_luo2023(t_ib1_z=0.02, t_ibc_z=0.0)
    bL3 = bare_properties(pL3, nk=60, nkz=16)
    print("Luo2023 + t_ib1_z=0.02:", {k: (round(v, 5) if isinstance(v, float) else np.round(v, 5)) for k, v in bL3.items()})
    pL3c = model_luo2023(t_ib1_z=0.02, t_ibc_z=0.02)
    bL3c = bare_properties(pL3c, nk=60, nkz=16)
    print("Luo2023 + t_ib1_z=0.02 + t_ibc_z=0.02:", {k: (round(v, 5) if isinstance(v, float) else np.round(v, 5)) for k, v in bL3c.items()})
    # Löwdin 11-orbital check
    r0, _ = lowdin_11orb_check(0.0)
    rm1, _ = lowdin_11orb_check(-1.0)
    rp1, _ = lowdin_11orb_check(+1.0)
    print("\nLowdin 11-orbital (Luo Table 2):")
    print("  shift= 0 eV:", {k: round(v, 4) for k, v in r0.items()})
    print("  shift=-1 eV:", {k: round(v, 4) for k, v in rm1.items()})
    print("  shift=+1 eV:", {k: round(v, 4) for k, v in rp1.items()})
    print(f"  d(DeltaE_eff)/d(eps_d) ~ {(rp1['dE_eff'] - rm1['dE_eff'])/2.0:.4f}")
    print(f"  d(eM_zp - ex_eff)/d(eps_d) ~ {(rp1['eM_zp_rel_ex'] - rm1['eM_zp_rel_ex'])/2.0:.4f}")

#!/usr/bin/env python3
"""
Verification of Positive Theorems A & B and their sharpness counterexamples
for PC-008434:
  1. Positive Theorem A: weak-field n=1 transverse conductivity Re sigma_xy(w1)
     rounds to exact Chern number C when gap >= Delta_0, band count & velocity V
     are uniformly bounded, and w1 is below the explicit Kubo error bound.
     Tested on QWZ (C=0, 1), extended Haldane (C=2), and 2612.36038 H_2 slice (C=2).
  2. Sharpness Counterexample A (unbounded velocity, fixed gap [Delta_0, 2*Delta_0]):
     (a) Smooth 2-band C=0 skyrmion-antiskyrmion Berry-dipole lattice matching
         Re sigma_xy(w1) = 1.0 (e^2/h) identically at fixed w1 = 0.2 < Delta_0 = 1.0!
     (b) Isolated TR-broken 3-site flux-threaded molecules matching Re sigma_xy(w_j)
         at two distinct positive frequencies w1=0.15, w2=0.35 via Cauchy matrix!
  3. Positive Theorem B: weak-field n=1 longitudinal absorption Re sigma_xx(w1)
     for 3D Weyl SM (node separation pi) vs gapped trivial insulator (gap 2.0),
     plus the narrow-band Weyl SM counterexample (bandwidth < w1, node sep = pi)
     showing Re sigma_xx(w1) = 0 identically!
"""
import json
import numpy as np


def fhs_chern(d_fn, nk=64):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dx, dy, dz = d_fn(KX, KY)
    E = np.sqrt(dx**2 + dy**2 + dz**2)
    a = dx - 1j * dy; b = E + dz
    nrm = np.sqrt(np.abs(a) ** 2 + np.abs(b) ** 2)
    mask = nrm < 1e-10
    u = np.where(mask, 1.0 + 0j, a / np.where(mask, 1.0, nrm))
    v = np.where(mask, 0.0 + 0j, -b / np.where(mask, 1.0, nrm))
    Ux = np.conj(u) * np.roll(u, -1, axis=0) + np.conj(v) * np.roll(v, -1, axis=0)
    Uy = np.conj(u) * np.roll(u, -1, axis=1) + np.conj(v) * np.roll(v, -1, axis=1)
    Ux /= np.abs(Ux); Uy /= np.abs(Uy)
    plaq = Ux * np.roll(Uy, -1, axis=0) / (np.roll(Ux, -1, axis=1) * Uy)
    return float(np.sum(np.angle(plaq)) / (2.0 * np.pi))


def kubo_sigma_xy_2band(dv_fn, omega, nk=96):
    """Compute Re sigma_xy(omega) in units of e^2/h for 2-band insulator H = d.sigma,
    for 0 <= omega < min gap.
    Exact formula: (e^2/h) * (1/(2pi)) int d^2k Omega_v(k) * Delta(k)^2 / (Delta(k)^2 - omega^2),
    where Omega_v(k) = +(1/2) d_hat . (d_x d_hat x d_y d_hat) (check sign with C)."""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dx, dy, dz, vx_x, vx_y, vx_z, vy_x, vy_y, vy_z = dv_fn(KX, KY)
    E = np.sqrt(dx**2 + dy**2 + dz**2)
    Delta = 2.0 * E
    # Berry curvature of lower band: Omega = + d . (d_x d x d_y d) / (2 E^3)
    cx = vy_y * vx_z - vy_z * vx_y  # actually d_x d x d_y d:
    cx = vx_y * vy_z - vx_z * vy_y
    cy = vx_z * vy_x - vx_x * vy_z
    cz = vx_x * vy_y - vx_y * vy_x
    Om = (dx * cx + dy * cy + dz * cz) / (2.0 * E**3)
    # Normalization: Chern = (1/(2pi)) int BZ Omega d^2k = 2*pi * mean(Omega)!
    # Check: BZ area is (2pi)^2, so (1/(2pi)) * (2pi)^2 * mean = 2*pi * mean(Omega)
    C_kubo = float(2.0 * np.pi * np.mean(Om))
    wt = Delta**2 / (Delta**2 - omega**2)
    sig_xy = float(2.0 * np.pi * np.mean(Om * wt))
    # Compute uniform upper bounds: Delta_min, V_max = max(|v_x|, |v_y|) operator norm
    V_x = np.sqrt(vx_x**2 + vx_y**2 + vx_z**2)
    V_y = np.sqrt(vy_x**2 + vy_y**2 + vy_z**2)
    V_max = float(max(np.max(V_x), np.max(V_y)))
    D_min = float(np.min(Delta))
    # Explicit Theorem A error bound (d_v=1, d_c=1, A_cell=1, hbar=1):
    # |Om| = 2 |Im(r_x r_y)| <= 2 * V_max^2 / D_min^2
    # |Re sigma_xy(w) - C| <= (1/(2pi)) * (2pi)^2 * 2*(V^2/D^2) * w^2/(D^2-w^2) = 4*pi*(V^2/D^2)*w^2/(D^2-w^2)
    # Wait: check factor! (e^2/h) = (e^2/(2pi hbar)), while Kubo had (e^2/hbar) * (1/(2pi)^2) * A_BZ * Om_max = (e^2/h) * (2pi) * Om_max!
    # For 2-band: |Om| <= |v_x||v_y| / (2 E^2) = 2 V^2 / D^2 (wait: d_hat x d_hat has norm <= (V/E)^2 = 4 V^2 / D^2, times 1/2 = 2 V^2/D^2)!
    bound = float(4.0 * np.pi * (V_max / D_min) ** 2 * (omega**2 / (D_min**2 - omega**2)))
    return C_kubo, sig_xy, D_min, V_max, bound


def qwz(m):
    def f(kx, ky):
        z = np.zeros_like(kx)
        return (np.sin(kx), np.sin(ky), m - np.cos(kx) - np.cos(ky),
                np.cos(kx), z, np.sin(kx), z, np.cos(ky), np.sin(ky))
    return f


def chern2_slice(m=1.0):
    """2D slice of double-Weyl Hamiltonian H_2 (arXiv:2612.36038 Eq. 18, |C|=2):
    d = (cos kx - cos ky, sin kx sin ky, m - cos kx - cos ky) (check Chern = +-2!)."""
    def f(kx, ky):
        z = np.zeros_like(kx)
        return (np.cos(kx) - np.cos(ky), np.sin(kx) * np.sin(ky), m - np.cos(kx) - np.cos(ky),
                -np.sin(kx), np.cos(kx) * np.sin(ky), np.sin(kx),
                np.sin(ky), np.sin(kx) * np.cos(ky), np.sin(ky))
    return f


def extended_haldane_c2():
    """Simple square-lattice C=2 2-band Chern insulator:
    d = (sin(2kx), sin(ky), 1.0 - cos(2kx) - cos(ky))."""
    def f(kx, ky):
        z = np.zeros_like(kx)
        return (np.sin(2 * kx), np.sin(ky), 1.0 - np.cos(2 * kx) - np.cos(ky),
                2 * np.cos(2 * kx), z, 2 * np.sin(2 * kx),
                z, np.cos(ky), np.sin(ky))
    return f


def skyrmion_dipole_counterexample(w1=0.2, Delta0=1.0):
    """Explicit smooth 2-band trivial (C=0) insulator with gap in [Delta0, 2*Delta0]
    and Re sigma_xy(w1) = 1.0 (e^2/h) EXACTLY at w1 = 0.2!
    Place a skyrmion of charge +M inside a disk of radius r0 centered at (-pi/2, 0)
    with uniform gap Delta_a = Delta0, and an antiskyrmion of charge -M inside a disk
    centered at (+pi/2, 0) with uniform gap Delta_b in (Delta0, 2*Delta0].
    Outside the two disks, d_hat = (0, 0, 1) (north pole, Omega = 0), gap smoothly
    interpolates between Delta0 and 2*Delta0 while keeping |d| in [Delta0/2, Delta0]!"""
    # Exact polar winding map inside disk of radius r0:
    # Let u = r/r0 in [0, 1], theta = atan2(y, x).
    # Smooth C^infty profile f(u): f(0) = pi (south pole), f(1) = 0 (north pole) -> skyrmion charge +-M!
    # Winding: d_hat = (sin f(u) cos(M theta), sin f(u) sin(M theta), cos f(u))
    # For |d| = R(x,y) = 0.5 * Delta(x,y), exact gap is Delta(x,y) everywhere!
    # Analytic integral of Omega * w(Delta):
    #   Re sigma_xy(w1) = M * (Delta_a^2 / (Delta_a^2 - w1^2) - Delta_b^2 / (Delta_b^2 - w1^2))
    # Solve for M and Delta_b analytically.
    # At Delta_a = 1.0, Delta_b = 2.0, w1 = 0.2:
    #   Delta_a^2/(Delta_a^2-w1^2) - Delta_b^2/(Delta_b^2-w1^2) = 1/0.96 - 4/3.96 = 0.031565656...
    # So M = 32 gives 32 * 0.031565656 = 1.0101 > 1.0!
    # Tune Delta_b in (1.0, 2.0) so M * (f(Delta_a) - f(Delta_b)) = 1.0 EXACTLY:
    #   f(Delta_b) = f(Delta_a) - 1/M = 1/0.96 - 1/32 = 0.96901... no: 1.0416667 - 0.03125 = 1.0104167!
    #   Delta_b^2 = w1^2 * f_b / (f_b - 1) = 0.04 * 1.0104167 / 0.0104167 = 3.88 => Delta_b = sqrt(3.88) = 1.96977156!
    M = 32
    Da = Delta0
    fa = Da**2 / (Da**2 - w1**2)
    fb = fa - 1.0 / M
    Db = float(np.sqrt(w1**2 * fb / (fb - 1.0)))
    assert Da < Db <= 2.0 * Da

    # Compute exact Chern & Re sigma_xy(w1) directly on a 2D Brillouin-zone polar-disk patch!
    r0 = 0.9
    nr, nt = 200, 1024
    # Gauss/trapezoidal in u in [0, 1] and theta in [0, 2pi)
    us = (np.arange(nr) + 0.5) / nr
    du = 1.0 / nr
    def smooth_f(u):
        # C^infty from pi at u=0 to 0 at u=1, flat to all orders at u=0,1
        e1 = np.exp(-1.0 / u)
        e2 = np.exp(-1.0 / (1.0 - u))
        return np.pi * (1.0 - e1 / (e1 + e2))
    # derivative f'(u) by exact formula (or central diff with h=1e-7)
    h = 1e-7
    fu = smooth_f(us)
    fpu = (smooth_f(us + h) - smooth_f(us - h)) / (2.0 * h)
    # Exact Berry curvature density in (u, theta) coordinates:
    # d_hat . (d_u d_hat x d_theta d_hat) / 2 = (1/2) * sin(f) * f'(u) * M
    # (Wait: check sign of Chern! int_0^1 du int_0^{2pi} dtheta (1/2) sin(f) f'(u) M = pi M [ -cos f ]_0^1 = pi M (-1 - 1) = -2pi M => C = -M!)
    # Use -M on disk a (gives C_a = +M) and +M on disk b (gives C_b = -M)!
    om_a_int = float(np.sum(0.5 * np.sin(fu) * fpu * (-M) * du))  # normalized by 1/(2pi) * 2pi = 1!
    om_b_int = float(np.sum(0.5 * np.sin(fu) * fpu * (+M) * du))
    C_total = om_a_int + om_b_int
    sig_xy = om_a_int * (Da**2 / (Da**2 - w1**2)) + om_b_int * (Db**2 / (Db**2 - w1**2))
    # Max velocity |d/dk d| = max |R * f'(u) / r0, R * M * sin(f) / (u * r0)|
    # Compute exact max over u grid!
    v_disk_a = float(max(np.max(0.5 * Da * np.abs(fpu) / r0),
                         np.max(0.5 * Da * M * np.abs(np.sin(fu)) / (us * r0))))
    v_disk_b = float(max(np.max(0.5 * Db * np.abs(fpu) / r0),
                         np.max(0.5 * Db * M * np.abs(np.sin(fu)) / (us * r0))))
    return {
        "M": M, "w1": w1, "Delta_a": Da, "Delta_b": Db,
        "C_disk_a": om_a_int, "C_disk_b": om_b_int, "C_total": C_total,
        "Re_sigma_xy_at_w1": sig_xy,
        "V_max_lower_bound": max(v_disk_a, v_disk_b),
        "gap_range": [Da, 2.0 * Da],
    }


def triangle_molecule_cauchy_demo():
    """Isolated 3-site equilateral triangle molecule with magnetic flux Phi per plaquette
    (zero inter-cell hopping, C=0 strictly). Matches BOTH Re sigma_xy(w1) and Re sigma_xy(w2)
    for ANY two distinct positive frequencies w1=0.15, w2=0.35 < Delta_0=1.0!"""
    # Equilateral triangle vertices r_k = a_r (cos(2pi k/3), sin(2pi k/3)), hopping -t e^{i Phi/3}
    def tri_sig_xy(t, phi, omegas):
        # 3x3 Hermitian matrix
        p = np.exp(1j * phi / 3.0)
        H = np.array([[0, -t * p, -t * np.conj(p)],
                      [-t * np.conj(p), 0, -t * p],
                      [-t * p, -t * np.conj(p), 0]], dtype=complex)
        ev, vecs = np.linalg.eigh(H)
        # position operators (a_r = 1)
        angs = np.array([0.0, 2 * np.pi / 3, 4 * np.pi / 3])
        X = np.diag(np.cos(angs)).astype(complex)
        Y = np.diag(np.sin(angs)).astype(complex)
        # velocity operators v_j = i [H, r_j]
        # Kubo: Re sigma_xy(w) = sum_{m>0} (-2 Im(r^x_{0m} r^y_{m0})) * D_m^2 / (D_m^2 - w^2)
        # (in units of e^2/h, multiply by 2pi)
        u0 = vecs[:, 0]
        res = []
        oms = []
        gaps = []
        for m in (1, 2):
            um = vecs[:, m]
            Dm = float(ev[m] - ev[0])
            rx = np.vdot(u0, X @ um)
            ry = np.vdot(um, Y @ u0)
            Om_m = float(-2.0 * np.imag(rx * ry))
            oms.append(Om_m)
            gaps.append(Dm)
        for w in omegas:
            s = sum(om * (D**2 / (D**2 - w**2)) for om, D in zip(oms, gaps))
            res.append(float(2.0 * np.pi * s))
        return np.array(res), gaps, oms

    omegas = [0.15, 0.35]
    # Two distinct triangle species with different hoppings t1, t2 (both min gap >= 1.0!)
    s1, g1, o1 = tri_sig_xy(t=1.0, phi=0.7, omegas=omegas)
    s2, g2, o2 = tri_sig_xy(t=2.0, phi=0.7, omegas=omegas)
    S = np.column_stack([s1, s2])
    det = float(np.linalg.det(S))
    target = np.array([1.0, 1.0])  # mimic C=1 flat-band Chern insulator!
    weights = np.linalg.solve(S, target)
    # Note: flipping flux phi -> -phi flips sign of s_r! So if weight w_r < 0, use -phi with |w_r| > 0!
    return {
        "omegas": omegas,
        "species1_t1_phi0.7": {"gaps": g1, "Om": o1, "sig_xy": s1.tolist()},
        "species2_t2_phi0.7": {"gaps": g2, "Om": o2, "sig_xy": s2.tolist()},
        "det_S": det,
        "target_sig_xy": target.tolist(),
        "weights_signed_flux": weights.tolist(),
        "check_residual": float(np.linalg.norm(S @ weights - target)),
    }


def weyl_vs_trivial_theorem_b():
    """Verify Positive Theorem B: weak-field n=1 Re sigma_xx(w1) (Lorentzian-broadened
    convergence as eta -> 0+) for 3D Weyl SM vs gapped trivial insulator vs narrow-band SM."""
    w1 = 0.25
    def sig_xx_3d(m0, scale, eta, nk=128):
        # Exploit even symmetry in kx, ky, kz -> integrate [0, pi)^3!
        kh = np.linspace(0.0, np.pi, nk // 2, endpoint=False) + np.pi / nk
        KX, KY, KZ = np.meshgrid(kh, kh, kh, indexing="ij")
        dx = scale * np.sin(KX)
        dy = scale * np.sin(KY)
        dz = scale * (m0 - np.cos(KX) - np.cos(KY) - np.cos(KZ))
        E = np.sqrt(dx**2 + dy**2 + dz**2)
        D = 2.0 * E
        dvx = dx * (scale * np.cos(KX)) + dz * (scale * np.sin(KX))
        vvc2 = scale**2 - (dvx / E) ** 2
        # Gaussian broadened delta (no Lorentzian BZ-volume tail!)
        delta_w = np.exp(-0.5 * ((D - w1) / eta) ** 2) / (np.sqrt(2.0 * np.pi) * eta)
        return float((np.pi / w1) * np.mean(vvc2 * delta_w)), float(np.min(D)), float(np.max(D))

    rows = {}
    for label, m0, sc, nk_use in [
        ("Weyl_SM_m2_scale1", 2.0, 1.0, 128),
        ("Trivial_m4_scale1", 4.0, 1.0, 64),
        ("Narrow_Weyl_SM_m2_scale0.02", 2.0, 0.02, 64),
    ]:
        vals = {}
        for eta in [0.05, 0.03, 0.02]:
            s, dmin, dmax = sig_xx_3d(m0, sc, eta, nk=nk_use)
            vals[f"eta_{eta}"] = s
        rows[label] = {"gap_min": dmin, "bw_max": dmax, "Re_sigma_xx_w0.25": vals}
    # Analytic continuum Weyl result (e=hbar=1, v_F=1): per node Re sigma_xx(w) = w/(24 pi);
    # for 2 Weyl nodes: w/(12 pi) = e^2 w / (6 h v_F).
    rows["analytic_continuum_2nodes_w0.25"] = float(w1 / (12.0 * np.pi))
    return {"w1": w1, "models": rows}


def main():
    print("=== 1. Positive Theorem A (weak-field Re sigma_xy(w1) -> exact C) ===")
    models_a = {
        "QWZ_m3_C0": qwz(3.0),
        "QWZ_m1_C1": qwz(1.0),
        "ExtendedHaldane_C2": extended_haldane_c2(),
        "MultiWeyl_H2_slice_m1_C2": chern2_slice(1.0),
    }
    w_test = 0.02
    thm_a = {}
    for name, fn in models_a.items():
        C_k, sig, D_min, V_max, bound = kubo_sigma_xy_2band(fn, w_test, nk=96)
        err = abs(sig - round(C_k))
        thm_a[name] = {
            "C_kubo": C_k, "Re_sigma_xy": sig, "rounded": int(round(sig)),
            "abs_err": err, "explicit_bound": bound,
            "bound_holds": bool(err <= bound),
            "D_min": D_min, "V_max": V_max, "omega": w_test,
        }
        print(f"  {name:26s}: C={C_k:+.6f}, sig_xy={sig:+.6f}, err={err:.3e} <= bound={bound:.3e} ({err <= bound})")

    print("\n=== 2. Counterexample A1: C=0 skyrmion-antiskyrmion Berry dipole ===")
    ce_a1 = skyrmion_dipole_counterexample(w1=0.2, Delta0=1.0)
    print(json.dumps(ce_a1, indent=2))

    print("\n=== 3. Counterexample A2: 3-site flux-threaded molecule (Cauchy matrix) ===")
    ce_a2 = triangle_molecule_cauchy_demo()
    print(json.dumps(ce_a2, indent=2))

    print("\n=== 4. Positive Theorem B & narrow-band Weyl SM counterexample ===")
    thm_b = weyl_vs_trivial_theorem_b()
    print(json.dumps(thm_b, indent=2))

    out = {
        "theorem_A": thm_a,
        "counterexample_A1_berry_dipole": ce_a1,
        "counterexample_A2_triangle_molecule": ce_a2,
        "theorem_B_and_narrow_weyl": thm_b,
    }
    with open("positive_theorems_data.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved positive_theorems_data.json")


if __name__ == "__main__":
    main()

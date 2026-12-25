"""Continuum 2n x 2n SWMc model for rhombohedral (ABC-stacked) n-layer graphene.

Parameters from Ghazaryan, Holder, Berg, Serbyn, Phys. Rev. B 107, 104502 (2023)
[arXiv:2211.02492], Methods table (ABC graphene parameters).
Basis: (A_1, B_1, A_2, B_2, ..., A_n, B_n).
"""
from __future__ import annotations

import numpy as np
from dataclasses import dataclass

# Physical constants
A_GRAPHENE = 0.246          # nm
D_INTERLAYER = 0.335        # nm
HBAR_VS = 13.164239130952   # meV * nm (v_s = 2.0e4 m/s)
G_PHONON_MONO = 0.474       # eV * nm^2 (Chou et al. PRL 137, 026001 / arXiv:2512.23790)
E2_OVER_4PI_EPS0 = 1.439964547842567  # eV * nm
EPS0_E_OVER_V_PER_NM = 0.05526349406  # (e / (V * nm))? Check: eps0 = 8.854e-12 F/m = 0.05526 e/(V*nm)
# Convert n_e in 10^12 cm^-2 = 0.01 nm^-2
NE_UNIT = 0.01              # 1e12 cm^-2 -> nm^-2
KB_MEV = 0.08617333262      # meV / K


@dataclass(frozen=True)
class SWMcParams:
    gamma0: float = 3.1      # eV
    gamma1: float = 0.38     # eV
    gamma2: float = -0.015   # eV
    gamma3: float = -0.29    # eV
    gamma4: float = -0.141   # eV
    delta: float = 0.0105    # eV
    a: float = A_GRAPHENE    # nm

    @property
    def v0(self) -> float:
        return (np.sqrt(3.0) / 2.0) * self.a * self.gamma0

    @property
    def v3(self) -> float:
        return (np.sqrt(3.0) / 2.0) * self.a * self.gamma3

    @property
    def v4(self) -> float:
        return (np.sqrt(3.0) / 2.0) * self.a * self.gamma4

    @property
    def k_star(self) -> float:
        return self.gamma1 / self.v0


def build_hamiltonian_batch(
    n: int,
    kx: np.ndarray,
    ky: np.ndarray,
    u_layers: np.ndarray,
    tau: int = 1,
    params: SWMcParams = SWMcParams(),
) -> np.ndarray:
    """Build (..., 2n, 2n) Hermitian SWMc Hamiltonian in eV for arrays kx, ky (nm^-1).

    u_layers: shape (n,), layer potentials in eV.
    Follows Ghazaryan et al. (2023) Eq. in Methods:
      pi = tau * kx + i * ky
      H_{l,l} = [[u_l + delta_A, v0 * pi^dag], [v0 * pi, u_l + delta_B]]
      H_{l,l+1} = [[v4 * pi^dag, v3 * pi], [gamma1, v4 * pi^dag]]
      H_{l,l+2} = [[0, gamma2 / 2], [0, 0]]
    """
    kx = np.asarray(kx, dtype=np.float64)
    ky = np.asarray(ky, dtype=np.float64)
    shape = kx.shape
    dim = 2 * n
    H = np.zeros(shape + (dim, dim), dtype=np.complex128)

    pi = tau * kx + 1j * ky
    pid = np.conj(pi)
    v0, v3, v4 = params.v0, params.v3, params.v4
    g1, g2, d = params.gamma1, params.gamma2, params.delta

    for l in range(n):
        ia, ib = 2 * l, 2 * l + 1
        dA = 0.0 if l == 0 else d
        dB = 0.0 if l == n - 1 else d
        H[..., ia, ia] = u_layers[l] + dA
        H[..., ib, ib] = u_layers[l] + dB
        H[..., ia, ib] = v0 * pid
        H[..., ib, ia] = v0 * pi

        if l + 1 < n:
            na, nb = 2 * (l + 1), 2 * (l + 1) + 1
            H[..., ia, na] = v4 * pid
            H[..., ia, nb] = v3 * pi
            H[..., ib, na] = g1
            H[..., ib, nb] = v4 * pid
            # Hermitian conjugate
            H[..., na, ia] = v4 * pi
            H[..., nb, ia] = v3 * pid
            H[..., na, ib] = g1
            H[..., nb, ib] = v4 * pi

        if l + 2 < n:
            na, nb = 2 * (l + 2), 2 * (l + 2) + 1
            H[..., ia, nb] = 0.5 * g2
            H[..., nb, ia] = 0.5 * g2

    return H


def build_velocity_operators(
    n: int,
    tau: int = 1,
    params: SWMcParams = SWMcParams(),
) -> tuple[np.ndarray, np.ndarray]:
    """Constant k-independent velocity operators dH/dkx and dH/dky (eV * nm)."""
    dim = 2 * n
    vx = np.zeros((dim, dim), dtype=np.complex128)
    vy = np.zeros((dim, dim), dtype=np.complex128)
    v0, v3, v4 = params.v0, params.v3, params.v4
    # pi = tau * kx + i * ky -> d(pi)/dkx = tau, d(pi)/dky = i
    # pid = tau * kx - i * ky -> d(pid)/dkx = tau, d(pid)/dky = -i
    dpi_x, dpid_x = float(tau), float(tau)
    dpi_y, dpid_y = 1j, -1j

    for l in range(n):
        ia, ib = 2 * l, 2 * l + 1
        vx[ia, ib] = v0 * dpid_x
        vx[ib, ia] = v0 * dpi_x
        vy[ia, ib] = v0 * dpid_y
        vy[ib, ia] = v0 * dpi_y
        if l + 1 < n:
            na, nb = 2 * (l + 1), 2 * (l + 1) + 1
            vx[ia, na] = v4 * dpid_x
            vx[ia, nb] = v3 * dpi_x
            vx[ib, nb] = v4 * dpid_x
            vx[na, ia] = v4 * dpi_x
            vx[nb, ia] = v3 * dpid_x
            vx[nb, ib] = v4 * dpi_x

            vy[ia, na] = v4 * dpid_y
            vy[ia, nb] = v3 * dpi_y
            vy[ib, nb] = v4 * dpid_y
            vy[na, ia] = v4 * dpi_y
            vy[nb, ia] = v3 * dpid_y
            vy[nb, ib] = v4 * dpi_y
    return vx, vy


def linear_layer_potentials(n: int, vz_ev: float) -> np.ndarray:
    """Linear potential with adjacent-layer drop vz_ev: u_1 - u_n = (n-1) vz_ev."""
    idx = np.arange(n, dtype=np.float64)
    return vz_ev * ((n - 1) / 2.0 - idx)


def eig_and_geometry(
    n: int,
    kx: np.ndarray,
    ky: np.ndarray,
    u_layers: np.ndarray,
    band_idx: int | None = None,
    tau: int = 1,
    params: SWMcParams = SWMcParams(),
) -> dict:
    """Compute active-band energy (eV), eigenvector, velocity, Berry curvature, and quantum metric.

    Default band_idx = n (lowest conduction band, 0-indexed out of 2n bands).
    Conventions:
      Q_{ij} = sum_{m != c} <c|v_i|m><m|v_j|c> / (E_c - E_m)^2
      g_{ij} = Re Q_{ij}
      Omega_{xy} = -2 Im Q_{xy}
      Also returns b_form = +2 Im Q_{xy} = -Omega_{xy} for direct sign check against
      <u_k|u_k'> <u_{-k}|u_{-k'}>.
    """
    if band_idx is None:
        band_idx = n  # lowest conduction band
    kx = np.asarray(kx, dtype=np.float64)
    ky = np.asarray(ky, dtype=np.float64)
    shape = kx.shape
    H = build_hamiltonian_batch(n, kx, ky, u_layers, tau=tau, params=params)
    evals, evecs = np.linalg.eigh(H)  # (..., 2n), (..., 2n, 2n)
    vx, vy = build_velocity_operators(n, tau=tau, params=params)

    Ec = evals[..., band_idx]
    uc = evecs[..., :, band_idx]  # (..., 2n)

    # Compute <m|v_i|c> for all m
    vx_c = np.einsum("ij,...j->...i", vx, uc)
    vy_c = np.einsum("ij,...j->...i", vy, uc)
    mvx = np.einsum("...im,...i->...m", np.conj(evecs), vx_c)  # <m|vx|c>
    mvy = np.einsum("...im,...i->...m", np.conj(evecs), vy_c)  # <m|vy|c>

    vel_x = np.real(mvx[..., band_idx])
    vel_y = np.real(mvy[..., band_idx])

    dE = Ec[..., None] - evals  # E_c - E_m
    mask = np.ones(2 * n, dtype=bool)
    mask[band_idx] = False
    dE_m = dE[..., mask]
    # Regularize exact accidental degeneracies safely
    inv_dE2 = np.where(np.abs(dE_m) > 1e-12, 1.0 / (dE_m * dE_m), 0.0)
    mx = mvx[..., mask]
    my = mvy[..., mask]

    Qxx = np.sum((np.conj(mx) * mx) * inv_dE2, axis=-1).real
    Qyy = np.sum((np.conj(my) * my) * inv_dE2, axis=-1).real
    Qxy = np.sum((np.conj(mx) * my) * inv_dE2, axis=-1)

    omega_xy = -2.0 * Qxy.imag  # standard: -2 Im <dx u | (1-P) | dy u>
    tr_g = Qxx + Qyy
    det_g = Qxx * Qyy - Qxy.real * Qxy.real

    # Layer weight on layer 0 (top surface, A1+B1) and layer n-1 (bottom surface)
    w_top = np.abs(uc[..., 0]) ** 2 + np.abs(uc[..., 1]) ** 2
    w_bot = np.abs(uc[..., 2 * (n - 1)]) ** 2 + np.abs(uc[..., 2 * (n - 1) + 1]) ** 2

    # Next conduction band energy and valence band top energy (for gap/overlap check)
    E_val = evals[..., n - 1]
    E_c2 = evals[..., n + 1] if n + 1 < 2 * n else np.full_like(Ec, np.inf)

    return {
        "E": Ec,
        "E_val": E_val,
        "E_c2": E_c2,
        "u": uc,
        "vx": vel_x,
        "vy": vel_y,
        "omega_xy": omega_xy,
        "g_xx": Qxx,
        "g_yy": Qyy,
        "g_xy": Qxy.real,
        "tr_g": tr_g,
        "det_g": det_g,
        "w_top": w_top,
        "w_bot": w_bot,
        "evals": evals,
        "evecs": evecs,
    }


def chiral_analytic_bk2(n: int, r: np.ndarray) -> np.ndarray:
    """Exact chiral-limit B_N(k) k^2 for holomorphic surface state (1, x, ..., x^{N-1}), r = v0 k / g1."""
    r = np.asarray(r, dtype=np.float64)
    u = r * r
    out = np.empty_like(u)
    ls = np.arange(n, dtype=np.float64)
    for idx, ui in np.ndenumerate(u):
        if np.isinf(n):
            out[idx] = 2.0 * ui / (1.0 - ui) ** 2 if ui < 1.0 else np.nan
        elif abs(ui - 1.0) < 1e-6:
            out[idx] = (n * n - 1.0) / 6.0
        else:
            # Stable computation for any ui >= 0
            logw = ls * np.log(max(ui, 1e-300)) if ui > 0 else np.where(ls == 0, 0.0, -np.inf)
            logw -= np.max(logw)
            w = np.exp(logw)
            w /= np.sum(w)
            var_l = np.sum((ls * ls) * w) - (np.sum(ls * w)) ** 2
            # Note: u * d<l>/du = Var(l) identically!
            out[idx] = 2.0 * var_l
    return out


def chiral_inf_bk2(r: np.ndarray) -> np.ndarray:
    """Infinite-layer (n -> inf) chiral-limit B_inf(k) k^2 = 2 r^2 / (1 - r^2)^2 for r < 1."""
    r = np.asarray(r, dtype=np.float64)
    u = r * r
    return np.where(u < 1.0, 2.0 * u / np.maximum(1.0 - u, 1e-15) ** 2, np.nan)


def hartree_layer_potentials(
    n: int,
    n_e_1e12: float,
    d_ext_v_per_nm: float,
    eps_r: float = 5.0,
    tau: int = 1,
    params: SWMcParams = SWMcParams(),
    k_max: float = 0.85,
    nk: int = 61,
    mix: float = 0.3,
    max_iter: int = 80,
    tol_ev: float = 1e-6,
    temp_k: float = 1.0,
    single_flavor: bool = True,
    u_init: np.ndarray | None = None,
) -> dict:
    """Self-consistent layer-resolved Hartree potential for single-flavor (QM) doped RMG.

    Electrostatics (parallel-plate capacitor between adjacent layers, symmetric background):
      Let d_il = 0.335 nm, eps_r = relative dielectric constant of graphene stack.
      External field E_ext = D / (eps0 * eps_r) gives potential drop between layers:
        dV_ext = e * (D / eps0) * d_il / eps_r.
      Layer charge density delta_n_l = n_l - n_l^{(0)} (measured from charge neutrality,
      summing over active excess carriers above valence bands).
      Using Gauss's law between layer l and l+1:
        E_{l,l+1} = [D / eps0 + (e / eps0) * (sum_{m<=l} delta_n_m - n_e / 2)] / eps_r
      wait: double-check sign!
      With symmetric dual-gate biasing at net carrier density n_e:
        External displacement field is D = (D_top + D_bot) / 2, and D_bot - D_top = -e * n_e
        (for electrons with charge -e, or write rho_m = -e delta_n_m, so Gauss gives
        D_{l,l+1} = D_bot + sum_{m<=l} rho_m = (D - e*n_e/2) + sum_{m<=l} (-e delta_n_m)?
        Check: if all delta_n_m = n_e / n and D = 0, then at center (m <= n/2),
        sum_{m<=l} delta_n_m = n_e/2 -> field cancels to zero!
        Specifically, for electron charge q = -e and D_ext pointing from layer n to layer 1:
        Let u_l = q * phi_l = -e * phi_l. Since E_z = -d phi/dz, u_{l+1} - u_l = -e (phi_{l+1}-phi_l) = +e E_z * (z_{l+1}-z_l).
        If z_l decreases with l (layer 1 top at +z, layer n bottom at -z), then
        u_l - u_{l+1} = -e E_{l,l+1} d_il, so for E_ext > 0 pointing -z (toward layer n),
        electrons accumulate on layer 1 (lowest energy u_1 < 0) or layer n (u_n < 0).
        Define sign so D > 0 pushes excess electrons onto layer 1 (top, A1 non-dimer):
        u_l - u_{l+1} = -e * d_il / (eps0 * eps_r) * [ D_ext_eff + e * (sum_{m<=l} delta_n_m - n_e/2) ]
        Wait: check screening! Suppose D_ext_eff > 0 so u_1 < u_n (electrons pushed to layer 1).
        Then delta_n_1 > 0, so for l=1, sum_{m<=1} delta_n_m - n_e/2 = delta_n_1 - n_e/2 > 0!
        We need that to REDUCE |u_1 - u_n|, i.e., reduce the field between layer 1 and layer 2!
        So the exact screening sign is:
          F_{l,l+1} = D_ext_eff - e * (sum_{m<=l} delta_n_m - n_e / 2)
          u_{l+1} - u_l = (e * d_il / (eps0 * eps_r)) * F_{l,l+1}
        Check: if all electrons sit on layer 1 (delta_n_1 = n_e, others 0):
          sum_{m<=l} delta_n_m - n_e/2 = +n_e/2 for ALL l = 1..n-1,
          so F_{l,l+1} = D_ext_eff - e*n_e/2 (screened by half the sheet charge!).
        If all electrons sit on layer n (delta_n_n = n_e):
          sum_{m<=l} delta_n_m - n_e/2 = -n_e/2 for ALL l,
          so F_{l,l+1} = D_ext_eff + e*n_e/2 (anti-screened -> pushed back toward layer 1!).
        If D_ext_eff = 0 and n_e > 0: electrons split n_e/2 on layer 1 and n_e/2 on layer n ->
          sum_{m<=l} - n_e/2 = 0 for all l -> F = 0! Exact symmetric equilibrium!
      Shift u_l so mean(u_l) = 0.
      In units where D/eps0 is in V/nm and delta_n is in nm^-2:
        e / eps0 = 1 / 0.05526349406 = 18.095128 V * nm
        e * d_il / eps_r = (0.335 / eps_r) eV * nm / V.
        Prefactor: (e^2 d_il / (eps0 eps_r)) = 18.095128 * 0.335 / eps_r = 6.06187 / eps_r eV * nm^2.
      Note: at D = 0, single-flavor electrons are evaluated relative to charge neutrality
      (filling bands >= n; if valence bands overlap mu, hole density on valence bands is subtracted
      via filled states minus neutral reference n_bands=n).
    """
    n_e = n_e_1e12 * NE_UNIT  # nm^-2
    pref_ext = (D_INTERLAYER / eps_r)  # eV per (V/nm), since e * 1 V/nm * d_il / eps_r
    e_over_eps0 = 1.0 / EPS0_E_OVER_V_PER_NM  # 18.095128 V * nm
    kbt = temp_k * KB_MEV * 1e-3  # eV
    deg = 1.0 if single_flavor else 4.0

    # Polar or Cartesian k-grid exploiting C3 symmetry (1/3 wedge)?
    # Even simpler: uniform Cartesian grid on [-k_max, k_max]^2, fast for 2n<=40!
    ks = np.linspace(-k_max, k_max, nk)
    dk = ks[1] - ks[0]
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    # Restrict to circle |k| <= k_max for rotational cleanliness
    mask_k = (KX * KX + KY * KY) <= k_max * k_max
    kx_v = KX[mask_k]
    ky_v = KY[mask_k]
    weight = deg * (dk * dk) / (4.0 * np.pi * np.pi)  # per k-point, nm^-2

    # Note on charge neutrality subtraction:
    # We compute the density of the occupied states of the doped system minus the
    # density of the bottom n bands (neutral reference at zero displacement field).
    # Wait: even better, compute rho_l(mu) = weight * sum_{k, m} |psi_{m,l}(k)|^2 [f(E_m - mu) - Theta(n - 0.5 - m)]
    # where the subtraction removes the filled valence bands at fixed u_l!
    # Wait: subtracting neutral reference computed AT u_l = 0 vs AT current u_l?
    # Crucial physics! At finite D, valence-band polarization itself screens D (interband
    # dielectric screening, eps_graphene ~ 4-6 is already meant to include high-energy screening,
    # while the low-energy pi-band Hartree screening from the 2n x 2n model MUST include valence
    # band polarization!). So subtract the uniform background 1.0 per layer (i.e. half filling
    # per layer = sum_{sublattices A,B} 0.5 * 2 = 1.0 per layer in the single-flavor sector!).
    # Double check: at u_l = 0, each layer has sum_{m=0}^{2n-1} |psi_{m,l}(k)|^2 = 2 (A and B),
    # and half-filling (m < n) gives sum_{m<n} |psi_{m,l}(k)|^2 = 1.0 by particle-hole symmetry
    # (when g2=g4=delta=0, exact; with small g2,g4,delta, subtract neutral u=0 layer density n_l^{ref}
    # so at n_e=0, D=0 we get delta_n_l = 0 identically!).
    u0_zero = np.zeros(n, dtype=np.float64)
    H0 = build_hamiltonian_batch(n, kx_v, ky_v, u0_zero, tau=tau, params=params)
    _, ev0 = np.linalg.eigh(H0)
    # Layer occupation for bottom n bands (neutral)
    psi2_0 = np.abs(ev0[..., :, :n]) ** 2  # (nk_c, 2n, n)
    layer_ref = np.sum(psi2_0[ :, 0::2, :] + psi2_0[:, 1::2, :], axis=(0, 2)) * weight

    if u_init is not None:
        u = np.array(u_init, dtype=np.float64)
        u -= np.mean(u)
    else:
        # Initial screened guess: reduce bare V_z by a factor 1/(1+0.3*n)
        u = linear_layer_potentials(n, -pref_ext * d_ext_v_per_nm / (1.0 + 0.15 * n))

    # NOTE on sign: for D > 0, electrons go to layer 0 (top) -> u[0] < u[n-1]!
    # So u_{l+1} - u_l = +pref_ext * (d_ext - e/eps0 * (cumsum(dn) - n_e/2))
    # => u_0 = -..., u_{n-1} = +... (lowest energy on layer 0, A_1 non-dimer!).
    # Wait: let's check if A_1 (layer 0) at lowest energy gives CONDUCTION or VALENCE band!
    # At k -> 0, A_1 is the decoupled site with energy u_0 + 0, and B_n is decoupled with energy u_{n-1} + 0.
    # If u_0 < 0 < u_{n-1}, then A_1 is the VALENCE band top and B_n is the CONDUCTION band bottom!
    # If u_0 > 0 > u_{n-1}, then A_1 is the CONDUCTION band bottom and B_n is the VALENCE band top!
    # Either way, our function works for any sign of d_ext_v_per_nm!
    # To make d_ext > 0 put excess electrons (conduction band) on layer 0 (A_1, Psi_A):
    # we set u_l^{ext} decreasing with l: u_0 > u_{n-1}, i.e. d_ext > 0 -> electrons on layer n-1 (B_n)
    # Wait: just keep the exact electrostatics formula:
    # u_l = -e phi_l, E_z = D/eps -> if D > 0 puts electrons on layer n-1 (lower energy u_{n-1} < u_0),
    # then F_{l,l+1} = D/eps0 + e/eps0 * (sum_{m<=l} dn_m - n_e/2) ??
    # Check: electrons on layer n-1 => dn_0 = 0, dn_{n-1} = n_e => sum_{m<=l} dn_m - n_e/2 = -n_e/2 < 0!
    # u_{l+1} - u_l = -pref_ext * F_{l,l+1} = -pref_ext * (d_ext - e/eps0 * n_e/2)!
    # YES!! Check!
    #   u_{l+1} - u_l = -pref_ext * [d_ext + (e/eps0) * (sum_{m<=l} dn_m - n_e/2)]
    # Test 1: d_ext > 0, n_e = 0, dn = 0 => u_{l+1} < u_l => u_0 > u_{n-1} => layer n-1 (B_n) gets electrons!
    # Test 2: d_ext > 0, all electrons on layer n-1 (dn_{n-1} = n_e) => sum_{m<=l} dn_m = 0 =>
    #         F = d_ext - (e/eps0) n_e / 2 (SCREENED!).
    # Test 3: d_ext > 0, valence polarization gives dn_0 > 0 (holes on 0 -> dn_0 < 0!) and dn_{n-1} > 0 =>
    #         sum_{m<=l} dn_m = dn_0 < 0 => F = d_ext - (e/eps0)|dn_0| - (e/eps0)n_e/2 (SCREENED!).
    # Test 4: d_ext = 0, n_e > 0, dn_0 = dn_{n-1} = n_e/2 => sum - n_e/2 = 0 => F = 0!
    # 100% consistent!

    converged = False
    err = np.inf
    mu = 0.0
    dn_layer = np.zeros(n, dtype=np.float64)
    val_top = -np.inf
    cond_bot = np.inf
    n_occ_bands = []

    def fermi(x):
        xc = np.clip(x / kbt, -200.0, 200.0)
        return 1.0 / (1.0 + np.exp(xc))

    # Note: for total carrier density n_e, we only want the excess charge in the doped
    # bands plus any valence polarization; for single-flavor QM, keep the other 3 flavors
    # fixed at charge neutrality (or fully empty/neutral) — wait: in real QM experiments,
    # the other 3 flavors remain at charge neutrality (filled valence bands, empty conduction bands)
    # so they STILL contribute valence-band dielectric screening to D!
    # We approximate the valence-band screening of the OTHER 3 flavors as folded into eps_r
    # (or optionally pass include_other_flavors_val=True). Wait: let's be explicit and exact:
    # single_flavor=True puts ALL excess n_e in 1 flavor, and computes induced layer polarization
    # from that 1 flavor (using eps_r = 5 for background + other-flavor screening).
    # For realistic Hartree screening comparison we should also check eps_r = 4, 6, 8 and
    # bare linear u_l!

    for it in range(max_iter):
        H = build_hamiltonian_batch(n, kx_v, ky_v, u, tau=tau, params=params)
        evals, evecs = np.linalg.eigh(H)  # (nk_c, 2n), (nk_c, 2n, 2n)
        # Find mu so total excess density == n_e
        e_min = float(np.min(evals[:, n - 1])) - 0.1
        e_max = float(np.max(evals[:, n])) + 0.1
        # Use bracket strictly covering target density
        lo, hi = float(np.min(evals)) - 0.05, float(np.max(evals)) + 0.05
        # Fast bracket around valence/conduction edge
        lo = float(np.min(evals[:, n - 1])) - 0.05
        hi = float(np.max(evals[:, min(n + 2, 2 * n - 1)])) + 0.05
        n_neutral_k = n * len(kx_v) * weight
        for _ in range(55):
            mid = 0.5 * (lo + hi)
            occ = np.sum(fermi(evals - mid)) * weight - n_neutral_k
            if occ < n_e:
                lo = mid
            else:
                hi = mid
        mu = 0.5 * (lo + hi)
        f_occ = fermi(evals - mu)  # (nk_c, 2n)
        psi2 = np.abs(evecs) ** 2   # (nk_c, 2n, 2n)
        # Sum over sublattices A,B per layer and over bands
        n_layer = np.einsum("km,klm->l", f_occ, psi2[:, 0::2, :] + psi2[:, 1::2, :]) * weight
        dn_layer = n_layer - layer_ref
        # Enforce exact sum(dn_layer) = n_e (remove tiny k-cutoff neutral offset)
        dn_layer -= (np.sum(dn_layer) - n_e) / n

        # Compute new u_new via exact 1D Gauss law
        cum_dn = np.cumsum(dn_layer[:-1]) - 0.5 * n_e
        F_gap = d_ext_v_per_nm + e_over_eps0 * cum_dn
        u_new = np.zeros(n, dtype=np.float64)
        u_new[1:] = -pref_ext * np.cumsum(F_gap)
        u_new -= np.mean(u_new)

        err = float(np.max(np.abs(u_new - u)))
        if err < tol_ev:
            u = u_new
            converged = True
            val_top = float(np.max(evals[:, n - 1]))
            cond_bot = float(np.min(evals[:, n]))
            break
        u = (1.0 - mix) * u + mix * u_new
        if it == max_iter - 1:
            val_top = float(np.max(evals[:, n - 1]))
            cond_bot = float(np.min(evals[:, n]))

    # Check if mu crosses valence band (semimetal) or 2nd conduction band
    semimetal = bool(mu < val_top + 1e-4) or bool(val_top > cond_bot - 1e-4)
    c2_occupied = bool(n + 1 < 2 * n and mu > float(np.min(evals[:, n + 1])) - 1e-4)
    u_diff_avg = float((u[0] - u[-1]) / max(n - 1, 1))
    return {
        "u": u,
        "dn_layer": dn_layer,
        "mu": mu,
        "err": err,
        "converged": converged,
        "iters": it + 1,
        "val_top": val_top,
        "cond_bot": cond_bot,
        "gap_ev": cond_bot - val_top,
        "semimetal": semimetal,
        "c2_occupied": c2_occupied,
        "vz_eff_mev": u_diff_avg * 1e3,
        "u_outer_mev": float((u[0] - u[-1]) * 1e3),
    }


def find_fermi_contours_polar(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    n_theta: int = 180,
    r_max: float = 0.72,
    n_r: int = 240,
    tau: int = 1,
    params: SWMcParams = SWMcParams(),
    band_idx: int | None = None,
) -> dict:
    """Find all Fermi-surface crossings along n_theta rays from K (in nm^-1).

    Classifies FS topology:
      - 'empty': 0 crossings on all rays
      - 'single': 1 crossing on every ray (includes convex S and flower F)
      - 'annular': 2 crossings on every ray (outer + inner hole pocket)
      - 'pockets_or_vhs': mixed crossing counts across rays (e.g., 3 pockets, P4, VHS)
    Returns refined crossing radii (via bisection to 1e-11 nm^-1) for single/annular contours,
    plus full polar ray energies for diagnostics.
    """
    if band_idx is None:
        band_idx = n
    thetas = np.linspace(0.0, 2.0 * np.pi, n_theta, endpoint=False)
    rs = np.linspace(0.0, r_max, n_r)
    TH, RR = np.meshgrid(thetas, rs, indexing="ij")
    KX = RR * np.cos(TH)
    KY = RR * np.sin(TH)

    H = build_hamiltonian_batch(n, KX, KY, u_layers, tau=tau, params=params)
    evals = np.linalg.eigvalsh(H)[..., band_idx]  # (n_theta, n_r)
    diff = evals - mu

    counts = np.zeros(n_theta, dtype=int)
    crossings_brackets = []
    for i in range(n_theta):
        s = diff[i]
        idx = np.where((s[:-1] <= 0.0) & (s[1:] > 0.0) | (s[:-1] > 0.0) & (s[1:] <= 0.0))[0]
        # Ignore exact double-count at zero
        filtered = []
        for j in idx:
            if not filtered or j > filtered[-1] + 1 or (s[j] != 0.0):
                filtered.append(j)
        counts[i] = len(filtered)
        crossings_brackets.append(filtered)

    if np.all(counts == 0):
        topo = "empty"
    elif np.all(counts == 1):
        topo = "single"
    elif np.all(counts == 2):
        topo = "annular"
    else:
        topo = "pockets_or_vhs"

    # Refine crossings with vectorized bisection for uniform count (1 or 2)
    contours = []
    if topo in ("single", "annular"):
        nc = 1 if topo == "single" else 2
        for c in range(nc):
            # Take outermost first (c=0 is outer, c=1 is inner for annular)
            r_lo = np.array([rs[crossings_brackets[i][-(c + 1)]] for i in range(n_theta)])
            r_hi = np.array([rs[crossings_brackets[i][-(c + 1)] + 1] for i in range(n_theta)])
            ct, st = np.cos(thetas), np.sin(thetas)
            H_lo = build_hamiltonian_batch(n, r_lo * ct, r_lo * st, u_layers, tau=tau, params=params)
            f_lo = np.linalg.eigvalsh(H_lo)[..., band_idx] - mu
            for _ in range(36):
                r_mid = 0.5 * (r_lo + r_hi)
                H_mid = build_hamiltonian_batch(n, r_mid * ct, r_mid * st, u_layers, tau=tau, params=params)
                f_mid = np.linalg.eigvalsh(H_mid)[..., band_idx] - mu
                same = (f_mid * f_lo) > 0.0
                r_lo = np.where(same, r_mid, r_lo)
                f_lo = np.where(same, f_mid, f_lo)
                r_hi = np.where(same, r_hi, r_mid)
            kF = 0.5 * (r_lo + r_hi)
            kx_c, ky_c = kF * ct, kF * st
            geom = eig_and_geometry(n, kx_c, ky_c, u_layers, band_idx=band_idx, tau=tau, params=params)
            # Compute tangent & arc-length element ds and Fermi speed v_F
            v_norm = np.sqrt(geom["vx"] ** 2 + geom["vy"] ** 2)
            # Exact polar arc-length ds = sqrt(kF^2 + (dkF/dtheta)^2) dtheta
            dtheta = 2.0 * np.pi / n_theta
            dkdth = (np.roll(kF, -1) - np.roll(kF, 1)) / (2.0 * dtheta)
            ds = np.sqrt(kF * kF + dkdth * dkdth) * dtheta
            # Check enclosed area via (1/2) sum kF^2 dtheta
            area = 0.5 * np.sum(kF * kF) * dtheta
            dos_weight = ds / (4.0 * np.pi * np.pi * np.maximum(v_norm, 1e-12))  # eV^-1 nm^-2
            contours.append({
                "theta": thetas,
                "kF": kF,
                "kx": kx_c,
                "ky": ky_c,
                "ds": ds,
                "vF": v_norm,
                "dos_weight": dos_weight,
                "dos_eV_nm2": float(np.sum(dos_weight)),
                "area_nm2": float(area),
                "geom": geom,
            })

    return {
        "topo": topo,
        "counts": counts,
        "contours": contours,
        "thetas": thetas,
    }


def smooth_periodic_gauge(u: np.ndarray) -> tuple[np.ndarray, float]:
    """Parallel-transport eigenstates along a closed 1D contour u[0..N-1], returning smooth
    periodic gauge and total Berry phase mod 2pi.
    """
    N = u.shape[0]
    u_s = np.empty_like(u)
    u_s[0] = u[0] / np.linalg.norm(u[0])
    for i in range(1, N):
        ov = np.vdot(u_s[i - 1], u[i])
        phase = ov / abs(ov) if abs(ov) > 1e-14 else 1.0
        u_s[i] = u[i] / phase
        u_s[i] /= np.linalg.norm(u_s[i])
    # Closing overlap <u_s[N-1] | u_s[0]> = exp(i * phi_B)
    ov_close = np.vdot(u_s[-1], u_s[0])
    phi_B = float(np.angle(ov_close))
    # Spread closing phase uniformly to make u_s periodic
    # After multiplying u_s[j] by exp(i * j * phi_B / N):
    # <u_new[N-1] | u_new[0]> = exp(-i*(N-1)*phi_B/N) * exp(i*phi_B) = exp(i*phi_B/N) (smooth!)
    for j in range(N):
        u_s[j] *= np.exp(1j * (j * phi_B / N))
    return u_s, phi_B


def find_mu_for_density_fast(
    n: int,
    u_layers: np.ndarray,
    n_e_1e12: float,
    tau: int = 1,
    params: SWMcParams = SWMcParams(),
    k_max: float = 0.72,
    nk: int = 121,
    band_idx: int | None = None,
) -> dict:
    """Fast T=0 chemical potential mu for single-flavor electron doping above band bottom."""
    if band_idx is None:
        band_idx = n
    n_e = n_e_1e12 * NE_UNIT
    ks = np.linspace(-k_max, k_max, nk)
    dk = ks[1] - ks[0]
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    mask = (KX * KX + KY * KY) <= k_max * k_max
    H = build_hamiltonian_batch(n, KX[mask], KY[mask], u_layers, tau=tau, params=params)
    evals = np.linalg.eigvalsh(H)
    ec = np.sort(evals[:, band_idx])
    weight = (dk * dk) / (4.0 * np.pi * np.pi)
    idx_f = int(round(n_e / weight))
    idx_f = max(1, min(idx_f, len(ec) - 2))
    mu = float(0.5 * (ec[idx_f - 1] + ec[idx_f]))
    # Also check valence overlap and 2nd conduction band
    val_top = float(np.max(evals[:, n - 1]))
    cond_bot = float(ec[0])
    c2_bot = float(np.min(evals[:, n + 1])) if n + 1 < 2 * n else np.inf
    # Quick DOS estimate via histogram around mu
    win = max(5e-4, 0.002 * (ec[-1] - ec[0]))
    dos_hist = float(np.sum(np.abs(ec - mu) < win) * weight / (2.0 * win))
    return {
        "mu": mu,
        "cond_bot": cond_bot,
        "val_top": val_top,
        "c2_bot": c2_bot,
        "E_F_mev": (mu - cond_bot) * 1e3,
        "gap_mev": (cond_bot - val_top) * 1e3,
        "semimetal": bool(mu < val_top or val_top > cond_bot),
        "c2_occupied": bool(mu > c2_bot),
        "dos_hist": dos_hist,
    }


def extract_c3_multi_contour_fs(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    k_max: float = 0.72,
    nk: int = 161,
    tau: int = 1,
    params: SWMcParams = SWMcParams(),
    band_idx: int | None = None,
) -> dict:
    """Fallback / general FS extractor using marching squares (skimage or matplotlib)
    for ANY topology (single, annular, 3-pocket, P4, VHS) with exact C3-preserving weights.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if band_idx is None:
        band_idx = n
    ks = np.linspace(-k_max, k_max, nk)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    H = build_hamiltonian_batch(n, KX, KY, u_layers, tau=tau, params=params)
    E = np.linalg.eigvalsh(H)[..., band_idx] - mu

    fig, ax = plt.subplots()
    cs = ax.contour(KX, KY, E, levels=[0.0])
    plt.close(fig)
    segs = [s for s in cs.allsegs[0] if len(s) >= 8]
    # Note: for general pockets, return raw contour segments and geometry at midpoints
    total_dos = 0.0
    parts = []
    for seg in segs:
        # Remove closing duplicate point if present
        if np.linalg.norm(seg[0] - seg[-1]) < 1e-10:
            seg = seg[:-1]
        p_next = np.roll(seg, -1, axis=0)
        mid = 0.5 * (seg + p_next)
        ds = np.linalg.norm(p_next - seg, axis=1)
        geom = eig_and_geometry(n, mid[:, 0], mid[:, 1], u_layers, band_idx=band_idx, tau=tau, params=params)
        vF = np.sqrt(geom["vx"] ** 2 + geom["vy"] ** 2)
        dw = ds / (4.0 * np.pi * np.pi * np.maximum(vF, 1e-12))
        total_dos += float(np.sum(dw))
        parts.append({"kx": mid[:, 0], "ky": mid[:, 1], "ds": ds, "vF": vF, "dw": dw, "geom": geom})
    return {"n_loops": len(parts), "dos_eV_nm2": total_dos, "loops": parts}

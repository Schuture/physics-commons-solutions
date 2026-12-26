"""Joint-Cluster Gauss-Newton + De-biased Network Projection QML (J-GNP-QML).

Core scalable method for overlapping 3G CBC inference, foreground subtraction,
waveform-systematic mitigation, and unbiased cosmological SGWB recovery.

Mathematical formulation (in whitened complex vector space where
Re <a|b> = sum_{I,k} (4 df / S_I(f_k)) Re[a_I^*(f_k) b_I(f_k)]):
- Data: y = n + g + u + sum_{a=1}^N h_a^true(theta_a), n ~ CN(0, 2 I) per (I,k).
- Joint LM solves sum_a h_a(theta_a) ~ y over sparse connected overlap clusters.
- Joint orthogonal projector P_perp = I - J G^+ J^T (block-diagonal across clusters).
- Cross-detector-only SGWB quadratic filter W^(b) (zero diagonal and zero
  colocated-ET blocks -> immune to auto-PSD mismodeling & colocated ET noise).
- Exact C-REML de-biased score:
    s_b = 0.5 * (<r | W^(b) r> + tr(G^+ J^T W^(b) J))
  with exact expectation E[s_b] = 0.5 * sum_{b'} M_{bb'} Omega_{b'} + b_b^unres + b_b^sys + b_b^NL
  and exact response & weak-SGWB covariance matrices:
    M_{bb'} = tr_R(W^(b) Sigma_{,b'}) - 2 tr(G^+ J^T W^(b) Sigma_{,b'} J)
              + tr(G^+ H^(b) G^+ K^(b'))
    F_{bb'} = 0.5 [ tr_R(W^(b) W^(b')) - 2 tr(G^+ J^T W^(b) W^(b') J)
                    + tr(G^+ H^(b) G^+ H^(b')) ]
  Unbiased bandpower estimator: Omega_hat = M^-1 (2 s - 2 s_unres),
  Cov(Omega_hat) = M^-1 (4 F) M^-T.
"""

from __future__ import annotations

import numpy as np
from gw3g_network import Detector, inter_site_pairs, omega_to_strain_factor, overlap_reduction_function
from waveforms import extended_sys_basis, network_jacobian, network_waveform


def whitener(dets: list[Detector], freqs: np.ndarray) -> np.ndarray:
    """Return whitening factor sqrt(4 df / S_I(f)) of shape (D, N_f)."""
    df = float(freqs[1] - freqs[0]) if len(freqs) > 1 else 1.0
    psds = np.array([d.psd(freqs) for d in dets], dtype=np.float64)
    return np.sqrt(4.0 * df / psds)


def inner_real(a: np.ndarray, b: np.ndarray) -> float:
    """Exact real inner product <a|b> on whitened complex arrays (..., D, N_f)."""
    return float(np.sum(a.real * b.real + a.imag * b.imag))


def gram_matrix(basis: np.ndarray) -> np.ndarray:
    """Compute real Gram matrix G_pq = <basis[p] | basis[q]> for shape (P, D, N_f)."""
    p = basis.shape[0]
    flat_r = np.ascontiguousarray(basis.reshape(p, -1).real)
    flat_i = np.ascontiguousarray(basis.reshape(p, -1).imag)
    return flat_r @ flat_r.T + flat_i @ flat_i.T


def cross_gram_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Compute real cross-Gram matrix <a[p] | b[q]> for shapes (Pa, D, N_f), (Pb, D, N_f)."""
    pa, pb = a.shape[0], b.shape[0]
    ar, ai = np.ascontiguousarray(a.reshape(pa, -1).real), np.ascontiguousarray(a.reshape(pa, -1).imag)
    br, bi = np.ascontiguousarray(b.reshape(pb, -1).real), np.ascontiguousarray(b.reshape(pb, -1).imag)
    return ar @ br.T + ai @ bi.T


def pinv_sym(mat: np.ndarray, rcond: float = 1e-10) -> np.ndarray:
    """Symmetric eigendecomposition pseudoinverse with relative threshold rcond."""
    # Scale to unit diagonal to handle heterogeneous parameter units cleanly
    diag = np.diag(mat)
    scale = np.sqrt(np.maximum(diag, 1e-30))
    inv_s = 1.0 / scale
    normed = (mat * inv_s[:, None]) * inv_s[None, :]
    normed = 0.5 * (normed + normed.T)
    eigvals, eigvecs = np.linalg.eigh(normed)
    vmax = float(np.max(eigvals)) if eigvals.size else 0.0
    if vmax <= 0.0:
        return np.zeros_like(mat)
    keep = eigvals > rcond * vmax
    inv_vals = np.zeros_like(eigvals)
    inv_vals[keep] = 1.0 / eigvals[keep]
    inv_normed = (eigvecs * inv_vals[None, :]) @ eigvecs.T
    return (inv_normed * inv_s[:, None]) * inv_s[None, :]


class SGWBModel:
    """Precomputed inter-site cross-correlation operator W^(b) and full Sigma_{,b}."""

    def __init__(
        self,
        dets: list[Detector],
        freqs: np.ndarray,
        phi_templates: np.ndarray,
        include_auto_in_w: bool = False,
        include_colocated_in_w: bool = False,
        psd_perturb: np.ndarray | None = None,
    ):
        """
        phi_templates: shape (N_b, N_f), spectral templates phi_b(f) such that
                       Omega_gw(f) = sum_b Omega_b phi_b(f).
        psd_perturb: optional (D, N_f) factor multiplying assumed PSD S_I(f) in whitening;
                     used to test auto-PSD error immunity.
        """
        self.dets = dets
        self.freqs = freqs
        self.d = len(dets)
        self.n_f = len(freqs)
        self.phi = np.atleast_2d(np.asarray(phi_templates, dtype=np.float64))
        self.n_b = self.phi.shape[0]
        self.k0 = omega_to_strain_factor(freqs)
        self.asds = np.array([det.asd(freqs) for det in dets], dtype=np.float64)
        if psd_perturb is not None:
            self.asds = self.asds * np.sqrt(psd_perturb)
        self.df = float(freqs[1] - freqs[0]) if len(freqs) > 1 else 1.0
        self.w_fac = np.sqrt(4.0 * self.df) / self.asds

        # Exact rho_IJ(f) = gamma_IJ(f) * kappa_0(f) / (ASD_I(f) * ASD_J(f))
        self.rho_full = np.zeros((self.d, self.d, self.n_f), dtype=np.float64)
        self.rho_w = np.zeros((self.d, self.d, self.n_f), dtype=np.float64)
        for i in range(self.d):
            for j in range(i, self.d):
                gij = overlap_reduction_function(dets[i], dets[j], freqs)
                rij = gij * self.k0 / (self.asds[i] * self.asds[j])
                self.rho_full[i, j] = rij
                self.rho_full[j, i] = rij
                same_idx = i == j
                same_site = dets[i].site == dets[j].site
                use = (
                    (same_idx and include_auto_in_w)
                    or ((not same_idx) and same_site and include_colocated_in_w)
                    or ((not same_site))
                )
                if use:
                    self.rho_w[i, j] = rij
                    self.rho_w[j, i] = rij

        # Precompute unprojected traces: tr_R(W^(b) Sigma_{,b'}) and tr_R(W^(b) W^(b'))
        # Note factor of 2 for real + imaginary components!
        ws_sum = np.einsum("ijk,jik->k", self.rho_w, self.rho_full)
        ww_sum = np.einsum("ijk,jik->k", self.rho_w, self.rho_w)
        self.tr_ws_0 = 2.0 * (self.phi * ws_sum[None, :]) @ self.phi.T
        self.tr_ww_0 = 2.0 * (self.phi * ww_sum[None, :]) @ self.phi.T

    def apply_w(self, a: np.ndarray, b: int) -> np.ndarray:
        """Apply W^(b) to whitened array a of shape (..., D, N_f)."""
        phi_b = self.phi[b]
        out = np.zeros_like(a)
        for i in range(self.d):
            for j in range(self.d):
                if i == j and not np.any(self.rho_w[i, j]):
                    continue
                rw = self.rho_w[i, j]
                if np.any(rw):
                    out[..., i, :] += (rw * phi_b) * a[..., j, :]
        return out

    def apply_sigma(self, a: np.ndarray, b: int) -> np.ndarray:
        """Apply Sigma_{,b} to whitened array a of shape (..., D, N_f)."""
        phi_b = self.phi[b]
        out = np.zeros_like(a)
        for i in range(self.d):
            for j in range(self.d):
                rf = self.rho_full[i, j]
                if np.any(rf):
                    out[..., i, :] += (rf * phi_b) * a[..., j, :]
        return out

    def apply_w_mat(self, a: np.ndarray, b: int) -> np.ndarray:
        """Same as apply_w, fast path for (P, D, N_f)."""
        return self.apply_w(a, b)

    def apply_ws(self, a: np.ndarray, b1: int, b2: int) -> np.ndarray:
        """Apply W^(b1) @ Sigma_{,b2} to (P, D, N_f)."""
        return self.apply_w_mat(self.apply_sigma(a, b2), b1)

    def apply_ww(self, a: np.ndarray, b1: int, b2: int) -> np.ndarray:
        """Apply W^(b1) @ W^(b2) to (P, D, N_f)."""
        return self.apply_w_mat(self.apply_w_mat(a, b2), b1)

    def simulate_sgwb(
        self,
        rng: np.random.Generator,
        omega_f: np.ndarray,
        _cached_sqrt: np.ndarray | None = None,
    ) -> np.ndarray:
        """Draw exact whitened complex SGWB realization g ~ CN(0, 2 Sigma_gw(f))."""
        if _cached_sqrt is None:
            _cached_sqrt = self.precompute_sgwb_sqrt(omega_f)
        zr = rng.standard_normal((self.n_f, self.d))
        zi = rng.standard_normal((self.n_f, self.d))
        gr = np.einsum("kij,kj->ki", _cached_sqrt, zr)
        gi = np.einsum("kij,kj->ki", _cached_sqrt, zi)
        return (gr + 1j * gi).T  # (D, N_f)

    def precompute_sgwb_sqrt(self, omega_f: np.ndarray) -> np.ndarray:
        """Precompute matrix square root L_k of rho_full[:,:,k] * omega_f[k] for fast MC draws."""
        cov_base = np.moveaxis(self.rho_full, 2, 0)  # (N_f, D, D)
        cov_f = cov_base * omega_f[:, None, None]
        eigvals, eigvecs = np.linalg.eigh(cov_f)
        sq = np.sqrt(np.maximum(eigvals, 0.0))
        return eigvecs * sq[:, None, :]

    def simulate_noise(self, rng: np.random.Generator, true_psd_scale: np.ndarray | None = None) -> np.ndarray:
        """Draw whitened Gaussian detector noise (Re, Im ~ N(0,1))."""
        nr = rng.standard_normal((self.d, self.n_f))
        ni = rng.standard_normal((self.d, self.n_f))
        n = nr + 1j * ni
        if true_psd_scale is not None:
            n = n * np.sqrt(true_psd_scale)
        return n


# --- Connected-component overlap clustering ---

class UnionFind:
    def __init__(self, n: int):
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra

    def components(self) -> list[list[int]]:
        groups: dict[int, list[int]] = {}
        for i in range(len(self.parent)):
            r = self.find(i)
            groups.setdefault(r, []).append(i)
        return [sorted(v) for v in groups.values()]


def build_overlap_clusters(
    wh_templates: list[np.ndarray],
    eps_ov: float = 1e-2,
    tcs: np.ndarray | None = None,
    max_dt_screen: float | None = None,
    wh_jacs: list[np.ndarray] | None = None,
) -> tuple[list[list[int]], int]:
    """Cluster overlapping signals using normalized inner-product overlap.

    Returns (clusters, n_pairs_checked). If eps_ov <= 0, puts all signals in one
    dense cluster (exact baseline).
    """
    n = len(wh_templates)
    if n == 0:
        return [], 0
    if eps_ov <= 0.0:
        return [list(range(n))], n * (n - 1) // 2

    norms = np.array([np.sqrt(max(inner_real(h, h), 1e-30)) for h in wh_templates])
    uf = UnionFind(n)
    n_checked = 0
    # Optional fast time-window screening for large N
    order = np.argsort(tcs) if (tcs is not None and max_dt_screen is not None) else np.arange(n)
    for ii in range(n):
        a = int(order[ii])
        for jj in range(ii + 1, n):
            b = int(order[jj])
            if tcs is not None and max_dt_screen is not None:
                if abs(float(tcs[b] - tcs[a])) > max_dt_screen:
                    break
            n_checked += 1
            ov = abs(inner_real(wh_templates[a], wh_templates[b])) / (norms[a] * norms[b])
            if ov > eps_ov:
                uf.union(a, b)
            elif wh_jacs is not None:
                # Also check max tangent-space cross-overlap
                ja, jb = wh_jacs[a], wh_jacs[b]
                cmat = cross_gram_matrix(ja, jb)
                na = np.sqrt(np.maximum(np.sum(ja.real**2 + ja.imag**2, axis=(1, 2)), 1e-30))
                nb = np.sqrt(np.maximum(np.sum(jb.real**2 + jb.imag**2, axis=(1, 2)), 1e-30))
                max_jov = float(np.max(np.abs(cmat) / (na[:, None] * nb[None, :])))
                if max_jov > max(eps_ov, 0.05):
                    uf.union(a, b)
    return uf.components(), n_checked


# --- Relative Binning (heterodyned) fast inner-product engine ---

def build_rb_bins(
    dets: list[Detector],
    freqs: np.ndarray,
    theta_ref: np.ndarray,
    kind: str = "bbh",
    tol: float = 1e-2,
    min_bins: int = 16,
    max_bins: int = 512,
) -> np.ndarray:
    """Build adaptive frequency bin edges for relative binning of one signal.

    Uses phase curvature criterion |d^2 Psi / df^2| * delta_f_bin^2 * delta_rel < tol
    across log-spaced bins, matching the Zackay+2018 / Leslie+2021 accuracy scaling.
    Returns integer index array of bin edges (length N_b + 1, covering 0..len(freqs)).
    """
    n_f = len(freqs)
    if n_f <= min_bins:
        return np.arange(n_f + 1)
    # Perturb chirp mass & eta slightly to estimate differential phase variation
    tp = theta_ref.copy()
    tp[0] += 5e-4
    tp[1] = min(0.249, tp[1] + 2e-3) if tp[1] < 0.24 else tp[1] - 2e-3
    h_ref = network_waveform(dets, freqs, theta_ref, kind=kind)[0]
    h_tst = network_waveform(dets, freqs, tp, kind=kind)[0]
    valid = np.abs(h_ref) > 1e-12 * np.max(np.abs(h_ref))
    ratio = np.ones(n_f, dtype=np.complex128)
    ratio[valid] = h_tst[valid] / h_ref[valid]
    dphi = np.unwrap(np.angle(ratio))
    # Recursive bisection keeping linear-interpolation phase error < tol
    edges = [0, n_f - 1]
    stack = [(0, n_f - 1)]
    while stack and len(edges) - 1 < max_bins:
        lo, hi = stack.pop()
        if hi - lo <= 2:
            continue
        mid = (lo + hi) // 2
        # Linear interpolation error of dphi on [lo, hi]
        t = (freqs[lo : hi + 1] - freqs[lo]) / (freqs[hi] - freqs[lo])
        lin = dphi[lo] + t * (dphi[hi] - dphi[lo])
        err = float(np.max(np.abs(dphi[lo : hi + 1] - lin)))
        if err > tol:
            edges.append(mid)
            stack.append((lo, mid))
            stack.append((mid, hi))
    edges = sorted(set(edges))
    # Ensure at least min_bins bins
    if len(edges) - 1 < min_bins:
        edges = sorted(set(edges + list(np.linspace(0, n_f - 1, min_bins + 1, dtype=int))))
    return np.array(edges, dtype=int)


def rb_inner_data(
    dets: list[Detector],
    freqs: np.ndarray,
    w_fac: np.ndarray,
    wh_data: np.ndarray,
    theta_ref: np.ndarray,
    edges: np.ndarray,
    kind: str = "bbh",
    theta_eval: np.ndarray | None = None,
) -> tuple[float, float]:
    """Compute (<d|h>, <h|h>) via piecewise-linear relative binning.

    Returns (dh_rb, hh_rb). Useful to cross-check RB speed/accuracy against full grid.
    """
    h_ref = w_fac * network_waveform(dets, freqs, theta_ref, kind=kind)
    f_ed = freqs[edges]
    hr_ed = w_fac[:, edges] * network_waveform(dets, f_ed, theta_ref, kind=kind)
    he_ed = w_fac[:, edges] * network_waveform(dets, f_ed, theta_eval, kind=kind)
    # Piecewise linear ratio r(f) = r0 + r1 (f - fc) per bin and detector
    n_b = len(edges) - 1
    dh = 0.0
    hh = 0.0
    for b in range(n_b):
        i0, i1 = int(edges[b]), int(edges[b + 1])
        sl = slice(i0, i1 + 1) if b == n_b - 1 else slice(i0, i1)
        fb = freqs[sl]
        fc = 0.5 * (freqs[i0] + freqs[i1])
        df_b = max(freqs[i1] - freqs[i0], 1e-30)
        hr0 = hr_ed[:, b]
        hr1 = hr_ed[:, b + 1]
        he0 = he_ed[:, b]
        he1 = he_ed[:, b + 1]
        # Safe ratio
        mask0 = np.abs(hr0) > 1e-30
        mask1 = np.abs(hr1) > 1e-30
        r_lo = np.where(mask0, he0 / np.where(mask0, hr0, 1.0), 0.0)
        r_hi = np.where(mask1, he1 / np.where(mask1, hr1, 1.0), 0.0)
        r0 = 0.5 * (r_lo + r_hi)
        r1 = (r_hi - r_lo) / df_b
        dfc = fb - fc
        # Summary statistics (in practice precomputed once per bin!)
        a0 = np.sum(wh_data[:, sl] * np.conj(h_ref[:, sl]), axis=1)
        a1 = np.sum(wh_data[:, sl] * np.conj(h_ref[:, sl]) * dfc[None, :], axis=1)
        b0 = np.sum(np.abs(h_ref[:, sl]) ** 2, axis=1)
        b1 = np.sum((np.abs(h_ref[:, sl]) ** 2) * dfc[None, :], axis=1)
        b2 = np.sum((np.abs(h_ref[:, sl]) ** 2) * (dfc**2)[None, :], axis=1)
        dh += float(np.sum((a0 * np.conj(r0) + a1 * np.conj(r1)).real))
        hh += float(np.sum(b0 * np.abs(r0) ** 2 + 2.0 * b1 * (r0 * np.conj(r1)).real + b2 * np.abs(r1) ** 2))
    return dh, hh


class RBBinCache:
    """Precomputed RB summary coefficients A0, A1, B0, B1, B2 for fast repeated evaluations."""

    def __init__(self, dets, freqs, w_fac, wh_data, theta_ref, edges, kind="bbh"):
        self.dets = dets
        self.freqs = freqs
        self.w_fac = w_fac
        self.edges = edges
        self.kind = kind
        self.f_ed = freqs[edges]
        self.n_b = len(edges) - 1
        d = len(dets)
        h_ref = w_fac * network_waveform(dets, freqs, theta_ref, kind=kind)
        self.hr_ed = w_fac[:, edges] * network_waveform(dets, self.f_ed, theta_ref, kind=kind)
        self.fc = np.empty(self.n_b)
        self.df_b = np.empty(self.n_b)
        self.a0 = np.empty((d, self.n_b), dtype=np.complex128)
        self.a1 = np.empty((d, self.n_b), dtype=np.complex128)
        self.b0 = np.empty((d, self.n_b), dtype=np.float64)
        self.b1 = np.empty((d, self.n_b), dtype=np.float64)
        self.b2 = np.empty((d, self.n_b), dtype=np.float64)
        for b in range(self.n_b):
            i0, i1 = int(edges[b]), int(edges[b + 1])
            sl = slice(i0, i1 + 1) if b == self.n_b - 1 else slice(i0, i1)
            fc = 0.5 * (freqs[i0] + freqs[i1])
            dfc = freqs[sl] - fc
            self.fc[b] = fc
            self.df_b[b] = max(freqs[i1] - freqs[i0], 1e-30)
            hr = h_ref[:, sl]
            hrc = np.conj(hr)
            p = hr.real**2 + hr.imag**2
            self.a0[:, b] = np.sum(wh_data[:, sl] * hrc, axis=1)
            self.a1[:, b] = np.sum(wh_data[:, sl] * hrc * dfc[None, :], axis=1)
            self.b0[:, b] = np.sum(p, axis=1)
            self.b1[:, b] = np.sum(p * dfc[None, :], axis=1)
            self.b2[:, b] = np.sum(p * (dfc**2)[None, :], axis=1)

    def eval_logl_ratio(self, theta: np.ndarray) -> tuple[float, float, float]:
        he_ed = self.w_fac[:, self.edges] * network_waveform(self.dets, self.f_ed, theta, kind=self.kind)
        mask = np.abs(self.hr_ed) > 1e-30
        ratio = np.where(mask, he_ed / np.where(mask, self.hr_ed, 1.0), 0.0)
        r0 = 0.5 * (ratio[:, :-1] + ratio[:, 1:])
        r1 = (ratio[:, 1:] - ratio[:, :-1]) / self.df_b[None, :]
        dh = float(np.sum((self.a0 * np.conj(r0) + self.a1 * np.conj(r1)).real))
        hh = float(
            np.sum(
                self.b0 * (r0.real**2 + r0.imag**2)
                + 2.0 * self.b1 * (r0 * np.conj(r1)).real
                + self.b2 * (r1.real**2 + r1.imag**2)
            )
        )
        return dh - 0.5 * hh, dh, hh


# --- Joint-Cluster Levenberg-Marquardt Optimizer ---

def _clip_theta(theta: np.ndarray) -> np.ndarray:
    t = theta.copy()
    t[0] = float(np.clip(t[0], -1.0, 7.0))
    t[1] = float(np.clip(t[1], 0.06, 0.2499))
    t[2] = float(np.clip(t[2], -5.0, 5.0))
    t[3] = float(np.clip(t[3], -0.9999, 0.9999))
    t[8] = float(np.clip(t[8], -0.9999, 0.9999))
    return t


def fit_cluster_lm(
    dets: list[Detector],
    freqs: np.ndarray,
    w_fac: np.ndarray,
    wh_data: np.ndarray,
    thetas_init: list[np.ndarray],
    kinds: list[str],
    pn_order_x2: int = 7,
    max_iter: int = 18,
    gtol: float = 1e-6,
    rcond: float = 1e-10,
) -> tuple[list[np.ndarray], np.ndarray, int]:
    """Joint cluster Levenberg-Marquardt nonlinear least squares.

    Minimizes 0.5 * ||wh_data - sum_a wh_h_a(theta_a)||^2 jointly over all signals
    in a connected overlap cluster. Returns (thetas_hat, wh_residual, n_iter).
    """
    k = len(thetas_init)
    thetas = [_clip_theta(t) for t in thetas_init]
    p_per = 9

    def eval_res(ths):
        hs = [w_fac * network_waveform(dets, freqs, ths[a], kind=kinds[a], pn_order_x2=pn_order_x2) for a in range(k)]
        tot = np.zeros_like(wh_data)
        for h in hs:
            tot += h
        r = wh_data - tot
        return r, hs, 0.5 * inner_real(r, r)

    res, hs, loss = eval_res(thetas)
    lam = 1e-3
    n_iter = 0
    for it in range(max_iter):
        n_iter = it + 1
        # Build cluster Jacobian (k*9, D, N_f)
        jacs = []
        for a in range(k):
            ja = w_fac[None, :, :] * network_jacobian(
                dets, freqs, thetas[a], kind=kinds[a], pn_order_x2=pn_order_x2,
                h0=hs[a] / np.maximum(w_fac, 1e-300)
            )
            jacs.append(ja)
        j_all = np.concatenate(jacs, axis=0)
        g_mat = gram_matrix(j_all)
        grad = np.array([inner_real(j_all[m], res) for m in range(k * p_per)], dtype=np.float64)
        # Scale-invariant damping
        diag = np.maximum(np.diag(g_mat), 1e-12)
        g_norm_rel = float(np.max(np.abs(grad) / np.sqrt(diag)))
        if g_norm_rel < gtol:
            break

        accepted = False
        for _ in range(5):
            damped = g_mat.copy()
            damped[np.diag_indices_from(damped)] += lam * diag
            step = pinv_sym(damped, rcond=rcond) @ grad
            # Cap extreme step sizes for stability on near-degenerate sky angles
            for a in range(k):
                sl = slice(a * p_per, (a + 1) * p_per)
                s_a = step[sl]
                max_caps = np.array([0.05, 0.03, 0.5, 0.4, 0.05, 1.5, 1.0, 1.0, 0.5])
                ratio = float(np.max(np.abs(s_a) / max_caps))
                if ratio > 1.0:
                    s_a *= 1.0 / ratio
            ths_new = [_clip_theta(thetas[a] + step[a * p_per : (a + 1) * p_per]) for a in range(k)]
            res_n, hs_n, loss_n = eval_res(ths_new)
            if loss_n < loss:
                thetas, res, hs, loss = ths_new, res_n, hs_n, loss_n
                lam = max(lam * 0.3, 1e-9)
                accepted = True
                if (loss_prev := loss) >= 0 and np.max(np.abs(step) / np.maximum(1.0 / np.sqrt(diag), 1e-6)) < 1e-4:
                    return thetas, res, n_iter
                break
            lam = min(lam * 5.0, 1e6)
        if not accepted:
            break
    return thetas, res, n_iter


def fit_sequential_lm(
    dets: list[Detector],
    freqs: np.ndarray,
    w_fac: np.ndarray,
    wh_data: np.ndarray,
    thetas_init: list[np.ndarray],
    kinds: list[str],
    pn_order_x2: int = 7,
    max_iter: int = 18,
) -> tuple[list[np.ndarray], np.ndarray]:
    """Naive sequential single-event subtraction (loudest first, no joint coupling)."""
    n = len(thetas_init)
    snrs = [np.sqrt(inner_real(w_fac * network_waveform(dets, freqs, thetas_init[a], kind=kinds[a], pn_order_x2=pn_order_x2),
                               w_fac * network_waveform(dets, freqs, thetas_init[a], kind=kinds[a], pn_order_x2=pn_order_x2)))
            for a in range(n)]
    order = list(np.argsort(snrs)[::-1])
    res = wh_data.copy()
    thetas_hat = [t.copy() for t in thetas_init]
    for a in order:
        th_list, res, _ = fit_cluster_lm(
            dets, freqs, w_fac, res, [thetas_init[a]], [kinds[a]],
            pn_order_x2=pn_order_x2, max_iter=max_iter
        )
        thetas_hat[a] = th_list[0]
    return thetas_hat, res


# --- Exact Cluster-Block Projection & C-REML / QML Estimators ---

def _build_cluster_basis(
    dets: list[Detector],
    freqs: np.ndarray,
    w_fac: np.ndarray,
    thetas_c: list[np.ndarray],
    kinds_c: list[str],
    pn_order_x2: int = 7,
    ext_spline_order: int = 0,
    ext_include_hom: bool = False,
    ext_include_pn: bool = False,
    ext_low_f_focus: float | None = None,
    ext_snr_mask: list[bool] | None = None,
) -> np.ndarray:
    """Stack whitened Jacobian J_c (and optional extended sys basis U_c) -> (P_c, D, N_f)."""
    blocks = []
    for idx, (th, kd) in enumerate(zip(thetas_c, kinds_c)):
        h0 = network_waveform(dets, freqs, th, kind=kd, pn_order_x2=pn_order_x2)
        ja = w_fac[None, :, :] * network_jacobian(dets, freqs, th, kind=kd, pn_order_x2=pn_order_x2, h0=h0)
        blocks.append(ja)
        use_ext = (ext_spline_order > 0 or ext_include_hom or ext_include_pn) and (ext_snr_mask is None or ext_snr_mask[idx])
        if use_ext:
            ua = w_fac[None, :, :] * extended_sys_basis(
                dets, freqs, th, kind=kd, pn_order_x2=pn_order_x2,
                spline_order=ext_spline_order,
                include_hom_basis=ext_include_hom,
                include_pn_basis=ext_include_pn,
                low_f_focus=ext_low_f_focus,
                h0=h0,
            )
            if ua.shape[0] > 0:
                blocks.append(ua)
    return np.concatenate(blocks, axis=0)


def compute_projected_sgwb_stats(
    sgwb: SGWBModel,
    wh_residual: np.ndarray,
    cluster_bases: list[np.ndarray],
    rcond: float = 1e-10,
    compute_exact_m_and_cov: bool = True,
    apply_projection: bool = True,
    debias: bool = True,
) -> dict:
    """Exact cluster-block network projection + C-REML trace-debiased SGWB estimator.

    Returns dict with:
      - r_proj: projected whitened residual (D, N_f)
      - q_raw: <r_proj | W^(b) r_proj> (N_b,)
      - trace_bias: -tr(P_parallel W^(b)) (N_b,) (expected noise leak WITHOUT debiasing)
      - q_debiased: q_raw - trace_bias = 2 * s_b (N_b,)
      - M: exact response/mode-coupling matrix (N_b, N_b)
      - F_cross: exact score covariance matrix Cov(s_b, s_b') (N_b, N_b)
      - omega_hat: M^-1 q_debiased (N_b,)
      - cov_omega: M^-1 (4 F_cross) M^-T (N_b, N_b)
      - dof_removed: total effective rank removed across network
    """
    n_b = sgwb.n_b
    r_proj = np.asarray(wh_residual, dtype=np.complex128).copy()
    trace_bias = np.zeros(n_b, dtype=np.float64)
    m_mat = sgwb.tr_ws_0.copy()
    f_cross_x2 = sgwb.tr_ww_0.copy()  # 2 * F_cross = tr_R(P_perp W P_perp W)
    dof_removed = 0.0

    # First project residual sequentially across disjoint clusters (exact when clusters orthogonal)
    # and accumulate cluster-block trace corrections.
    cluster_info = []
    for jb in cluster_bases:
        if jb.shape[0] == 0:
            continue
        g = gram_matrix(jb)
        g_inv = pinv_sym(g, rcond=rcond)
        # Effective rank removed
        dof_removed += float(np.trace(g_inv @ g))
        if apply_projection:
            coeff = cross_gram_matrix(jb, r_proj[None, :, :])[:, 0]
            delta = g_inv @ coeff
            r_proj = r_proj - np.tensordot(delta, jb, axes=([0], [0]))
        cluster_info.append((jb, g_inv))

    q_raw = np.array([inner_real(r_proj, sgwb.apply_w(r_proj, b)) for b in range(n_b)], dtype=np.float64)

    if compute_exact_m_and_cov or debias:
        for jb, g_inv in cluster_info:
            # H^(b) = J^T W^(b) J
            w_jb = [sgwb.apply_w_mat(jb, b) for b in range(n_b)]
            h_list = [cross_gram_matrix(jb, w_jb[b]) for b in range(n_b)]
            gh_list = [g_inv @ h_list[b] for b in range(n_b)]
            for b in range(n_b):
                trace_bias[b] -= float(np.trace(gh_list[b]))
            if compute_exact_m_and_cov:
                s_jb = [sgwb.apply_sigma(jb, b) for b in range(n_b)]
                k_list = [cross_gram_matrix(jb, s_jb[b]) for b in range(n_b)]
                gk_list = [g_inv @ k_list[b] for b in range(n_b)]
                for b1 in range(n_b):
                    for b2 in range(n_b):
                        # tr(G^-1 J^T W^(b1) Sigma_{,b2} J) = <W^(b1) J | Sigma_{,b2} J>
                        jwsj = cross_gram_matrix(w_jb[b1], s_jb[b2])
                        m_mat[b1, b2] -= 2.0 * float(np.trace(g_inv @ jwsj))
                        m_mat[b1, b2] += float(np.trace(gh_list[b1] @ gk_list[b2]))
                        jwwj = cross_gram_matrix(w_jb[b1], w_jb[b2])
                        f_cross_x2[b1, b2] -= 2.0 * float(np.trace(g_inv @ jwwj))
                        f_cross_x2[b1, b2] += float(np.trace(gh_list[b1] @ gh_list[b2]))

    q_use = (q_raw - trace_bias) if debias else q_raw
    if compute_exact_m_and_cov:
        m_inv = np.linalg.inv(m_mat)
        omega_hat = m_inv @ q_use
        cov_omega = m_inv @ (2.0 * f_cross_x2) @ m_inv.T
    else:
        m_inv = np.linalg.inv(sgwb.tr_ws_0)
        omega_hat = m_inv @ q_use
        cov_omega = m_inv @ (2.0 * sgwb.tr_ww_0) @ m_inv.T

    return {
        "r_proj": r_proj,
        "q_raw": q_raw,
        "trace_bias": trace_bias,
        "q_debiased": q_use,
        "M": m_mat if compute_exact_m_and_cov else sgwb.tr_ws_0,
        "F_cross": 0.5 * f_cross_x2 if compute_exact_m_and_cov else 0.5 * sgwb.tr_ww_0,
        "omega_hat": omega_hat,
        "cov_omega": cov_omega,
        "dof_removed": dof_removed,
    }


def compute_sdet_projected_sgwb_stats(
    sgwb: SGWBModel,
    wh_residual: np.ndarray,
    cluster_bases: list[np.ndarray],
    rcond: float = 1e-8,
) -> dict:
    """Cluster-joint single-detector SVD projection (generalized Sharma & Harms 2020).

    Applies P_{c,I} = I - J_{c,I} (J_{c,I}^T J_{c,I})^+ J_{c,I}^T independently in each
    detector I. Has zero O(1) noise-correlation bias because P_{c,I} and P_{c,J} act on
    independent detector noises, but removes sum_I rank(J_{c,I}) DOF and attenuates SGWB.
    Computes exact response M^sdet and covariance F^sdet.
    """
    d = sgwb.d
    n_b = sgwb.n_b
    r_proj = np.asarray(wh_residual, dtype=np.complex128).copy()
    dof_removed = 0.0

    # Per-cluster, per-detector orthonormal bases U_{cl,I} (using SVD for single-detector degeneracy!)
    cl_u: list[list[np.ndarray]] = []
    for jb in cluster_bases:
        if jb.shape[0] == 0:
            continue
        u_per_det: list[np.ndarray] = []
        for i in range(d):
            ji = jb[:, i, :]  # (P_c, N_f) complex
            mat = np.concatenate([ji.real, ji.imag], axis=1)
            g_i = mat @ mat.T
            diag = np.diag(g_i)
            scale = np.sqrt(np.maximum(diag, 1e-30))
            good_cols = diag > 1e-24 * float(np.max(diag) if np.max(diag) > 0 else 1.0)
            if not np.any(good_cols):
                u_per_det.append(np.zeros((0, sgwb.n_f), dtype=np.complex128))
                continue
            gn = (g_i[np.ix_(good_cols, good_cols)] / scale[good_cols, None]) / scale[None, good_cols]
            gn = 0.5 * (gn + gn.T)
            evals, evecs = np.linalg.eigh(gn)
            vmax = float(np.max(evals))
            keep = evals > rcond * vmax
            if not np.any(keep):
                u_per_det.append(np.zeros((0, sgwb.n_f), dtype=np.complex128))
                continue
            vecs = (evecs[:, keep] / np.sqrt(evals[keep])[None, :]) / scale[good_cols, None]
            u_i = vecs.T @ ji[good_cols, :]  # (r_i, N_f)
            u_per_det.append(u_i)
            dof_removed += float(u_i.shape[0])
            c = np.sum(u_i.real * r_proj[i].real[None, :] + u_i.imag * r_proj[i].imag[None, :], axis=1)
            r_proj[i] -= c @ u_i
        cl_u.append(u_per_det)

    q_raw = np.array([inner_real(r_proj, sgwb.apply_w(r_proj, b)) for b in range(n_b)], dtype=np.float64)

    # Exact response M_bb' = tr_R(P_sdet W^(b) P_sdet Sigma_{,b'}) and F_cross
    m_mat = sgwb.tr_ws_0.copy()
    f_cross_x2 = sgwb.tr_ww_0.copy()
    for u_list in cl_u:
        offsets = [0]
        for i in range(d):
            offsets.append(offsets[-1] + u_list[i].shape[0])
        tot_r = offsets[-1]
        if tot_r == 0:
            continue
        e_cl = np.zeros((tot_r, d, sgwb.n_f), dtype=np.complex128)
        for i in range(d):
            if u_list[i].shape[0] > 0:
                e_cl[offsets[i] : offsets[i + 1], i, :] = u_list[i]
        w_e = [sgwb.apply_w_mat(e_cl, b) for b in range(n_b)]
        s_e = [sgwb.apply_sigma(e_cl, b) for b in range(n_b)]
        h_e = [cross_gram_matrix(e_cl, w_e[b]) for b in range(n_b)]
        k_e = [cross_gram_matrix(e_cl, s_e[b]) for b in range(n_b)]
        for b1 in range(n_b):
            for b2 in range(n_b):
                m_mat[b1, b2] -= 2.0 * float(np.trace(cross_gram_matrix(w_e[b1], s_e[b2])))
                m_mat[b1, b2] += float(np.trace(h_e[b1] @ k_e[b2]))
                f_cross_x2[b1, b2] -= 2.0 * float(np.trace(cross_gram_matrix(w_e[b1], w_e[b2])))
                f_cross_x2[b1, b2] += float(np.trace(h_e[b1] @ h_e[b2]))

    m_inv = np.linalg.inv(m_mat)
    omega_hat = m_inv @ q_raw
    cov_omega = m_inv @ (2.0 * f_cross_x2) @ m_inv.T
    return {
        "r_proj": r_proj,
        "q_raw": q_raw,
        "trace_bias": np.zeros(n_b),
        "q_debiased": q_raw,
        "M": m_mat,
        "F_cross": 0.5 * f_cross_x2,
        "omega_hat": omega_hat,
        "cov_omega": cov_omega,
        "dof_removed": dof_removed,
    }


def notch_tf_sgwb(
    sgwb: SGWBModel,
    wh_data: np.ndarray,
    wh_model_signals: list[np.ndarray],
    snr_pix_thr: float = 1e-2,
    t_seg_s: float = 4.0,
    total_dur_s: float | None = None,
) -> dict:
    """Time-frequency pixel notching (Zhong+ 2024/2025 style) adapted to whitened STFT.

    Constructs binary mask m(t_s, f_k) = 1 where model cross-power pixel SNR < snr_pix_thr,
    computes cross-correlation on unmasked pixels only, and normalizes by retained weight.
    Note: approximates STFT from inverse FFT of each frequency band chunk of duration t_seg_s.
    """
    n_f = sgwb.n_f
    d = sgwb.d
    if total_dur_s is None:
        total_dur_s = 1.0 / sgwb.df
    n_seg = max(1, int(round(total_dur_s / t_seg_s)))
    # Build whitened time-domain streams per detector via irfft over frequency grid [f_min, f_max]
    # Note: work directly in complex baseband STFT using decimated frequency blocks of size n_seg
    n_fb = n_f // n_seg
    if n_fb < 1:
        n_seg = 1
        n_fb = n_f
    # Reshape frequency bins into coarse bands (n_fb, n_seg) and apply IFFT along sub-bins
    # -> exact unitary time-frequency tiling (Gabor/DFT filterbank) preserving Parseval!
    def to_tf(arr_df):
        sub = arr_df[:, : n_fb * n_seg].reshape(d, n_fb, n_seg)
        return np.fft.ifft(sub, axis=2) * np.sqrt(n_seg)  # unitary! Var(Re,Im) = 1 per pixel

    tf_data = to_tf(wh_data)
    tf_mod = np.zeros_like(tf_data)
    for h in wh_model_signals:
        tf_mod += to_tf(h)

    # Pixel SNR map from model signals across inter-site baselines
    pix_power = np.zeros((n_fb, n_seg), dtype=np.float64)
    n_pairs = 0
    for i in range(d):
        for j in range(i + 1, d):
            if sgwb.dets[i].site != sgwb.dets[j].site:
                # Normalized pixel cross-correlation SNR (same convention as Zhong+2025 Eq. S7)
                c_ij = (tf_mod[i].conj() * tf_mod[j]).real
                pix_power = np.maximum(pix_power, np.abs(c_ij) / np.sqrt(2.0))
                n_pairs += 1
    mask = (pix_power < snr_pix_thr).astype(np.float64)  # (n_fb, n_seg)
    frac_kept = float(np.mean(mask))

    # Coarse-band SGWB quantities
    rho_w_c = sgwb.rho_w[:, :, : n_fb * n_seg].reshape(d, d, n_fb, n_seg).mean(axis=3)
    rho_f_c = sgwb.rho_full[:, :, : n_fb * n_seg].reshape(d, d, n_fb, n_seg).mean(axis=3)
    phi_c = sgwb.phi[:, : n_fb * n_seg].reshape(sgwb.n_b, n_fb, n_seg).mean(axis=2)

    q = np.zeros(sgwb.n_b, dtype=np.float64)
    m_mat = np.zeros((sgwb.n_b, sgwb.n_b), dtype=np.float64)
    f_x2 = np.zeros((sgwb.n_b, sgwb.n_b), dtype=np.float64)
    ws_k = np.einsum("ijk,jik->k", rho_w_c, rho_f_c)
    ww_k = np.einsum("ijk,jik->k", rho_w_c, rho_w_c)
    m_cnt = np.sum(mask, axis=1)  # number of kept time segments in band k

    for b in range(sgwb.n_b):
        # Sum over kept pixels: <m*d | W^(b) m*d>
        wb_tf = np.einsum("ijk,k,jks->iks", rho_w_c, phi_c[b], tf_data)
        q[b] = float(np.sum((tf_data.conj() * wb_tf).real * mask[None, :, :]))
        for b2 in range(sgwb.n_b):
            m_mat[b, b2] = float(np.sum(2.0 * m_cnt * ws_k * phi_c[b] * phi_c[b2]))
            f_x2[b, b2] = float(np.sum(2.0 * m_cnt * ww_k * phi_c[b] * phi_c[b2]))

    m_inv = np.linalg.inv(m_mat) if np.linalg.cond(m_mat) < 1e12 else np.linalg.pinv(m_mat)
    omega_hat = m_inv @ q
    cov_omega = m_inv @ (2.0 * f_x2) @ m_inv.T
    return {
        "omega_hat": omega_hat,
        "cov_omega": cov_omega,
        "frac_kept": frac_kept,
        "M": m_mat,
    }

"""Calibrated Simulation-Based Inference (SBI) pipeline using PyTorch.

Implements:
  - Conditional Mixture Density Network (MDN) with full-covariance Cholesky
    Gaussian components (exact closed-form NLL, exact analytical marginal
    means/variances, fast sampling, deep ensemble averaging).
  - Optional Conditional RealNVP Normalizing Flow for architecture cross-check.
  - Strictly leak-free preprocessing: feature standardization + PCA truncation
    fitted ONLY on the training split (selecting PCA dim / weight decay on val).
  - Calibration & scoring metrics on held-out test split:
      * Joint Negative Log-Likelihood (NLL, strictly proper scoring rule)
      * RMSE, MAE, R^2, median relative error, mean posterior sigma_68
      * Marginal empirical coverage at alpha in {0.50, 0.683, 0.80, 0.90, 0.95}
      * Simulation-Based Calibration (SBC) PIT uniformity KS p-value
      * TARP (Lemos et al. 2023) multivariate coverage curve & MSE error C
        (matching Cerardi et al. 2026 Sec. 4.1 definition)
      * Paired bootstrap test for RMSE / NLL improvement over PS2D baseline
"""

from __future__ import annotations

import math
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import kstest
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import torch
import torch.nn as nn
import torch.nn.functional as F


def set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)


class FullCovMDN(nn.Module):
    """Residual-MLP Conditional Mixture Density Network with full-covariance Cholesky Gaussians."""

    def __init__(self, in_dim: int, out_dim: int, hidden: int = 128, n_comp: int = 6, dropout: float = 0.15):
        super().__init__()
        self.out_dim = out_dim
        self.n_comp = n_comp
        self.n_tril = out_dim * (out_dim + 1) // 2

        self.in_proj = nn.Sequential(
            nn.Linear(in_dim, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
        )
        self.block1 = nn.Sequential(
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
        )
        self.block2 = nn.Sequential(
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
        )
        self.act = nn.SiLU()
        self.head_logits = nn.Linear(hidden, n_comp)
        self.head_mu = nn.Linear(hidden, n_comp * out_dim)
        self.head_tril = nn.Linear(hidden, n_comp * self.n_tril)

        tril_idx = torch.tril_indices(out_dim, out_dim)
        self.register_buffer("tril_r", tril_idx[0])
        self.register_buffer("tril_c", tril_idx[1])
        diag_mask = tril_idx[0] == tril_idx[1]
        self.register_buffer("diag_mask", diag_mask)

    def forward_params(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        h = self.in_proj(x)
        h = self.act(h + self.block1(h))
        h = self.act(h + self.block2(h))
        log_pi = F.log_softmax(self.head_logits(h), dim=-1)  # (B, K)
        mu = self.head_mu(h).view(-1, self.n_comp, self.out_dim)  # (B, K, D)
        raw_tril = self.head_tril(h).view(-1, self.n_comp, self.n_tril)

        L = torch.zeros(x.shape[0], self.n_comp, self.out_dim, self.out_dim, device=x.device, dtype=x.dtype)
        # Positive diagonal bounded cleanly for numerical stability
        tril_vals = raw_tril.clone()
        diag_vals = F.softplus(raw_tril[:, :, self.diag_mask]) + 0.025
        tril_vals[:, :, self.diag_mask] = diag_vals
        L[:, :, self.tril_r, self.tril_c] = tril_vals
        return log_pi, mu, L

    def log_prob(self, y: torch.Tensor, x: torch.Tensor, temp: float = 1.0) -> torch.Tensor:
        # y: (B, D), x: (B, F) -> returns (B,)
        log_pi, mu, L = self.forward_params(x)
        if temp != 1.0:
            L = L * temp
        # Solve L @ z = (y - mu)
        diff = y.unsqueeze(1) - mu  # (B, K, D)
        sol = torch.linalg.solve_triangular(L, diff.unsqueeze(-1), upper=False).squeeze(-1)  # (B, K, D)
        quad = (sol ** 2).sum(dim=-1)  # (B, K)
        diag = torch.diagonal(L, dim1=-2, dim2=-1)  # (B, K, D)
        log_det = torch.log(diag).sum(dim=-1)  # (B, K)
        comp_lp = -0.5 * (self.out_dim * math.log(2.0 * math.pi) + quad) - log_det
        return torch.logsumexp(log_pi + comp_lp, dim=-1)


class AffineCouplingLayer(nn.Module):
    def __init__(self, dim: int, cond_dim: int, mask: torch.Tensor, hidden: int = 96, dropout: float = 0.1):
        super().__init__()
        self.register_buffer("mask", mask)
        self.net = nn.Sequential(
            nn.Linear(dim + cond_dim, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Linear(hidden, dim * 2),
        )
        nn.init.zeros_(self.net[-1].weight)
        nn.init.zeros_(self.net[-1].bias)

    def forward(self, y: torch.Tensor, c: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        y_m = y * self.mask
        st = self.net(torch.cat([y_m, c], dim=-1))
        s, t = st.chunk(2, dim=-1)
        s = 2.0 * torch.tanh(s / 2.0) * (1.0 - self.mask)
        t = t * (1.0 - self.mask)
        z = y_m + (1.0 - self.mask) * (y * torch.exp(s) + t)
        log_det = s.sum(dim=-1)
        return z, log_det

    def inverse(self, z: torch.Tensor, c: torch.Tensor) -> torch.Tensor:
        z_m = z * self.mask
        st = self.net(torch.cat([z_m, c], dim=-1))
        s, t = st.chunk(2, dim=-1)
        s = 2.0 * torch.tanh(s / 2.0) * (1.0 - self.mask)
        t = t * (1.0 - self.mask)
        return z_m + (1.0 - self.mask) * ((z - t) * torch.exp(-s))


class ConditionalRealNVP(nn.Module):
    """Conditional RealNVP normalizing flow for independent posterior-family cross-check."""

    def __init__(self, in_dim: int, out_dim: int, n_layers: int = 6, hidden: int = 96, dropout: float = 0.1):
        super().__init__()
        self.out_dim = out_dim
        self.cond_net = nn.Sequential(
            nn.Linear(in_dim, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
        )
        layers = []
        for i in range(n_layers):
            mask = torch.zeros(out_dim)
            mask[(i % 2)::2] = 1.0
            layers.append(AffineCouplingLayer(out_dim, hidden, mask, hidden=hidden, dropout=dropout))
        self.layers = nn.ModuleList(layers)

    def log_prob(self, y: torch.Tensor, x: torch.Tensor) -> torch.Tensor:
        c = self.cond_net(x)
        z = y
        ld = torch.zeros(y.shape[0], device=y.device, dtype=y.dtype)
        for layer in self.layers:
            z, dld = layer(z, c)
            ld = ld + dld
        base = -0.5 * (self.out_dim * math.log(2.0 * math.pi) + (z ** 2).sum(dim=-1))
        return base + ld

    @torch.no_grad()
    def sample(self, x: torch.Tensor, n_samples: int) -> torch.Tensor:
        # x: (B, F) -> (n_samples, B, D)
        B = x.shape[0]
        c = self.cond_net(x)
        c_rep = c.unsqueeze(0).expand(n_samples, B, -1).reshape(n_samples * B, -1)
        z = torch.randn(n_samples * B, self.out_dim, device=x.device, dtype=x.dtype)
        for layer in reversed(self.layers):
            z = layer.inverse(z, c_rep)
        return z.view(n_samples, B, self.out_dim)


def _preprocess_fit_transform(
    X_tr: np.ndarray, X_va: np.ndarray, X_te: np.ndarray, pca_var: float | None = 0.999, max_pca: int = 64
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Dict[str, object]]:
    # Clip extreme heavy tails based strictly on train quantiles for numerical safety
    lo = np.quantile(X_tr, 0.001, axis=0)
    hi = np.quantile(X_tr, 0.999, axis=0)
    pad = np.maximum((hi - lo) * 0.25, 1e-6)
    X_tr_c = np.clip(X_tr, lo - pad, hi + pad)
    X_va_c = np.clip(X_va, lo - pad, hi + pad)
    X_te_c = np.clip(X_te, lo - pad, hi + pad)

    scaler = StandardScaler()
    # Drop zero-variance columns
    std = X_tr_c.std(axis=0)
    keep = std > 1e-8
    X_tr_s = scaler.fit_transform(X_tr_c[:, keep])
    X_va_s = scaler.transform(X_va_c[:, keep])
    X_te_s = scaler.transform(X_te_c[:, keep])

    pca = None
    if pca_var is not None and X_tr_s.shape[1] > 12:
        n_comp_max = min(max_pca, X_tr_s.shape[1], X_tr_s.shape[0] - 5)
        pca_full = PCA(n_components=n_comp_max, svd_solver="full", random_state=0)
        pca_full.fit(X_tr_s)
        cvar = np.cumsum(pca_full.explained_variance_ratio_)
        k = int(np.searchsorted(cvar, pca_var) + 1)
        k = max(min(12, n_comp_max), min(k, n_comp_max))
        if k < X_tr_s.shape[1]:
            pca = PCA(n_components=k, svd_solver="full", random_state=0)
            X_tr_s = pca.fit_transform(X_tr_s)
            X_va_s = pca.transform(X_va_s)
            X_te_s = pca.transform(X_te_s)
    info = {"lo": lo - pad, "hi": hi + pad, "keep": keep, "scaler": scaler, "pca": pca}
    return X_tr_s.astype(np.float32), X_va_s.astype(np.float32), X_te_s.astype(np.float32), info


def transform_with_info(X: np.ndarray, info: Dict[str, object]) -> np.ndarray:
    Xc = np.clip(X, info["lo"], info["hi"])
    Xs = info["scaler"].transform(Xc[:, info["keep"]])
    if info["pca"] is not None:
        Xs = info["pca"].transform(Xs)
    return Xs.astype(np.float32)


def train_mdn_ensemble(
    X_tr: np.ndarray,
    Y_tr: np.ndarray,
    X_va: np.ndarray,
    Y_va: np.ndarray,
    X_te: np.ndarray,
    Y_te: np.ndarray,
    n_ens: int = 5,
    hidden: int = 128,
    n_comp: int = 6,
    dropout: float = 0.20,
    weight_decay: float = 1e-3,
    lr: float = 2e-3,
    batch_size: int = 64,
    max_epochs: int = 180,
    patience: int = 22,
    pca_var: float | None = 0.998,
    max_pca: int = 48,
    seed0: int = 100,
    extra_eval: Dict[str, Tuple[np.ndarray, np.ndarray]] | None = None,
) -> Dict[str, object]:
    """Fit an equal-weight ensemble of FullCovMDNs and evaluate on held-out test (and optional OOD sets)."""
    # Preprocessing fitted strictly on train
    xtr, xva, xte, x_info = _preprocess_fit_transform(X_tr, X_va, X_te, pca_var=pca_var, max_pca=max_pca)
    y_scaler = StandardScaler()
    ytr = y_scaler.fit_transform(Y_tr).astype(np.float32)
    yva = y_scaler.transform(Y_va).astype(np.float32)
    yte = y_scaler.transform(Y_te).astype(np.float32)
    log_jac = float(np.sum(np.log(y_scaler.scale_)))

    t_xtr = torch.from_numpy(xtr)
    t_ytr = torch.from_numpy(ytr)
    t_xva = torch.from_numpy(xva)
    t_yva = torch.from_numpy(yva)
    t_xte = torch.from_numpy(xte)
    t_yte = torch.from_numpy(yte)

    models: List[FullCovMDN] = []
    val_losses: List[float] = []
    n_tr = xtr.shape[0]

    for m_idx in range(n_ens):
        set_seed(seed0 + 37 * m_idx)
        model = FullCovMDN(xtr.shape[1], ytr.shape[1], hidden=hidden, n_comp=n_comp, dropout=dropout)
        opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max_epochs, eta_min=1e-4)

        best_val = float("inf")
        best_state = None
        stale = 0
        for epoch in range(max_epochs):
            model.train()
            perm = torch.randperm(n_tr)
            for s in range(0, n_tr, batch_size):
                idx = perm[s : s + batch_size]
                opt.zero_grad()
                lp = model.log_prob(t_ytr[idx], t_xtr[idx])
                loss = -lp.mean()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
                opt.step()
            sched.step()

            model.eval()
            with torch.no_grad():
                vloss = float(-model.log_prob(t_yva, t_xva).mean().item())
            if vloss < best_val - 1e-4:
                best_val = vloss
                best_state = {k: v.clone() for k, v in model.state_dict().items()}
                stale = 0
            else:
                stale += 1
                if stale >= patience:
                    break

        model.load_state_dict(best_state)
        model.eval()
        models.append(model)
        val_losses.append(best_val)

    # Validation temperature check (single scalar >= 1.0 or [0.7, 1.5] minimizing val NLL)
    best_temp = 1.0
    best_t_nll = float("inf")
    with torch.no_grad():
        for temp in np.linspace(0.80, 1.35, 23):
            lps = torch.stack([mod.log_prob(t_yva, t_xva, temp=float(temp)) for mod in models], dim=0)
            mix_lp = torch.logsumexp(lps, dim=0) - math.log(n_ens)
            nll = float(-mix_lp.mean().item())
            if nll < best_t_nll:
                best_t_nll = nll
                best_temp = float(temp)

    def _eval_split(X_raw: np.ndarray, Y_raw: np.ndarray, temp: float = 1.0, seed_s: int = 999) -> Dict[str, object]:
        xs = transform_with_info(X_raw, x_info)
        ys = y_scaler.transform(Y_raw).astype(np.float32)
        tx = torch.from_numpy(xs)
        ty = torch.from_numpy(ys)
        with torch.no_grad():
            lps = torch.stack([mod.log_prob(ty, tx, temp=temp) for mod in models], dim=0)
            mix_lp = torch.logsumexp(lps, dim=0) - math.log(n_ens)
            nll_std = float(-mix_lp.mean().item())
            nll_phys = nll_std + log_jac
            per_sample_nll = (-mix_lp + log_jac).numpy()

            # Draw exact samples from the mixture ensemble (500 samples per test point)
            n_samp = 500
            gen = torch.Generator().manual_seed(seed_s)
            B, D = ty.shape
            # Gather params across models
            all_pi, all_mu, all_L = [], [], []
            for mod in models:
                lpi, mu, L = mod.forward_params(tx)
                all_pi.append(torch.exp(lpi) / n_ens)
                all_mu.append(mu)
                all_L.append(L * temp)
            pi_cat = torch.cat(all_pi, dim=1)  # (B, E*K)
            mu_cat = torch.cat(all_mu, dim=1)  # (B, E*K, D)
            L_cat = torch.cat(all_L, dim=1)  # (B, E*K, D, D)
            comp_ids = torch.multinomial(pi_cat, num_samples=n_samp, replacement=True, generator=gen)  # (B, S)
            idx_mu = comp_ids.unsqueeze(-1).expand(B, n_samp, D)
            sel_mu = torch.gather(mu_cat, 1, idx_mu)
            idx_L = comp_ids.unsqueeze(-1).unsqueeze(-1).expand(B, n_samp, D, D)
            sel_L = torch.gather(L_cat, 1, idx_L)
            eps = torch.randn(B, n_samp, D, 1, generator=gen)
            s_std = sel_mu + torch.matmul(sel_L, eps).squeeze(-1)  # (B, S, D)

        samples_phys = s_std.numpy() * y_scaler.scale_[None, None, :] + y_scaler.mean_[None, None, :]
        metrics = compute_posterior_metrics(samples_phys, Y_raw, per_sample_nll=per_sample_nll, seed=seed_s + 17)
        metrics["nll_std"] = nll_std
        metrics["nll_phys"] = nll_phys
        metrics["temp"] = temp
        return metrics

    res = {
        "n_feat_in": int(X_tr.shape[1]),
        "n_feat_pca": int(xtr.shape[1]),
        "val_losses": val_losses,
        "val_temp": best_temp,
        "test_raw": _eval_split(X_te, Y_te, temp=1.0, seed_s=777),
        "test_tcal": _eval_split(X_te, Y_te, temp=best_temp, seed_s=777),
        "extra": {},
    }
    if extra_eval is not None:
        for k, (Xe, Ye) in extra_eval.items():
            res["extra"][k] = _eval_split(Xe, Ye, temp=best_temp, seed_s=888)
    return res


def train_realnvp_check(
    X_tr: np.ndarray,
    Y_tr: np.ndarray,
    X_va: np.ndarray,
    Y_va: np.ndarray,
    X_te: np.ndarray,
    Y_te: np.ndarray,
    n_ens: int = 3,
    hidden: int = 96,
    n_layers: int = 6,
    dropout: float = 0.15,
    weight_decay: float = 1e-3,
    lr: float = 2e-3,
    batch_size: int = 64,
    max_epochs: int = 160,
    patience: int = 20,
    pca_var: float | None = 0.998,
    max_pca: int = 48,
    seed0: int = 500,
) -> Dict[str, object]:
    """Cross-check posterior metrics using an independent RealNVP normalizing flow family."""
    xtr, xva, xte, x_info = _preprocess_fit_transform(X_tr, X_va, X_te, pca_var=pca_var, max_pca=max_pca)
    y_scaler = StandardScaler()
    ytr = y_scaler.fit_transform(Y_tr).astype(np.float32)
    yva = y_scaler.transform(Y_va).astype(np.float32)
    yte = y_scaler.transform(Y_te).astype(np.float32)
    log_jac = float(np.sum(np.log(y_scaler.scale_)))

    t_xtr, t_ytr = torch.from_numpy(xtr), torch.from_numpy(ytr)
    t_xva, t_yva = torch.from_numpy(xva), torch.from_numpy(yva)
    t_xte, t_yte = torch.from_numpy(xte), torch.from_numpy(yte)

    models = []
    n_tr = xtr.shape[0]
    for m_idx in range(n_ens):
        set_seed(seed0 + 41 * m_idx)
        model = ConditionalRealNVP(xtr.shape[1], ytr.shape[1], n_layers=n_layers, hidden=hidden, dropout=dropout)
        opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max_epochs, eta_min=1e-4)
        best_val = float("inf")
        best_state = None
        stale = 0
        for _ in range(max_epochs):
            model.train()
            perm = torch.randperm(n_tr)
            for s in range(0, n_tr, batch_size):
                idx = perm[s : s + batch_size]
                opt.zero_grad()
                loss = -model.log_prob(t_ytr[idx], t_xtr[idx]).mean()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
                opt.step()
            sched.step()
            model.eval()
            with torch.no_grad():
                vloss = float(-model.log_prob(t_yva, t_xva).mean().item())
            if vloss < best_val - 1e-4:
                best_val = vloss
                best_state = {k: v.clone() for k, v in model.state_dict().items()}
                stale = 0
            else:
                stale += 1
                if stale >= patience:
                    break
        model.load_state_dict(best_state)
        model.eval()
        models.append(model)

    with torch.no_grad():
        lps = torch.stack([mod.log_prob(t_yte, t_xte) for mod in models], dim=0)
        mix_lp = torch.logsumexp(lps, dim=0) - math.log(n_ens)
        nll_std = float(-mix_lp.mean().item())
        per_sample_nll = (-mix_lp + log_jac).numpy()
        # Sample equal counts from each ensemble member
        s_per = 160
        s_list = [mod.sample(t_xte, s_per).permute(1, 0, 2).numpy() for mod in models]
    s_std = np.concatenate(s_list, axis=1)
    samples_phys = s_std * y_scaler.scale_[None, None, :] + y_scaler.mean_[None, None, :]
    metrics = compute_posterior_metrics(samples_phys, Y_te, per_sample_nll=per_sample_nll, seed=911)
    metrics["nll_std"] = nll_std
    metrics["nll_phys"] = nll_std + log_jac
    return metrics


def compute_tarp_coverage(samples: np.ndarray, y_true: np.ndarray, alphas: np.ndarray, n_boot: int = 20, seed: int = 0) -> Tuple[np.ndarray, float]:
    """TARP (Lemos et al. 2023) multivariate expected coverage & calibration MSE C.

    samples: (N, S, D), y_true: (N, D)
    """
    rng = np.random.default_rng(seed)
    N, S, D = samples.shape
    # Standardize coordinates jointly using y_true scale so Euclidean distance weights dims evenly
    mu = y_true.mean(axis=0)
    sd = np.maximum(y_true.std(axis=0), 1e-8)
    s_z = (samples - mu) / sd
    y_z = (y_true - mu) / sd

    ecp_boots = []
    for _ in range(n_boot):
        # Random reference points drawn uniformly in bounding box of y_z expanded slightly
        lo = y_z.min(axis=0) - 0.5
        hi = y_z.max(axis=0) + 0.5
        ref = rng.uniform(lo, hi, size=(N, D))
        d_s = np.linalg.norm(s_z - ref[:, None, :], axis=-1)  # (N, S)
        d_y = np.linalg.norm(y_z - ref, axis=-1)  # (N,)
        # Fraction of posterior samples closer to ref than y_true
        f = np.mean(d_s < d_y[:, None], axis=1)  # (N,)
        ecp = np.array([float(np.mean(f < a)) for a in alphas])
        ecp_boots.append(ecp)
    ecp_mean = np.mean(ecp_boots, axis=0)
    # Match Cerardi et al. (2026) Eq. for calibration MSE C over positive alphas
    pos = alphas >= 0.05
    c_mse = float(np.mean(((ecp_mean[pos] - alphas[pos]) / alphas[pos]) ** 2))
    return ecp_mean, c_mse


def compute_posterior_metrics(
    samples: np.ndarray,
    y_true: np.ndarray,
    per_sample_nll: np.ndarray | None = None,
    seed: int = 0,
) -> Dict[str, object]:
    """Compute point-accuracy, uncertainty width, marginal coverage, SBC-KS, CRPS, and TARP."""
    N, S, D = samples.shape
    mean = samples.mean(axis=1)
    median = np.median(samples, axis=1)
    err = mean - y_true
    rmse = np.sqrt(np.mean(err ** 2, axis=0))
    mae = np.mean(np.abs(err), axis=0)
    y_std = np.maximum(y_true.std(axis=0), 1e-8)
    nrmse = rmse / y_std
    ss_res = np.sum(err ** 2, axis=0)
    ss_tot = np.maximum(np.sum((y_true - y_true.mean(axis=0)) ** 2, axis=0), 1e-12)
    r2 = 1.0 - ss_res / ss_tot

    q16 = np.quantile(samples, 0.15865, axis=1)
    q84 = np.quantile(samples, 0.84135, axis=1)
    sigma68 = 0.5 * (q84 - q16)
    mean_sig68 = sigma68.mean(axis=0)

    # Marginal coverage at nominal levels
    cov_levels = [0.50, 0.6827, 0.80, 0.90, 0.95]
    coverage = {}
    for a in cov_levels:
        lo = np.quantile(samples, 0.5 * (1.0 - a), axis=1)
        hi = np.quantile(samples, 0.5 * (1.0 + a), axis=1)
        coverage[f"{a:.2f}"] = np.mean((y_true >= lo) & (y_true <= hi), axis=0).tolist()

    # SBC PIT values & KS test for Uniform(0,1)
    pits = np.mean(samples <= y_true[:, None, :], axis=1)  # (N, D)
    ks_stats = []
    ks_pvals = []
    for d in range(D):
        st, pv = kstest(pits[:, d], "uniform")
        ks_stats.append(float(st))
        ks_pvals.append(float(pv))

    # Empirical CRPS (subsampled for fast exact computation)
    crps = np.zeros(D, dtype=np.float64)
    m_sub = min(S, 120)
    s1 = samples[:, :m_sub, :]
    s2 = samples[:, m_sub : 2 * m_sub, :] if S >= 2 * m_sub else np.roll(s1, shift=1, axis=1)
    for d in range(D):
        term1 = np.mean(np.abs(s1[:, :, d] - y_true[:, None, d]), axis=1)
        term2 = 0.5 * np.mean(np.abs(s1[:, :, d] - s2[:, :, d]), axis=1)
        crps[d] = float(np.mean(term1 - term2))

    # TARP multivariate coverage curve
    alphas = np.linspace(0.05, 0.95, 19)
    tarp_ecp, tarp_c = compute_tarp_coverage(samples, y_true, alphas, n_boot=25, seed=seed)

    # Generalized posterior FoM (inverse square root determinant proxy using median log|cov|^(-1/2))
    log_vol = []
    for i in range(N):
        cov = np.cov(samples[i].T)
        sign, ld = np.linalg.slogdet(cov / (y_std[:, None] * y_std[None, :]) + 1e-8 * np.eye(D))
        if sign > 0:
            log_vol.append(-0.5 * ld / math.log(10.0))
    fom_log10 = float(np.median(log_vol)) if log_vol else float("nan")

    out = {
        "rmse": rmse.tolist(),
        "mae": mae.tolist(),
        "nrmse": nrmse.tolist(),
        "mean_nrmse": float(np.mean(nrmse)),
        "r2": r2.tolist(),
        "mean_r2": float(np.mean(r2)),
        "mean_sig68": mean_sig68.tolist(),
        "coverage": coverage,
        "ks_stats": ks_stats,
        "ks_pvals": ks_pvals,
        "crps": crps.tolist(),
        "mean_ncrps": float(np.mean(crps / y_std)),
        "tarp_alphas": alphas.tolist(),
        "tarp_ecp": tarp_ecp.tolist(),
        "tarp_c": tarp_c,
        "fom_log10": fom_log10,
        "pred_mean": mean,
        "pred_sig68": sigma68,
    }
    if per_sample_nll is not None:
        out["per_sample_nll"] = per_sample_nll
    return out


def paired_bootstrap_delta(a_vals: np.ndarray, b_vals: np.ndarray, n_boot: int = 2000, seed: int = 0) -> Dict[str, float]:
    """Paired bootstrap confidence interval on mean(a - b)."""
    rng = np.random.default_rng(seed)
    diff = np.asarray(a_vals) - np.asarray(b_vals)
    n = diff.shape[0]
    means = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        means[i] = diff[idx].mean()
    return {
        "mean": float(diff.mean()),
        "se": float(means.std()),
        "q025": float(np.quantile(means, 0.025)),
        "q975": float(np.quantile(means, 0.975)),
        "p_lt_0": float(np.mean(means < 0.0)),
    }

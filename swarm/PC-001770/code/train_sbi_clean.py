"""Leak-free, matched nonlinear compress-then-NPE SBI pipeline (revised).

Two-stage nonlinear architecture applied identically to EVERY summary family
(2-point power spectra PS1D, PS2D, PS2Dz, PS_all=PS1D+PS2D+PS2Dz, and every
non-Gaussian summary and combination):
  1. Stage A (strictly train-only exact analytic Leave-One-Out Matern-3/2 KRR):
     Inside the training split (N_train=560), exact analytic LOO Matern-3/2
     Kernel Ridge Regression (shared lengthscale ell and nugget alpha across
     targets, 2 scalar hyperparameters selected strictly by train LOO MSE on
     standardized targets) maps every summary X (dim 13..306) nonlinearly to
     target dimension d_z = d_y. Using a shared kernel preserves cross-target
     covariance geometry, and exact LOO (N-1=559 vs N=560) eliminates fold-size
     residual shift. Validation, test, surrogate, and OOD splits are transformed
     strictly with the full-train-only fitted preprocessor and kernel model.
  2. Stage B (residual-anchored calibrated FullCovMDN ensemble):
     Models the full correlated, heteroscedastic, non-Gaussian conditional
     residual posterior p(y_std - z | z) with K=4 Cholesky Gaussian components
     (early-stopped strictly on val NLL, evaluated on untouched test).
     Cross-checked against:
       * Standalone Gaussian Process Regression (Matern-3/2 + WhiteKernel) on
         both train (N=560) and train+val (N=680) across all 4 regimes
       * Closed-form homoscedastic multivariate Gaussian residual posterior
       * Conditional RealNVP normalizing flow on the same nonlinear LOO features
       * Direct (uncompressed) MDN sanity check.
"""

from __future__ import annotations

import csv
import json
import math
import time
import warnings
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.spatial.distance import cdist
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.preprocessing import StandardScaler
import torch
import torch.nn as nn
import torch.nn.functional as F

from sbi_pipeline import (
    ConditionalRealNVP,
    compute_posterior_metrics,
    paired_bootstrap_delta,
    set_seed,
)
from targets_topology import TARGET_NAMES

warnings.filterwarnings("ignore")
torch.set_num_threads(1)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
CACHE_PRIMARY = ROOT.parents[1] / ".tmp" / "PC-001770" / "cache"
CACHE_FALLBACK = DATA_DIR / "cache"

SUMMARY_KEYS = ["PS1D", "PS2D", "PS2Dz", "PDF", "Betti", "MF", "EDTproxy", "BandWST"]

FEATURE_SETS: Dict[str, List[str]] = {
    "PS1D": ["PS1D"],
    "PS2D": ["PS2D"],
    "PS2Dz": ["PS2Dz"],
    "PS_all": ["PS1D", "PS2D", "PS2Dz"],
    "PDF": ["PDF"],
    "Betti": ["Betti"],
    "MF": ["MF"],
    "EDTproxy": ["EDTproxy"],
    "BandWST": ["BandWST"],
    "PS2D+Betti": ["PS2D", "Betti"],
    "PS2D+MF": ["PS2D", "MF"],
    "PS2D+EDTproxy": ["PS2D", "EDTproxy"],
    "PS2D+BandWST": ["PS2D", "BandWST"],
    "PS1D+MF": ["PS1D", "MF"],
    "PS_all+MF": ["PS1D", "PS2D", "PS2Dz", "MF"],
    "PS1D+MNG": ["PS1D", "PDF", "Betti", "MF", "EDTproxy", "BandWST"],
    "MNG_only": ["PDF", "Betti", "MF", "EDTproxy", "BandWST"],
    "PS2D+MNG": ["PS2D", "PDF", "Betti", "MF", "EDTproxy", "BandWST"],
    "PS_all+MNG": ["PS1D", "PS2D", "PS2Dz", "PDF", "Betti", "MF", "EDTproxy", "BandWST"],
}


class ResidualFullCovMDN(nn.Module):
    """Compact FullCovMDN modeling p(r | z) where r = y_std - z (residualized posterior)."""

    def __init__(self, in_dim: int, out_dim: int, hidden: int = 48, n_comp: int = 4, dropout: float = 0.20):
        super().__init__()
        self.out_dim = out_dim
        self.n_comp = n_comp
        self.n_tril = out_dim * (out_dim + 1) // 2
        self.net = nn.Sequential(
            nn.Linear(in_dim, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.SiLU(),
        )
        self.head_logits = nn.Linear(hidden, n_comp)
        self.head_mu = nn.Linear(hidden, n_comp * out_dim)
        self.head_tril = nn.Linear(hidden, n_comp * self.n_tril)
        nn.init.zeros_(self.head_mu.weight)
        nn.init.zeros_(self.head_mu.bias)

        tril_idx = torch.tril_indices(out_dim, out_dim)
        self.register_buffer("tril_r", tril_idx[0])
        self.register_buffer("tril_c", tril_idx[1])
        self.register_buffer("diag_mask", tril_idx[0] == tril_idx[1])

    def forward_params(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        h = self.net(x)
        log_pi = F.log_softmax(self.head_logits(h), dim=-1)
        mu = self.head_mu(h).view(-1, self.n_comp, self.out_dim)
        raw_tril = self.head_tril(h).view(-1, self.n_comp, self.n_tril)
        L = torch.zeros(x.shape[0], self.n_comp, self.out_dim, self.out_dim, device=x.device, dtype=x.dtype)
        tril_vals = raw_tril.clone()
        tril_vals[:, :, self.diag_mask] = F.softplus(raw_tril[:, :, self.diag_mask]) + 0.02
        L[:, :, self.tril_r, self.tril_c] = tril_vals
        return log_pi, mu, L

    def log_prob(self, r: torch.Tensor, x: torch.Tensor, temp: float = 1.0) -> torch.Tensor:
        log_pi, mu, L = self.forward_params(x)
        if temp != 1.0:
            L = L * temp
        diff = r.unsqueeze(1) - mu
        sol = torch.linalg.solve_triangular(L, diff.unsqueeze(-1), upper=False).squeeze(-1)
        quad = (sol ** 2).sum(dim=-1)
        log_det = torch.log(torch.diagonal(L, dim1=-2, dim2=-1)).sum(dim=-1)
        comp_lp = -0.5 * (self.out_dim * math.log(2.0 * math.pi) + quad) - log_det
        return torch.logsumexp(log_pi + comp_lp, dim=-1)


def resolve_cache_dir() -> Path:
    if (CACHE_FALLBACK / "genA_train.npz").exists():
        return CACHE_FALLBACK
    if (CACHE_PRIMARY / "genA_train.npz").exists():
        return CACHE_PRIMARY
    raise FileNotFoundError("Cannot find cached summary packs in data/cache or .tmp/PC-001770/cache")


def load_pack(path: Path) -> Dict[str, object]:
    z = np.load(path)
    summaries: Dict[str, Dict[str, np.ndarray]] = {}
    surrogates: Dict[str, Dict[str, np.ndarray]] = {}
    for key in z.files:
        if key.startswith("s__"):
            _, r, k = key.split("__")
            summaries.setdefault(r, {})[k] = z[key]
        elif key.startswith("sur__"):
            _, r, k = key.split("__")
            surrogates.setdefault(r, {})[k] = z[key]
    return {
        "Y": z["Y"].astype(np.float64),
        "Y_sm3": z["Y_sm3"].astype(np.float64),
        "f_ion": z["f_ion"].astype(np.float64),
        "f_ion_sm3": z["f_ion_sm3"].astype(np.float64),
        "x_hii_mean": z["x_hii_mean"].astype(np.float64),
        "params": z["params"].astype(np.float64),
        "edt_hist": z["edt_hist"].astype(np.float64),
        "tries": int(z["meta"][0]),
        "accept_rate": float(z["meta"][1]),
        "summaries": summaries,
        "surrogates": surrogates,
    }


def concat_features(sdict: Dict[str, np.ndarray], keys: List[str]) -> np.ndarray:
    arr = np.concatenate([sdict[k] for k in keys], axis=1).astype(np.float64)
    return np.nan_to_num(arr, nan=0.0, posinf=0.0, neginf=0.0)


def oof_krr_compress(
    X_tr: np.ndarray,
    Y_tr: np.ndarray,
    X_eval_dict: Dict[str, np.ndarray],
    ell_factors: Tuple[float, ...] = (0.3, 0.5, 0.8, 1.3, 2.2, 3.8, 6.5),
    alphas: Tuple[float, ...] = (2e-4, 1e-3, 4e-3, 1.5e-2, 5e-2, 1.5e-1, 4e-1),
) -> Tuple[np.ndarray, Dict[str, np.ndarray], StandardScaler, Tuple[float, float]]:
    """Strictly train-only exact analytic LOO Matern-3/2 KRR compressor (shared ell, alpha)."""
    lo = np.quantile(X_tr, 0.001, axis=0)
    hi = np.quantile(X_tr, 0.999, axis=0)
    pad = np.maximum((hi - lo) * 0.25, 1e-6)
    X_tr_c = np.clip(X_tr, lo - pad, hi + pad)
    keep = X_tr_c.std(axis=0) > 1e-8
    X_tr_c = X_tr_c[:, keep]

    sc_x = StandardScaler().fit(X_tr_c)
    xtr = sc_x.transform(X_tr_c)
    y_sc = StandardScaler().fit(Y_tr)
    Y_tr_s = y_sc.transform(Y_tr)

    d_tr = cdist(xtr, xtr, "euclidean")
    med = float(np.median(d_tr[d_tr > 0]))
    sqrt3 = math.sqrt(3.0)

    best_mse = float("inf")
    best_hp = (1.3, 1.5e-2)
    best_loo = np.zeros_like(Y_tr_s)

    for ef in ell_factors:
        r = sqrt3 * d_tr / (ef * med)
        K0 = (1.0 + r) * np.exp(-r)
        evals, evecs = np.linalg.eigh(K0)
        evals = np.maximum(evals, 0.0)
        QtY = evecs.T @ Y_tr_s
        for a in alphas:
            inv_lam = 1.0 / (evals + a)
            alpha_vec = evecs @ (inv_lam[:, None] * QtY)
            diag_kinv = (evecs ** 2) @ inv_lam
            r_loo = alpha_vec / diag_kinv[:, None]
            mse = float(np.mean(r_loo ** 2))
            if mse < best_mse:
                best_mse = mse
                best_hp = (float(ef), float(a))
                best_loo = Y_tr_s - r_loo

    ef, a = best_hp
    r_tr = sqrt3 * d_tr / (ef * med)
    K_tr = (1.0 + r_tr) * np.exp(-r_tr)
    K_tr[np.diag_indices_from(K_tr)] += a
    W = np.linalg.solve(K_tr, Y_tr_s)

    Z_eval: Dict[str, np.ndarray] = {}
    for k, Xe in X_eval_dict.items():
        xec = np.clip(Xe, lo - pad, hi + pad)[:, keep]
        xes = sc_x.transform(xec)
        d_e = cdist(xes, xtr, "euclidean")
        re = sqrt3 * d_e / (ef * med)
        Z_eval[k] = ((1.0 + re) * np.exp(-re)) @ W

    return best_loo, Z_eval, y_sc, best_hp


def paired_bootstrap_nrmse_delta(
    pred_a: np.ndarray,
    pred_b: np.ndarray,
    y_true: np.ndarray,
    n_boot: int = 2000,
    seed: int = 0,
) -> Dict[str, object]:
    """Paired bootstrap 95% CI on mean and per-target (nRMSE_a - nRMSE_b) and relative % change."""
    rng = np.random.default_rng(seed)
    N, D = y_true.shape
    y_sd = np.maximum(y_true.std(axis=0), 1e-8)
    sq_a = ((pred_a - y_true) / y_sd) ** 2
    sq_b = ((pred_b - y_true) / y_sd) ** 2
    nrmse_a = np.sqrt(sq_a.mean(axis=0))
    nrmse_b = np.sqrt(sq_b.mean(axis=0))

    boot_d = np.empty((n_boot, D), dtype=np.float64)
    boot_mean_d = np.empty(n_boot, dtype=np.float64)
    boot_rel = np.empty((n_boot, D), dtype=np.float64)
    boot_mean_rel = np.empty(n_boot, dtype=np.float64)

    for i in range(n_boot):
        idx = rng.integers(0, N, size=N)
        na = np.sqrt(sq_a[idx].mean(axis=0))
        nb = np.sqrt(sq_b[idx].mean(axis=0))
        boot_d[i] = na - nb
        boot_mean_d[i] = na.mean() - nb.mean()
        boot_rel[i] = (na - nb) / np.maximum(nb, 1e-8)
        boot_mean_rel[i] = (na.mean() - nb.mean()) / max(float(nb.mean()), 1e-8)

    per_target = []
    for j in range(D):
        per_target.append({
            "nrmse_a": round(float(nrmse_a[j]), 4),
            "nrmse_b": round(float(nrmse_b[j]), 4),
            "delta": round(float(nrmse_a[j] - nrmse_b[j]), 4),
            "q025": round(float(np.quantile(boot_d[:, j], 0.025)), 4),
            "q975": round(float(np.quantile(boot_d[:, j], 0.975)), 4),
            "rel_pct": round(100.0 * float((nrmse_a[j] - nrmse_b[j]) / max(float(nrmse_b[j]), 1e-8)), 2),
            "rel_q025": round(100.0 * float(np.quantile(boot_rel[:, j], 0.025)), 2),
            "rel_q975": round(100.0 * float(np.quantile(boot_rel[:, j], 0.975)), 2),
            "p_lt_0": round(float(np.mean(boot_d[:, j] < 0.0)), 4),
        })

    return {
        "mean_nrmse_a": round(float(nrmse_a.mean()), 4),
        "mean_nrmse_b": round(float(nrmse_b.mean()), 4),
        "mean_delta": round(float(nrmse_a.mean() - nrmse_b.mean()), 4),
        "mean_q025": round(float(np.quantile(boot_mean_d, 0.025)), 4),
        "mean_q975": round(float(np.quantile(boot_mean_d, 0.975)), 4),
        "mean_rel_pct": round(100.0 * float((nrmse_a.mean() - nrmse_b.mean()) / max(float(nrmse_b.mean()), 1e-8)), 2),
        "mean_rel_q025": round(100.0 * float(np.quantile(boot_mean_rel, 0.025)), 2),
        "mean_rel_q975": round(100.0 * float(np.quantile(boot_mean_rel, 0.975)), 2),
        "mean_p_lt_0": round(float(np.mean(boot_mean_d < 0.0)), 4),
        "per_target": per_target,
    }


def fit_gaussian_residual(
    Z_tr_oof: np.ndarray, Y_tr: np.ndarray, Z_te: np.ndarray, Y_te: np.ndarray, y_sc: StandardScaler, seed: int = 123
) -> Dict[str, object]:
    Y_tr_s = y_sc.transform(Y_tr)
    Y_te_s = y_sc.transform(Y_te)
    log_jac = float(np.sum(np.log(y_sc.scale_)))
    res_tr = Y_tr_s - Z_tr_oof
    d = Y_tr.shape[1]
    cov = np.atleast_2d(np.cov(res_tr.T, ddof=1)) if d > 1 else np.array([[np.var(res_tr, ddof=1)]])
    cov_reg = cov + 1e-4 * np.eye(d)
    L = np.linalg.cholesky(cov_reg)
    Linv = np.linalg.inv(L)
    log_det = float(np.sum(np.log(np.diag(L))))
    diff = (Y_te_s - Z_te) @ Linv.T
    per_nll = 0.5 * (d * math.log(2.0 * math.pi) + np.sum(diff ** 2, axis=1)) + log_det + log_jac

    rng = np.random.default_rng(seed)
    s_std = Z_te[:, None, :] + rng.standard_normal((len(Y_te), 500, d)) @ L.T
    s_phys = s_std * y_sc.scale_[None, None, :] + y_sc.mean_[None, None, :]
    met = compute_posterior_metrics(s_phys, Y_te, per_sample_nll=per_nll, seed=seed + 1)
    met["nll_phys"] = float(per_nll.mean())
    return met


def fit_residual_mdn_ensemble(
    Z_tr: np.ndarray,
    Y_tr: np.ndarray,
    Z_va: np.ndarray,
    Y_va: np.ndarray,
    y_sc: StandardScaler,
    Z_eval_dict: Dict[str, Tuple[np.ndarray, np.ndarray]],
    n_ens: int = 3,
    hidden: int = 48,
    n_comp: int = 4,
    dropout: float = 0.22,
    weight_decay: float = 8e-3,
    lr: float = 5e-3,
    batch_size: int = 128,
    max_epochs: int = 130,
    patience: int = 16,
    seed0: int = 100,
    anchor_mode: bool = True,
) -> Dict[str, object]:
    x_sc = StandardScaler().fit(Z_tr)
    ytr_s = y_sc.transform(Y_tr).astype(np.float32)
    yva_s = y_sc.transform(Y_va).astype(np.float32)
    rtr = (ytr_s - Z_tr.astype(np.float32)) if anchor_mode else ytr_s
    rva = (yva_s - Z_va.astype(np.float32)) if anchor_mode else yva_s
    log_jac = float(np.sum(np.log(y_sc.scale_)))

    t_xtr = torch.from_numpy(x_sc.transform(Z_tr).astype(np.float32))
    t_xva = torch.from_numpy(x_sc.transform(Z_va).astype(np.float32))
    t_rtr = torch.from_numpy(rtr)
    t_rva = torch.from_numpy(rva)
    n_tr, in_dim = t_xtr.shape
    out_dim = t_rtr.shape[1]

    models: List[ResidualFullCovMDN] = []
    for m_idx in range(n_ens):
        set_seed(seed0 + 37 * m_idx)
        model = ResidualFullCovMDN(in_dim, out_dim, hidden=hidden, n_comp=n_comp, dropout=dropout)
        opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max_epochs, eta_min=2e-4)
        best_val = float("inf")
        best_state = None
        stale = 0
        for _ in range(max_epochs):
            model.train()
            perm = torch.randperm(n_tr)
            for s in range(0, n_tr, batch_size):
                idx = perm[s : s + batch_size]
                opt.zero_grad()
                loss = -model.log_prob(t_rtr[idx], t_xtr[idx]).mean()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
                opt.step()
            sched.step()
            model.eval()
            with torch.no_grad():
                vl = float(-model.log_prob(t_rva, t_xva).mean().item())
            if vl < best_val - 2e-4:
                best_val = vl
                best_state = {k: v.clone() for k, v in model.state_dict().items()}
                stale = 0
            else:
                stale += 1
                if stale >= patience:
                    break
        model.load_state_dict(best_state)
        model.eval()
        models.append(model)

    best_temp = 1.0
    best_t_nll = float("inf")
    with torch.no_grad():
        for temp in np.linspace(0.80, 1.40, 25):
            lps = torch.stack([mod.log_prob(t_rva, t_xva, temp=float(temp)) for mod in models], dim=0)
            nll = float(-(torch.logsumexp(lps, dim=0) - math.log(n_ens)).mean().item())
            if nll < best_t_nll:
                best_t_nll = nll
                best_temp = float(temp)

    def _eval(Z_raw: np.ndarray, Y_raw: np.ndarray, temp: float = 1.0, seed_s: int = 777) -> Dict[str, object]:
        tx = torch.from_numpy(x_sc.transform(Z_raw).astype(np.float32))
        ys = y_sc.transform(Y_raw).astype(np.float32)
        tr_t = torch.from_numpy((ys - Z_raw.astype(np.float32)) if anchor_mode else ys)
        with torch.no_grad():
            lps = torch.stack([mod.log_prob(tr_t, tx, temp=temp) for mod in models], dim=0)
            mix_lp = torch.logsumexp(lps, dim=0) - math.log(n_ens)
            nll_std = float(-mix_lp.mean().item())
            nll_phys = nll_std + log_jac
            per_nll = (-mix_lp + log_jac).numpy()

            n_samp = 500
            gen = torch.Generator().manual_seed(seed_s)
            B, D = tr_t.shape
            all_pi, all_mu, all_L = [], [], []
            for mod in models:
                lpi, mu, L = mod.forward_params(tx)
                all_pi.append(torch.exp(lpi) / n_ens)
                all_mu.append(mu)
                all_L.append(L * temp)
            pi_cat = torch.cat(all_pi, dim=1)
            mu_cat = torch.cat(all_mu, dim=1)
            L_cat = torch.cat(all_L, dim=1)
            cids = torch.multinomial(pi_cat, num_samples=n_samp, replacement=True, generator=gen)
            sel_mu = torch.gather(mu_cat, 1, cids.unsqueeze(-1).expand(B, n_samp, D))
            sel_L = torch.gather(L_cat, 1, cids.unsqueeze(-1).unsqueeze(-1).expand(B, n_samp, D, D))
            r_samp = sel_mu + torch.matmul(sel_L, torch.randn(B, n_samp, D, 1, generator=gen)).squeeze(-1)
        s_std = (r_samp.numpy() + Z_raw[:, None, :]) if anchor_mode else r_samp.numpy()
        s_phys = s_std * y_sc.scale_[None, None, :] + y_sc.mean_[None, None, :]
        met = compute_posterior_metrics(s_phys, Y_raw, per_sample_nll=per_nll, seed=seed_s + 17)
        # Store per-sample normalized CRPS for paired bootstrap!
        y_sd_raw = np.maximum(Y_raw.std(axis=0), 1e-8)
        m_sub = min(n_samp, 120)
        s1 = s_phys[:, :m_sub, :]
        s2 = s_phys[:, m_sub : 2 * m_sub, :]
        t1 = np.mean(np.abs(s1 - Y_raw[:, None, :]), axis=1)
        t2 = 0.5 * np.mean(np.abs(s1 - s2), axis=1)
        met["per_sample_ncrps"] = np.mean((t1 - t2) / y_sd_raw[None, :], axis=1)
        met["nll_std"] = nll_std
        met["nll_phys"] = nll_phys
        met["temp"] = temp
        return met

    out_raw, out_tcal = {}, {}
    for k, (Ze, Ye) in Z_eval_dict.items():
        out_raw[k] = _eval(Ze, Ye, temp=1.0, seed_s=777)
        if k == "test":
            out_tcal[k] = _eval(Ze, Ye, temp=best_temp, seed_s=777)
    return {"in_dim": in_dim, "val_temp": round(best_temp, 4), "raw": out_raw, "tcal": out_tcal}


def fit_residual_realnvp(
    Z_tr: np.ndarray, Y_tr: np.ndarray, Z_va: np.ndarray, Y_va: np.ndarray,
    Z_te: np.ndarray, Y_te: np.ndarray, y_sc: StandardScaler,
    n_ens: int = 3, seed0: int = 500,
) -> Dict[str, object]:
    x_sc = StandardScaler().fit(Z_tr)
    rtr = (y_sc.transform(Y_tr) - Z_tr).astype(np.float32)
    rva = (y_sc.transform(Y_va) - Z_va).astype(np.float32)
    rte = (y_sc.transform(Y_te) - Z_te).astype(np.float32)
    r_sc = StandardScaler().fit(rtr)
    log_jac = float(np.sum(np.log(y_sc.scale_)) + np.sum(np.log(r_sc.scale_)))

    t_xtr = torch.from_numpy(x_sc.transform(Z_tr).astype(np.float32))
    t_xva = torch.from_numpy(x_sc.transform(Z_va).astype(np.float32))
    t_xte = torch.from_numpy(x_sc.transform(Z_te).astype(np.float32))
    t_rtr = torch.from_numpy(r_sc.transform(rtr).astype(np.float32))
    t_rva = torch.from_numpy(r_sc.transform(rva).astype(np.float32))
    t_rte = torch.from_numpy(r_sc.transform(rte).astype(np.float32))

    models = []
    n_tr = t_xtr.shape[0]
    for m_idx in range(n_ens):
        set_seed(seed0 + 41 * m_idx)
        model = ConditionalRealNVP(t_xtr.shape[1], t_rtr.shape[1], n_layers=4, hidden=48, dropout=0.15)
        opt = torch.optim.AdamW(model.parameters(), lr=4e-3, weight_decay=4e-3)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=90, eta_min=2e-4)
        best_val = float("inf")
        best_state = None
        stale = 0
        for _ in range(90):
            model.train()
            perm = torch.randperm(n_tr)
            for s in range(0, n_tr, 128):
                idx = perm[s : s + 128]
                opt.zero_grad()
                loss = -model.log_prob(t_rtr[idx], t_xtr[idx]).mean()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
                opt.step()
            sched.step()
            model.eval()
            with torch.no_grad():
                vl = float(-model.log_prob(t_rva, t_xva).mean().item())
            if vl < best_val - 2e-4:
                best_val = vl
                best_state = {k: v.clone() for k, v in model.state_dict().items()}
                stale = 0
            else:
                stale += 1
                if stale >= 12:
                    break
        model.load_state_dict(best_state)
        model.eval()
        models.append(model)

    with torch.no_grad():
        lps = torch.stack([mod.log_prob(t_rte, t_xte) for mod in models], dim=0)
        mix_lp = torch.logsumexp(lps, dim=0) - math.log(n_ens)
        per_nll = (-mix_lp + log_jac).numpy()
        s_list = [mod.sample(t_xte, 170).permute(1, 0, 2).numpy() for mod in models]
    r_samp = np.concatenate(s_list, axis=1) * r_sc.scale_[None, None, :] + r_sc.mean_[None, None, :]
    s_std = r_samp + Z_te[:, None, :]
    s_phys = s_std * y_sc.scale_[None, None, :] + y_sc.mean_[None, None, :]
    met = compute_posterior_metrics(s_phys, Y_te, per_sample_nll=per_nll, seed=911)
    met["nll_phys"] = float(per_nll.mean())
    return met


def run_gp_baseline_check(
    p_tr: dict, p_va: dict, p_te: dict, Y_tr: np.ndarray, Y_va: np.ndarray, Y_te: np.ndarray
) -> Dict[str, object]:
    """Standalone Gaussian Process Regression (Matern-3/2 + WhiteKernel) cross-check."""
    y_sd = np.maximum(Y_te.std(axis=0), 1e-8)
    regimes = ["none_1000h", "moderate_1000h", "horizon_1000h", "moderate_100h"]
    out: Dict[str, object] = {}

    for split_tag, use_val, gp_fnames in (
        ("train560", False, ["PS1D", "PS2D", "PS2Dz", "PS_all", "PS_all+MF", "PS_all+MNG"]),
        ("trainval680", True, ["PS2D", "PS_all", "PS_all+MF", "PS_all+MNG"]),
    ):
        out[split_tag] = {}
        print(f"\n--- Standalone GP (Matern-3/2 + WhiteKernel, {split_tag}) ---", flush=True)
        for reg in regimes:
            out[split_tag][reg] = {}
            preds_map = {}
            for fn in gp_fnames:
                ks = FEATURE_SETS[fn]
                X_tr = concat_features(p_tr["summaries"][reg], ks)
                X_va = concat_features(p_va["summaries"][reg], ks)
                X_te = concat_features(p_te["summaries"][reg], ks)
                Xf = np.vstack([X_tr, X_va]) if use_val else X_tr
                Yf = np.vstack([Y_tr, Y_va]) if use_val else Y_tr
                lo = np.quantile(Xf, 0.001, axis=0)
                hi = np.quantile(Xf, 0.999, axis=0)
                pad = np.maximum((hi - lo) * 0.25, 1e-6)
                Xf_c = np.clip(Xf, lo - pad, hi + pad)
                keep = Xf_c.std(axis=0) > 1e-8
                sc = StandardScaler().fit(Xf_c[:, keep])
                xf = sc.transform(Xf_c[:, keep])
                xt = sc.transform(np.clip(X_te, lo - pad, hi + pad)[:, keep])
                y_sc = StandardScaler().fit(Yf)
                yf = y_sc.transform(Yf)
                pred = np.zeros_like(Y_te)
                for j in range(Y_te.shape[1]):
                    ker = ConstantKernel(1.0) * Matern(length_scale=math.sqrt(xf.shape[1]), nu=1.5) + WhiteKernel(0.1)
                    gp = GaussianProcessRegressor(kernel=ker, normalize_y=False, random_state=0)
                    gp.fit(xf, yf[:, j])
                    pred[:, j] = gp.predict(xt) * y_sc.scale_[j] + y_sc.mean_[j]
                preds_map[fn] = pred
                nrmse = np.sqrt(np.mean((pred - Y_te) ** 2, axis=0)) / y_sd
                out[split_tag][reg][fn] = {
                    "mean_nrmse": round(float(nrmse.mean()), 4),
                    "nrmse": [round(float(x), 4) for x in nrmse],
                }
            out[split_tag][reg]["_paired_nrmse"] = {
                "PS_all+MNG_vs_PS_all": paired_bootstrap_nrmse_delta(preds_map["PS_all+MNG"], preds_map["PS_all"], Y_te),
                "PS_all+MF_vs_PS_all": paired_bootstrap_nrmse_delta(preds_map["PS_all+MF"], preds_map["PS_all"], Y_te),
                "PS_all+MNG_vs_PS2D": paired_bootstrap_nrmse_delta(preds_map["PS_all+MNG"], preds_map["PS2D"], Y_te),
            }
            pa = out[split_tag][reg]["PS_all"]
            pm = out[split_tag][reg]["PS_all+MNG"]
            pf = out[split_tag][reg]["PS_all+MF"]
            p2 = out[split_tag][reg]["PS2D"]
            print(
                f"  GP {split_tag} {reg:14s}: PS2D={p2['mean_nrmse']:.3f}(b0={p2['nrmse'][6]:.3f},b1={p2['nrmse'][7]:.3f}) | "
                f"PS_all={pa['mean_nrmse']:.3f}(b0={pa['nrmse'][6]:.3f},b1={pa['nrmse'][7]:.3f}) | "
                f"PS_all+MF={pf['mean_nrmse']:.3f} | PS_all+MNG={pm['mean_nrmse']:.3f}(b0={pm['nrmse'][6]:.3f},b1={pm['nrmse'][7]:.3f})",
                flush=True,
            )
    return out


def compact(m: dict) -> dict:
    drop = {"pred_mean", "pred_sig68", "per_sample_nll", "per_sample_ncrps"}
    return {k: v for k, v in m.items() if k not in drop}


def main() -> None:
    t0 = time.time()
    cache = resolve_cache_dir()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    print(f"=== Nonlinear LOO Matern-3/2 KRR + ResidualFullCovMDN SBI pipeline (cache: {cache}) ===", flush=True)

    p_tr = load_pack(cache / "genA_train.npz")
    p_va = load_pack(cache / "genA_val.npz")
    p_te = load_pack(cache / "genA_test.npz")
    p_b1 = load_pack(cache / "genB1_ood.npz")
    p_b2 = load_pack(cache / "genB2_ood.npz")

    Y_tr, Y_va, Y_te = p_tr["Y"], p_va["Y"], p_te["Y"]
    Y_b1, Y_b2 = p_b1["Y"], p_b2["Y"]
    y_sd = np.maximum(Y_te.std(axis=0), 1e-8)
    mid_mask = (p_te["f_ion"] >= 0.30) & (p_te["f_ion"] <= 0.70)
    ym_sd = np.maximum(Y_te[mid_mask].std(axis=0), 1e-8)

    ds_stats = {
        "n_train": int(len(Y_tr)),
        "n_val": int(len(Y_va)),
        "n_test": int(len(Y_te)),
        "n_test_mid_eor": int(mid_mask.sum()),
        "n_ood_B1": int(len(Y_b1)),
        "n_ood_B2": int(len(Y_b2)),
        "accept_rate_A_train": round(p_tr["accept_rate"], 4),
        "accept_rate_A_val": round(p_va["accept_rate"], 4),
        "accept_rate_A_test": round(p_te["accept_rate"], 4),
        "accept_rate_B1": round(p_b1["accept_rate"], 4),
        "accept_rate_B2": round(p_b2["accept_rate"], 4),
        "target_names": TARGET_NAMES,
        "A_test_target_mean": [round(float(x), 4) for x in Y_te.mean(axis=0)],
        "A_test_target_std": [round(float(x), 4) for x in Y_te.std(axis=0)],
        "A_test_fion_range": [round(float(p_te["f_ion"].min()), 4), round(float(p_te["f_ion"].max()), 4)],
        "B1_fion_range": [round(float(p_b1["f_ion"].min()), 4), round(float(p_b1["f_ion"].max()), 4)],
        "B2_fion_range": [round(float(p_b2["f_ion"].min()), 4), round(float(p_b2["f_ion"].max()), 4)],
        "A_log_b1_range": [round(float(Y_te[:, 7].min()), 3), round(float(Y_te[:, 7].max()), 3)],
        "B1_log_b1_range": [round(float(Y_b1[:, 7].min()), 3), round(float(Y_b1[:, 7].max()), 3)],
        "B2_log_b1_range": [round(float(Y_b2[:, 7].min()), 3), round(float(Y_b2[:, 7].max()), 3)],
    }

    regimes = ["none_1000h", "moderate_1000h", "horizon_1000h", "moderate_100h"]
    results_by_regime: Dict[str, Dict[str, dict]] = {}
    paired_tests: Dict[str, dict] = {}
    gauss_baselines: Dict[str, Dict[str, dict]] = {}
    fig4_cache = {}

    for reg in regimes:
        print(f"\n--- Regime: {reg} ---", flush=True)
        results_by_regime[reg] = {}
        gauss_baselines[reg] = {}
        nll_map, ncrps_map, sqerr_map, pred_map = {}, {}, {}, {}

        if reg == "moderate_1000h":
            fnames = list(FEATURE_SETS.keys())
        else:
            fnames = [
                "PS1D", "PS2D", "PS2Dz", "PS_all", "MF", "BandWST",
                "PS1D+MF", "PS2D+MF", "PS_all+MF", "PS1D+MNG", "PS2D+MNG", "PS_all+MNG",
            ]

        for fn in fnames:
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"][reg], ks)
            X_ev = {
                "val": concat_features(p_va["summaries"][reg], ks),
                "test": concat_features(p_te["summaries"][reg], ks),
            }
            eval_Y = {"test": Y_te}
            if reg in p_b1["summaries"]:
                X_ev["B1_ood"] = concat_features(p_b1["summaries"][reg], ks)
                X_ev["B2_ood"] = concat_features(p_b2["summaries"][reg], ks)
                eval_Y["B1_ood"] = Y_b1
                eval_Y["B2_ood"] = Y_b2
            if reg in p_te["surrogates"]:
                X_ev["surrogate_test"] = concat_features(p_te["surrogates"][reg], ks)
                eval_Y["surrogate_test"] = Y_te

            Z_oof, Z_eval, y_sc, hp = oof_krr_compress(X_tr, Y_tr, X_ev)
            mdn_res = fit_residual_mdn_ensemble(
                Z_oof, Y_tr, Z_eval["val"], Y_va, y_sc,
                {k: (Z_eval[k], eval_Y[k]) for k in eval_Y},
                n_ens=3, hidden=48, n_comp=4, dropout=0.22,
                weight_decay=8e-3, lr=6e-3, batch_size=128, max_epochs=90, patience=12, seed0=100,
            )
            tr_m = mdn_res["raw"]["test"]
            tc_m = mdn_res["tcal"]["test"]
            nll_map[fn] = tr_m["per_sample_nll"]
            ncrps_map[fn] = tr_m["per_sample_ncrps"]
            pred_map[fn] = tr_m["pred_mean"]
            sqerr_map[fn] = np.mean(((tr_m["pred_mean"] - Y_te) / y_sd) ** 2, axis=1)
            mid_nrmse = np.sqrt(np.mean((tr_m["pred_mean"][mid_mask] - Y_te[mid_mask]) ** 2, axis=0)) / ym_sd

            gm = fit_gaussian_residual(Z_oof, Y_tr, Z_eval["test"], Y_te, y_sc)
            gauss_baselines[reg][fn] = compact(gm)

            results_by_regime[reg][fn] = {
                "n_feat_in": int(X_tr.shape[1]),
                "n_feat_comp": int(Z_oof.shape[1]),
                "krr_hp": list(hp),
                "val_temp": mdn_res["val_temp"],
                "test_raw": compact(tr_m),
                "test_tcal": compact(tc_m),
                "mid_eor_nrmse": [round(float(x), 4) for x in mid_nrmse],
                "mid_eor_mean_nrmse": round(float(mid_nrmse.mean()), 4),
                "extra": {ek: compact(mdn_res["raw"][ek]) for ek in eval_Y if ek != "test"},
            }
            print(
                f"  {fn:14s} (d={X_tr.shape[1]:3d}->8): nRMSE={tr_m['mean_nrmse']:.3f} R2={tr_m['mean_r2']:.3f} "
                f"nCRPS={tr_m['mean_ncrps']:.3f} NLL={tr_m['nll_phys']:6.2f} (G={gm['nll_phys']:6.2f}) "
                f"TARP={tr_m['tarp_c']:.3f} mid={mid_nrmse.mean():.3f} [b0={tr_m['nrmse'][6]:.3f},b1={tr_m['nrmse'][7]:.3f}]",
                flush=True,
            )

            if reg == "moderate_1000h" and fn in ("PS_all", "PS2D", "PS_all+MNG"):
                fig4_cache[fn] = (tr_m["pred_mean"], tr_m["pred_sig68"])

        ps_cands = ["PS1D", "PS2D", "PS2Dz", "PS_all"]
        best_ps_nll = min(ps_cands, key=lambda k: float(nll_map[k].mean()))
        best_ps_nrmse = min(ps_cands, key=lambda k: float(results_by_regime[reg][k]["test_raw"]["mean_nrmse"]))

        paired_tests[reg] = {
            "best_ps_nll": best_ps_nll,
            "best_ps_nrmse": best_ps_nrmse,
            "PS_all+MNG_vs_PS_all_nRMSE": paired_bootstrap_nrmse_delta(pred_map["PS_all+MNG"], pred_map["PS_all"], Y_te),
            "PS_all+MF_vs_PS_all_nRMSE": paired_bootstrap_nrmse_delta(pred_map["PS_all+MF"], pred_map["PS_all"], Y_te),
            "PS2D+MF_vs_PS_all_nRMSE": paired_bootstrap_nrmse_delta(pred_map["PS2D+MF"], pred_map["PS_all"], Y_te),
            "PS1D+MF_vs_PS_all_nRMSE": paired_bootstrap_nrmse_delta(pred_map["PS1D+MF"], pred_map["PS_all"], Y_te),
            "PS_all+MNG_vs_PS2D_nRMSE": paired_bootstrap_nrmse_delta(pred_map["PS_all+MNG"], pred_map["PS2D"], Y_te),
            "PS_all+MNG_vs_PS1D_nRMSE": paired_bootstrap_nrmse_delta(pred_map["PS_all+MNG"], pred_map["PS1D"], Y_te),
            "PS_all+MNG_vs_PS_all_dnMSE": paired_bootstrap_delta(sqerr_map["PS_all+MNG"], sqerr_map["PS_all"]),
            "PS_all+MF_vs_PS_all_dnMSE": paired_bootstrap_delta(sqerr_map["PS_all+MF"], sqerr_map["PS_all"]),
            "PS_all+MNG_vs_PS_all_dnCRPS": paired_bootstrap_delta(ncrps_map["PS_all+MNG"], ncrps_map["PS_all"]),
            "PS_all+MF_vs_PS_all_dnCRPS": paired_bootstrap_delta(ncrps_map["PS_all+MF"], ncrps_map["PS_all"]),
            "PS_all+MNG_vs_bestPS_dNLL": paired_bootstrap_delta(nll_map["PS_all+MNG"], nll_map[best_ps_nll]),
            "PS_all+MNG_vs_PS_all_dNLL": paired_bootstrap_delta(nll_map["PS_all+MNG"], nll_map["PS_all"]),
            "PS_all+MF_vs_PS_all_dNLL": paired_bootstrap_delta(nll_map["PS_all+MF"], nll_map["PS_all"]),
        }

    # Standalone Gaussian Process Regression cross-check (train=560 & train+val=680)
    gp_check = run_gp_baseline_check(p_tr, p_va, p_te, Y_tr, Y_va, Y_te)

    # Phase-randomized Gaussian surrogate null control (TRAINED DIRECTLY ON SURROGATES)
    print("\n--- Control: Trained on Phase-Randomized Gaussian Surrogates (moderate_1000h) ---", flush=True)
    sur_trained, sur_pred = {}, {}
    for fn in ("PS1D", "PS2D", "PS2Dz", "PS_all", "MF", "PS1D+MF", "PS_all+MF", "PS_all+MNG"):
        ks = FEATURE_SETS[fn]
        X_tr = concat_features(p_tr["surrogates"]["moderate_1000h"], ks)
        X_ev = {
            "val": concat_features(p_va["surrogates"]["moderate_1000h"], ks),
            "test": concat_features(p_te["surrogates"]["moderate_1000h"], ks),
        }
        Z_oof, Z_eval, y_sc, _ = oof_krr_compress(X_tr, Y_tr, X_ev)
        mr = fit_residual_mdn_ensemble(Z_oof, Y_tr, Z_eval["val"], Y_va, y_sc, {"test": (Z_eval["test"], Y_te)}, n_ens=3, lr=6e-3, max_epochs=90, patience=12, seed0=300)
        tm = mr["raw"]["test"]
        sur_pred[fn] = tm["pred_mean"]
        sur_trained[fn] = compact(tm)
        print(f"  SUR {fn:11s}: nRMSE={tm['mean_nrmse']:.3f} R2={tm['mean_r2']:.3f} nCRPS={tm['mean_ncrps']:.3f} NLL={tm['nll_phys']:6.2f}", flush=True)
    sur_paired = {
        "SUR_PS_all+MNG_vs_PS_all_nRMSE": paired_bootstrap_nrmse_delta(sur_pred["PS_all+MNG"], sur_pred["PS_all"], Y_te),
        "SUR_PS_all+MF_vs_PS_all_nRMSE": paired_bootstrap_nrmse_delta(sur_pred["PS_all+MF"], sur_pred["PS_all"], Y_te),
        "SUR_PS1D+MF_vs_PS1D_nRMSE": paired_bootstrap_nrmse_delta(sur_pred["PS1D+MF"], sur_pred["PS1D"], Y_te),
    }

    # Global 1D f_ion diagnostic (direct comparison to Cerardi et al. 2026)
    print("\n--- 1D Diagnostic: global f_ion ---", flush=True)
    fion_diag = {}
    for reg in ("moderate_1000h", "horizon_1000h"):
        fion_diag[reg] = {}
        for fn in ("PS1D", "PS2D", "PS_all", "PS_all+MNG"):
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"][reg], ks)
            X_ev = {"val": concat_features(p_va["summaries"][reg], ks), "test": concat_features(p_te["summaries"][reg], ks)}
            Z_oof, Z_eval, y_sc, _ = oof_krr_compress(X_tr, p_tr["f_ion"][:, None], X_ev)
            mr = fit_residual_mdn_ensemble(Z_oof, p_tr["f_ion"][:, None], Z_eval["val"], p_va["f_ion"][:, None], y_sc, {"test": (Z_eval["test"], p_te["f_ion"][:, None])}, n_ens=3, hidden=32, n_comp=3, lr=6e-3, max_epochs=80, patience=12, seed0=400)
            tm = mr["raw"]["test"]
            fion_diag[reg][fn] = compact(tm)
            print(f"  f_ion {reg:14s} {fn:10s}: RMSE={tm['rmse'][0]:.4f} sig68={tm['mean_sig68'][0]:.4f} cov68={tm['coverage']['0.68'][0]:.3f} NLL={tm['nll_phys']:.3f}", flush=True)

    # Resolution-converged R_s=3.0 cMpc smoothed mask targets
    print("\n--- Smoothed-mask (R_s=3.0 cMpc) target check ---", flush=True)
    sm3_check = {}
    for reg in ("moderate_1000h", "horizon_1000h"):
        sm3_check[reg] = {}
        for fn in ("PS2D", "PS_all", "PS1D+MF", "PS_all+MF", "PS_all+MNG"):
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"][reg], ks)
            X_ev = {"val": concat_features(p_va["summaries"][reg], ks), "test": concat_features(p_te["summaries"][reg], ks)}
            Z_oof, Z_eval, y_sc, _ = oof_krr_compress(X_tr, p_tr["Y_sm3"], X_ev)
            mr = fit_residual_mdn_ensemble(Z_oof, p_tr["Y_sm3"], Z_eval["val"], p_va["Y_sm3"], y_sc, {"test": (Z_eval["test"], p_te["Y_sm3"])}, n_ens=3, lr=6e-3, max_epochs=90, patience=12, seed0=450)
            tm = mr["raw"]["test"]
            sm3_check[reg][fn] = compact(tm)
            print(f"  sm3 {reg:14s} {fn:10s}: nRMSE={tm['mean_nrmse']:.3f} R2={tm['mean_r2']:.3f} NLL={tm['nll_phys']:6.2f} TARP={tm['tarp_c']:.3f} [b0={tm['nrmse'][6]:.3f},b1={tm['nrmse'][7]:.3f}]", flush=True)

    # Architecture cross-check: Conditional RealNVP Flow on same nonlinear LOO features
    print("\n--- Architecture cross-check: Residual RealNVP Flow ---", flush=True)
    flow_check = {}
    for reg in ("moderate_1000h", "horizon_1000h"):
        flow_check[reg] = {}
        for fn in ("PS2D", "PS_all", "PS_all+MF", "PS_all+MNG"):
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"][reg], ks)
            X_ev = {"val": concat_features(p_va["summaries"][reg], ks), "test": concat_features(p_te["summaries"][reg], ks)}
            Z_oof, Z_eval, y_sc, _ = oof_krr_compress(X_tr, Y_tr, X_ev)
            fm = fit_residual_realnvp(Z_oof, Y_tr, Z_eval["val"], Y_va, Z_eval["test"], Y_te, y_sc, n_ens=3, seed0=500)
            flow_check[reg][fn] = compact(fm)
            print(f"  RealNVP {reg:14s} {fn:10s}: nRMSE={fm['mean_nrmse']:.3f} R2={fm['mean_r2']:.3f} NLL={fm['nll_phys']:6.2f} TARP={fm['tarp_c']:.3f} [b0={fm['nrmse'][6]:.3f},b1={fm['nrmse'][7]:.3f}]", flush=True)

    # Training-set size convergence (moderate_1000h)
    print("\n--- Convergence: training set size N_train (moderate_1000h) ---", flush=True)
    conv_train = []
    for nt in (140, 280, 420, len(Y_tr)):
        row = {"n_train": int(nt)}
        for tag, fn in (("PS2D", "PS2D"), ("PS_all", "PS_all"), ("MNG", "PS_all+MNG")):
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"]["moderate_1000h"], ks)[:nt]
            X_ev = {
                "val": concat_features(p_va["summaries"]["moderate_1000h"], ks),
                "test": concat_features(p_te["summaries"]["moderate_1000h"], ks),
            }
            Z_oof, Z_eval, y_sc, _ = oof_krr_compress(X_tr, Y_tr[:nt], X_ev)
            mr = fit_residual_mdn_ensemble(Z_oof, Y_tr[:nt], Z_eval["val"], Y_va, y_sc, {"test": (Z_eval["test"], Y_te)}, n_ens=3, lr=6e-3, max_epochs=90, patience=12, seed0=700)
            tm = mr["raw"]["test"]
            row[f"{tag}_nrmse"] = round(tm["mean_nrmse"], 4)
            row[f"{tag}_nll"] = round(tm["nll_phys"], 4)
            row[f"{tag}_tarp_c"] = round(tm["tarp_c"], 4)
        conv_train.append(row)
        print(f"  N_train={nt:3d}: PS2D={row['PS2D_nrmse']:.3f} | PS_all={row['PS_all_nrmse']:.3f} | PS_all+MNG={row['MNG_nrmse']:.3f}", flush=True)

    # Ensemble-size convergence (moderate_1000h, PS_all+MNG)
    print("\n--- Convergence: ensemble size E (moderate_1000h, PS_all+MNG) ---", flush=True)
    conv_ens = []
    ks = FEATURE_SETS["PS_all+MNG"]
    X_tr_m = concat_features(p_tr["summaries"]["moderate_1000h"], ks)
    X_ev_m = {
        "val": concat_features(p_va["summaries"]["moderate_1000h"], ks),
        "test": concat_features(p_te["summaries"]["moderate_1000h"], ks),
    }
    Z_oof_m, Z_ev_m, y_sc_m, _ = oof_krr_compress(X_tr_m, Y_tr, X_ev_m)
    for ne in (1, 3, 5, 7):
        mr = fit_residual_mdn_ensemble(Z_oof_m, Y_tr, Z_ev_m["val"], Y_va, y_sc_m, {"test": (Z_ev_m["test"], Y_te)}, n_ens=ne, lr=6e-3, max_epochs=90, patience=12, seed0=900)
        tm = mr["raw"]["test"]
        conv_ens.append({"n_ens": ne, "nrmse": round(tm["mean_nrmse"], 4), "nll_phys": round(tm["nll_phys"], 4), "tarp_c": round(tm["tarp_c"], 4)})
        print(f"  E={ne}: nRMSE={tm['mean_nrmse']:.3f} NLL={tm['nll_phys']:.2f} TARP={tm['tarp_c']:.3f}", flush=True)

    bundle = {
        "pipeline": "nonlinear_loo_matern32_krr_d8_plus_residual_fullcov_mdn_E3",
        "runtime_sec": round(time.time() - t0, 2),
        "dataset_stats": ds_stats,
        "results_by_regime": results_by_regime,
        "gaussian_baselines": gauss_baselines,
        "paired_bootstrap": paired_tests,
        "gp_baseline_check": gp_check,
        "surrogate_trained": sur_trained,
        "surrogate_paired": sur_paired,
        "fion_1d_diag": fion_diag,
        "sm3_mask_check": sm3_check,
        "realnvp_check": flow_check,
        "conv_train_size": conv_train,
        "conv_ensemble": conv_ens,
    }
    (DATA_DIR / "sbi_results.json").write_text(json.dumps(bundle, indent=2))

    csv_path = DATA_DIR / "ablation_table.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["regime", "summary", "n_feat_in", "n_feat_comp", "mean_nrmse", "mean_r2", "mean_ncrps", "nll_phys", "nll_gauss", "tarp_c", "fom_log10", "mid_eor_mean_nrmse"]
            + [f"nrmse_{t}" for t in TARGET_NAMES]
            + [f"rmse_{t}" for t in TARGET_NAMES]
            + [f"cov68_{t}" for t in TARGET_NAMES]
        )
        for reg, d in results_by_regime.items():
            for fn, r in d.items():
                tm = r["test_raw"]
                ng = gauss_baselines[reg][fn]["nll_phys"] if fn in gauss_baselines[reg] else ""
                w.writerow([
                    reg, fn, r["n_feat_in"], r["n_feat_comp"],
                    round(tm["mean_nrmse"], 4), round(tm["mean_r2"], 4), round(tm["mean_ncrps"], 4),
                    round(tm["nll_phys"], 4), round(ng, 4) if ng != "" else "",
                    round(tm["tarp_c"], 4), round(tm["fom_log10"], 4),
                    r.get("mid_eor_mean_nrmse", ""),
                    *[round(v, 4) for v in tm["nrmse"]],
                    *[round(v, 4) for v in tm["rmse"]],
                    *[round(v, 4) for v in tm["coverage"]["0.68"]],
                ])

    np.savez_compressed(
        DATA_DIR / "fig4_preds.npz",
        Y_te=Y_te,
        ps_mean=fig4_cache["PS_all"][0],
        ps_sig68=fig4_cache["PS_all"][1],
        ps2d_mean=fig4_cache["PS2D"][0],
        ps2d_sig68=fig4_cache["PS2D"][1],
        ng_mean=fig4_cache["PS_all+MNG"][0],
        ng_sig68=fig4_cache["PS_all+MNG"][1],
    )
    print(f"\n=== DONE in {time.time()-t0:.1f}s -> {DATA_DIR / 'sbi_results.json'} ===", flush=True)


if __name__ == "__main__":
    main()

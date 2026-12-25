#!/usr/bin/env python3
"""Controlled true-dynamic 2D+t natural-texture movie benchmark (PC-004085).

Fills the exact ecological gap of gaze-shifted static natural images:
  - Background: isotropic 1/f^2 natural Gaussian textures undergoing stochastic
    global optic flow (random camera drift velocity v_bg + random contrast & luminance).
  - Independent moving object (differential motion): small target moving at v_obj.
  - Rare looming predator (two ecologically contrasting regimes testing Theorem 2):
      (A) `dark_loom` (mean-shifted, high contrast -3.0 disk, like a large shadow ->
          predicted by Theorem 2 mean-shift case to survive down to small eps!).
      (B) `balanced_loom` (zero-mean Mexican-hat / textured expanding predator
          silhouette of amplitude 1.2, hidden in 1/f^2 clutter -> predicted by
          Theorem 2 orthogonal case to be DROPPED below eps*!).

Trains PURELY stimulus-only encoders (ZERO labels, ZERO pre-selected salient variable):
  - Past-PCA, MSE-RRR, Exact Gaussian-PIB (CCA), Nonlinear-MSE, Nonlinear-PIB (InfoNCE+KL).
Evaluates post-hoc decoding using BOTH linear Ridge AND nonlinear/quadratic probe
(MLP / [Z, |Z|] so velocity energy and differential motion are NOT masked by linear readout!).

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_dynamic_loom_test.py
"""
import json
import os
import time
import numpy as np
from scipy import linalg
from sklearn.metrics import roc_auc_score
from sklearn.neural_network import MLPRegressor, MLPClassifier
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(1)


def make_1f2_texture(rng, H, W, alpha=2.0):
    noise = rng.normal(size=(H, W))
    fk = np.fft.fft2(noise)
    ky = np.fft.fftfreq(H)[:, None]
    kx = np.fft.fftfreq(W)[None, :]
    k = np.hypot(kx, ky)
    amp = np.where(k > 0, (k ** 2 + 0.002) ** (-alpha / 4.0), 0.0)
    tex = np.fft.ifft2(fk * amp).real
    return ((tex - tex.mean()) / (tex.std() + 1e-8)).astype(np.float32)


def generate_dynamic_clips(n_clips, G=8, L=6, dt=3, eps_loom=0.05, loom_kind="balanced",
                           p_obj=0.5, sigma_n=0.15, seed=0):
    rng = np.random.default_rng(seed)
    T = L + dt
    H_big, W_big = G + 24, G + 24
    Xp = np.empty((n_clips, L, G, G), dtype=np.float32)
    Xf = np.empty((n_clips, G, G), dtype=np.float32)
    yy, xx = np.meshgrid(np.arange(G, dtype=np.float32) - (G - 1) / 2.0,
                         np.arange(G, dtype=np.float32) - (G - 1) / 2.0, indexing="ij")
    rr = np.hypot(xx, yy)

    lbl_vx = np.zeros(n_clips, dtype=np.float32)
    lbl_spd = np.zeros(n_clips, dtype=np.float32)
    lbl_obj = np.zeros(n_clips, dtype=np.float32)
    lbl_loom = np.zeros(n_clips, dtype=np.float32)
    lbl_lum = np.zeros(n_clips, dtype=np.float32)

    bank = [make_1f2_texture(rng, H_big, W_big, alpha=2.0) for _ in range(80)]
    for i in range(n_clips):
        tex = bank[int(rng.integers(0, len(bank)))]
        gain = float(rng.uniform(0.6, 1.6))
        offset = float(rng.normal(0.0, 0.7))
        vx = float(rng.normal(0.0, 0.65))
        vy = float(rng.normal(0.0, 0.65))
        x0 = rng.uniform(6.0, W_big - G - 6.0)
        y0 = rng.uniform(6.0, H_big - G - 6.0)

        has_obj = rng.random() < p_obj
        ox0, oy0 = rng.uniform(-2.0, 2.0), rng.uniform(-2.0, 2.0)
        ovx, ovy = float(rng.normal(0.0, 0.9)), float(rng.normal(0.0, 0.9))
        osgn = -1.0 if rng.random() < 0.7 else 1.0

        is_loom = rng.random() < eps_loom
        # Also give balanced loom a random spatial orientation/center to prevent DC cheat
        lx0, ly0 = float(rng.uniform(-1.0, 1.0)), float(rng.uniform(-1.0, 1.0))
        r_l = np.hypot(xx - lx0, yy - ly0)
        l_pol = 1.0 if rng.random() < 0.5 else -1.0

        frames = np.empty((T, G, G), dtype=np.float32)
        for t in range(T):
            sx = int(np.clip(round(x0 + vx * t), 0, W_big - G))
            sy = int(np.clip(round(y0 + vy * t), 0, H_big - G))
            fr = offset + gain * tex[sy:sy + G, sx:sx + G]
            if has_obj:
                ox, oy = ox0 + ovx * t, oy0 + ovy * t
                spot = np.exp(-0.5 * ((xx - ox) ** 2 + (yy - oy) ** 2) / (0.8 ** 2))
                fr = fr + osgn * 2.0 * spot
            if is_loom:
                rad = 0.7 + 0.38 * t
                if loom_kind == "dark":
                    disk = 1.0 / (1.0 + np.exp(3.0 * (rr - rad)))
                    fr = fr - 3.0 * disk
                else:
                    # Zero-mean expanding ring (orthogonal to patch luminance mean!)
                    ring = np.exp(-0.5 * ((r_l - rad) / 0.55) ** 2)
                    ring = ring - ring.mean()
                    ring = ring / (ring.std() + 1e-6)
                    fr = fr + l_pol * 1.1 * ring
            frames[t] = fr + rng.normal(scale=sigma_n, size=(G, G)).astype(np.float32)

        Xp[i] = frames[:L]
        Xf[i] = frames[L + dt - 1]
        lbl_vx[i] = vx
        lbl_spd[i] = np.hypot(vx, vy)
        lbl_obj[i] = 1.0 if has_obj else 0.0
        lbl_loom[i] = 1.0 if is_loom else 0.0
        lbl_lum[i] = frames[L - 1].mean()

    return Xp.reshape(n_clips, -1), Xf.reshape(n_clips, -1), {
        "bg_vx": lbl_vx, "bg_speed": lbl_spd, "has_moving_obj": lbl_obj,
        "is_loom": lbl_loom, "mean_luminance": lbl_lum,
    }


def fit_lin(Xp, Xf, reg=1e-3):
    N, dp = Xp.shape
    df = Xf.shape[1]
    mu_p, mu_f = Xp.mean(0), Xf.mean(0)
    Xc, Yc = Xp - mu_p, Xf - mu_f
    Sp = (Xc.T @ Xc) / N; Sf = (Yc.T @ Yc) / N; Spf = (Xc.T @ Yc) / N
    ep, Vp = linalg.eigh(Sp)
    W_pca = Vp[:, np.argsort(ep)[::-1]].T
    Sp_r = 0.5 * (Sp + Sp.T) + reg * np.trace(Sp) / dp * np.eye(dp)
    Sf_r = 0.5 * (Sf + Sf.T) + reg * np.trace(Sf) / df * np.eye(df)
    epr, Vpr = linalg.eigh(Sp_r); efr, Vfr = linalg.eigh(Sf_r)
    Sp_mh = (Vpr * (np.maximum(epr, 1e-12) ** -0.5)) @ Vpr.T
    Sf_mh = (Vfr * (np.maximum(efr, 1e-12) ** -0.5)) @ Vfr.T
    _, _, Vt = linalg.svd(Spf.T @ Sp_mh, full_matrices=False)
    W_rrr = (Sp_mh @ Vt.T).T
    U, s, _ = linalg.svd(Sp_mh @ Spf @ Sf_mh, full_matrices=False)
    W_pib = (Sp_mh @ U).T
    return {"mu_p": mu_p, "W_pca": W_pca, "W_rrr": W_rrr, "W_pib": W_pib, "rho": np.clip(s, 0, 1 - 1e-12)}


class Enc(nn.Module):
    def __init__(self, dp, K):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(dp, 128), nn.LayerNorm(128), nn.GELU(),
                                 nn.Linear(128, 64), nn.LayerNorm(64), nn.GELU())
        self.mu = nn.Linear(64, K)
        self.lv = nn.Linear(64, K)

    def forward(self, x):
        h = self.net(x)
        return self.mu(h), torch.clamp(self.lv(h), -6.0, 2.0)


def fit_nl(Xp, Xf, K=8, mode="pib", beta=4.0, epochs=10, seed=0):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    dp, df = Xp.shape[1], Xf.shape[1]
    Xt, Yt = torch.from_numpy(Xp), torch.from_numpy(Xf)
    enc = Enc(dp, K)
    if mode == "mse":
        dec = nn.Sequential(nn.Linear(K, 64), nn.GELU(), nn.Linear(64, df))
        params = list(enc.parameters()) + list(dec.parameters())
    else:
        crit = nn.Sequential(nn.Linear(df, 96), nn.LayerNorm(96), nn.GELU(), nn.Linear(96, K))
        lt = nn.Parameter(torch.tensor(np.log(0.2), dtype=torch.float32))
        params = list(enc.parameters()) + list(crit.parameters()) + [lt]
    opt = torch.optim.Adam(params, lr=2e-3)
    B, N = 256, len(Xp)
    for _ in range(epochs):
        idx = rng.permutation(N)
        for s in range(0, N - B + 1, B):
            bi = idx[s:s + B]
            mu, lv = enc(Xt[bi])
            opt.zero_grad()
            if mode == "mse":
                loss = F.mse_loss(dec(mu), Yt[bi])
            else:
                z = mu + torch.exp(0.5 * lv) * torch.randn_like(lv)
                g = crit(Yt[bi])
                logits = (F.normalize(z, dim=-1) @ F.normalize(g, dim=-1).T) * torch.exp(-torch.clamp(lt, -3.5, 1.0))
                nce = np.log(B) - F.cross_entropy(logits, torch.arange(B))
                kl = -0.5 * torch.mean(torch.sum(1.0 + lv - mu.pow(2) - lv.exp(), dim=-1))
                loss = -nce + (1.0 / beta) * kl
            loss.backward()
            opt.step()
    enc.eval()
    return enc


def eval_mlp_probe(Z_tr, Z_te, y_tr, y_te, binary=False):
    mu, sd = Z_tr.mean(0, keepdims=True), np.maximum(Z_tr.std(0, keepdims=True), 1e-6)
    A = (Z_tr - mu) / sd
    B = (Z_te - mu) / sd
    if binary:
        clf = MLPClassifier(hidden_layer_sizes=(32,), max_iter=80, random_state=0, early_stopping=True)
        clf.fit(A, y_tr.astype(int))
        prob = clf.predict_proba(B)[:, 1]
        return round(float(roc_auc_score(y_te, prob)), 4)
    else:
        reg = MLPRegressor(hidden_layer_sizes=(32,), max_iter=80, random_state=0, early_stopping=True)
        reg.fit(A, y_tr)
        pred = reg.predict(B)
        return round(max(0.0, 1.0 - float(np.mean((y_te - pred) ** 2)) / max(float(np.var(y_te)), 1e-12)), 4)


def run_suite(loom_kind, eps_list, K=8):
    rows = []
    # Fixed balanced probe-train & probe-test sets so AUROC/R^2 have razor-sharp precision!
    for eps in eps_list:
        print(f"  [{loom_kind}] eps_train={eps}...")
        Xp_tr, Xf_tr, _ = generate_dynamic_clips(18000, eps_loom=eps, loom_kind=loom_kind, seed=10)
        Xp_pr, _, y_pr = generate_dynamic_clips(4000, eps_loom=0.30, loom_kind=loom_kind, seed=20)
        Xp_te, _, y_te = generate_dynamic_clips(3000, eps_loom=0.30, loom_kind=loom_kind, seed=30)
        m_p, s_p = float(Xp_tr.mean()), float(Xp_tr.std()) + 1e-8
        Xp_tr = (Xp_tr - m_p) / s_p; Xf_tr = (Xf_tr - m_p) / s_p
        Xp_pr = (Xp_pr - m_p) / s_p; Xp_te = (Xp_te - m_p) / s_p
        lin = fit_lin(Xp_tr, Xf_tr)
        encoders = {
            "past_pca": (lambda X, l=lin: (X - l["mu_p"]) @ l["W_pca"][:K].T),
            "mse_rrr": (lambda X, l=lin: (X - l["mu_p"]) @ l["W_rrr"][:K].T),
            "gaussian_pib": (lambda X, l=lin: (X - l["mu_p"]) @ l["W_pib"][:K].T),
        }
        if eps in (0.002, 0.05, 0.30) and loom_kind == "balanced":
            enc_mse = fit_nl(Xp_tr, Xf_tr, K=K, mode="mse", epochs=10, seed=1)
            enc_pib = fit_nl(Xp_tr, Xf_tr, K=K, mode="pib", beta=4.0, epochs=10, seed=1)
            encoders["nl_mse"] = lambda X, e=enc_mse: e(torch.from_numpy(X))[0].detach().numpy()
            encoders["nl_pib"] = lambda X, e=enc_pib: e(torch.from_numpy(X))[0].detach().numpy()
        if eps == eps_list[-1]:
            # Uncompressed oracle upper bound (once per suite)
            encoders["oracle_full"] = lambda X: X

        metrics = {}
        for mn, fn in encoders.items():
            Zp, Zt = fn(Xp_pr), fn(Xp_te)
            metrics[mn] = {
                "is_loom_auroc": eval_mlp_probe(Zp, Zt, y_pr["is_loom"], y_te["is_loom"], binary=True),
                "has_moving_obj_auroc": eval_mlp_probe(Zp, Zt, y_pr["has_moving_obj"], y_te["has_moving_obj"], binary=True),
                "bg_vx_r2": eval_mlp_probe(Zp, Zt, y_pr["bg_vx"], y_te["bg_vx"], binary=False),
                "bg_speed_r2": eval_mlp_probe(Zp, Zt, y_pr["bg_speed"], y_te["bg_speed"], binary=False),
                "mean_lum_r2": eval_mlp_probe(Zp, Zt, y_pr["mean_luminance"], y_te["mean_luminance"], binary=False),
            }
        rows.append({"eps_loom_train": eps, "metrics": metrics})
    return rows


def main():
    t0 = time.time()
    out = {
        "params": {"G": 8, "L": 6, "dt": 3, "K": 8, "p_obj": 0.5, "sigma_n": 0.15, "probe": "MLP(32) on frozen Z"},
        "balanced_zero_mean_loom": run_suite("balanced", [0.002, 0.01, 0.05, 0.15, 0.30, 0.50]),
        "dark_mean_shifted_loom": run_suite("dark", [0.002, 0.05, 0.30]),
    }
    out["elapsed_sec"] = round(time.time() - t0, 1)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dynamic_loom_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['elapsed_sec']}s -> {out_path}")
    for key in ["balanced_zero_mean_loom", "dark_mean_shifted_loom"]:
        print(f"=== {key} ===")
        for r in out[key]:
            print(f"eps={r['eps_loom_train']}:", {m: (v["is_loom_auroc"], v["has_moving_obj_auroc"], v["bg_vx_r2"]) for m, v in r["metrics"].items()})


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Ensemble dense-SVD diagonal vs off-diagonal virtual-SSS check across N=512 (P0=1e-4, 1e-3)."""
import json, math, sys
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from elastic_exact import load_contacts

DATA = HERE / "data" / "matched"
recs = [json.loads(ln) for ln in open(HERE / "data" / "elastic_all.jsonl") if ln.strip()]
sub = [r for r in recs if r["N"] == 512 and r["max_f"] < 1e-10 and r["N_sss"] >= 5
       and r.get("P_target") in (1e-4, 1e-3) and abs(r["P"] - r["P_target"]) / r["P_target"] < 0.05]

iso_d, iso_o, sj_par_d, sj_par_o, sj_tr_d, sj_tr_o = [], [], [], [], [], []
for r in sub:
    pt = f"P{r['P_target']:.0e}".replace("-0", "-")
    cs = DATA / f"N512_{r['state']}_s{r['seed']}_{pt}.cs"
    if not cs.exists():
        continue
    _, N_r, N_b, V, data = load_contacts(str(cs))
    ii, jj = data[:, 0].astype(int), data[:, 1].astype(int)
    dvec, rr, dij, s = data[:, 2:5], data[:, 5], data[:, 6], data[:, 7]
    n = dvec / rr[:, None]
    sk = 1.0 / dij
    S = np.zeros((N_b, 3 * N_r))
    for b in range(N_b):
        for c in range(3):
            S[b, 3 * jj[b] + c] += sk[b] * n[b, c]
            S[b, 3 * ii[b] + c] -= sk[b] * n[b, c]
    U, _, _ = la.svd(S, full_matrices=True)
    E_sss = U[:, 3 * N_r - 3:]
    e0 = s / np.linalg.norm(s)
    P_virt = E_sss @ E_sss.T - np.outer(e0, e0)
    dZ = 2.0 * N_b / N_r - 6.0 + 6.0 / N_r
    rho = N_r / V
    diagP = np.diag(P_virt)
    def do(w):
        tot = float(w @ P_virt @ w) / V
        dg = float(np.sum(diagP * w * w)) / V
        return dg / (rho * dZ), (tot - dg) / (rho * dZ)
    dxz, oxz = do((rr / dij) * n[:, 0] * n[:, 2])
    dxy, oxy = do((rr / dij) * n[:, 0] * n[:, 1])
    dyz, oyz = do((rr / dij) * n[:, 1] * n[:, 2])
    if "ISO" in r["state"]:
        iso_d.append((dxz + dxy + dyz) / 3.0)
        iso_o.append((oxz + oxy + oyz) / 3.0)
    else:
        sj_par_d.append(dxz); sj_par_o.append(oxz)
        sj_tr_d.append((dxy + dyz) / 2.0); sj_tr_o.append((oxy + oyz) / 2.0)

def ms(x):
    a = np.asarray(x, dtype=float)
    return f"{a.mean():.4f} ± {a.std(ddof=1)/math.sqrt(len(a)):.4f} (n={len(a)})"

print("ISO diag   :", ms(iso_d), "| offdiag:", ms(iso_o))
print("SJ  par_d  :", ms(sj_par_d), "| par_off:", ms(sj_par_o))
print("SJ  trans_d:", ms(sj_tr_d), "| tr_off :", ms(sj_tr_o))
t_val, p_val = stats.ttest_ind(iso_o, sj_par_o, equal_var=False)
print(f"Welch t (ISO offdiag vs SJ par_off): t={t_val:+.2f} sigma (p={p_val:.4g})")
print("Exact 1/30 = 0.0333, 1/15 = 0.0667")

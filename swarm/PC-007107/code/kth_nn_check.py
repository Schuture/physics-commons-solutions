"""
Higher-order k-th nearest-neighbor (k = 1, 2, 3) and inner/outer radial-shell diagnostic
for PC-007107, distinguishing pairwise (k=1) from multi-member / large-scale (k=2, 3)
clustering in the persistent faint (M_V > -8) non-LMC-core residual against Iso_exactR,
VPOS_spatial, and the independent Tan et al. (2025, arXiv:2509.12313) SF_T25_pop null.

Runs purely on numpy, scipy, pandas, numba (~35 s on 2 CPU cores).
"""
import os
import sys
import json
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(BASE_DIR, 'data')
RES_DIR = os.path.join(BASE_DIR, 'results')
sys.path.insert(0, CODE_DIR)

from coords_and_data import load_mw_catalog, X_SUN_GALCEN
from clustering_nulls import (
    R_GC_TO_GAL, _sample_directions_masked, calibrate_watson_kappa, evaluate_obs_vs_null
)
from tan25_selection import Tan25SelectionTable


def eval_kth_nn(coords, null_pts, ks=(1, 2, 3)):
    """Exact leave-one-out mean P-value and one-sided empirical p-value for k-th NN distances."""
    N = len(coords)
    M = len(null_pts)
    d_obs = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
    np.fill_diagonal(d_obs, np.inf)
    obs_sorted = np.sort(d_obs, axis=1)

    max_k = max(ks)
    null_k = {k: np.empty((M, N), dtype=np.float64) for k in ks}
    chunk = 500
    idx_d = np.arange(N)
    for m0 in range(0, M, chunk):
        m1 = min(M, m0 + chunk)
        pts = null_pts[m0:m1]
        dm = np.linalg.norm(pts[:, :, None, :] - pts[:, None, :, :], axis=3)
        dm[:, idx_d, idx_d] = np.inf
        part = np.partition(dm, max_k, axis=2)
        s_top = np.sort(part[:, :, :max_k], axis=2)
        for k in ks:
            null_k[k][m0:m1] = s_top[:, :, k - 1]

    out = {}
    for k in ks:
        nk_s = np.sort(null_k[k], axis=0)
        obs_dk = obs_sorted[:, k - 1]
        p_obs = np.array([np.searchsorted(nk_s[:, i], obs_dk[i], side='left') / float(M) for i in range(N)])
        p_nul = np.empty((M, N), dtype=np.float64)
        for i in range(N):
            p_nul[:, i] = np.searchsorted(nk_s[:, i], null_k[k][:, i], side='left') / float(M - 1)
        mp_o = float(p_obs.mean())
        mp_n = p_nul.mean(axis=1)
        p_emp = float((np.sum(mp_n <= mp_o) + 1) / (M + 1))
        out[f'k{k}'] = {'mean_p': mp_o, 'p_emp': p_emp}
    return out


def main(M=20000):
    df56 = load_mw_catalog(os.path.join(DATA_DIR, 'dwarf_mw_lvdb_v1.1.3.csv'))
    df55 = df56[df56['has_6d']].reset_index(drop=True)
    with open(os.path.join(RES_DIR, 'full_results.json')) as f:
        full = json.load(f)
    lmc_core = set(full['part2_decomposition']['lmc_sets']['core'])
    lmc_ext = set(full['part2_decomposition']['lmc_sets']['ext'])
    t25 = Tan25SelectionTable(os.path.join(DATA_DIR, 'tan25_selection_nside64.npz'))

    res = {'M': M, 'kth_nn': {}, 'radial_shells_faint_nonlmc_core': {}}
    print(f"=== k-TH NEAREST NEIGHBOR (k=1, 2, 3) DIAGNOSTIC (M={M}) ===")
    for lbl, sub in [
        ('Full_55', df55),
        ('NonLMC_core_45', df55[~df55['key'].isin(lmc_core)].reset_index(drop=True)),
        ('Faint_nonLMC_core_33', df55[(df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_core))].reset_index(drop=True)),
        ('Faint_nonLMC_ext_29', df55[(df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_ext))].reset_index(drop=True)),
        ('DELVE_Faint_nonLMC_26', df55[(df55['key'].isin(t25.delve_census_keys)) & (df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_core))].reset_index(drop=True)),
    ]:
        c = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        r = np.linalg.norm(c, axis=1)
        rmat = np.broadcast_to(r[None, :], (M, len(sub))).copy()
        ni = _sample_directions_masked(rmat, 15.0, 2, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 401)
        kv, _, _, bv = calibrate_watson_kappa(c, 15.0, 2, seed=402)
        nv = _sample_directions_masked(rmat, 15.0, 2, kv, bv, X_SUN_GALCEN, R_GC_TO_GAL, 403)
        ns = t25.sample_sky(sub, 'pop', M=M, seed=404)
        res['kth_nn'][lbl] = {
            'N': len(sub),
            'Iso_exactR': eval_kth_nn(c, ni),
            'VPOS_spatial': eval_kth_nn(c, nv),
            'SF_T25_pop': eval_kth_nn(c, ns),
        }
        print(f"  [{lbl} (N={len(sub)})]")
        for nm in ('Iso_exactR', 'VPOS_spatial', 'SF_T25_pop'):
            d = res['kth_nn'][lbl][nm]
            print(f"    {nm:13s}: k=1 mP={d['k1']['mean_p']:.3f} (p={d['k1']['p_emp']:.4f}) | "
                  f"k=2 mP={d['k2']['mean_p']:.3f} (p={d['k2']['p_emp']:.4f}) | "
                  f"k=3 mP={d['k3']['mean_p']:.3f} (p={d['k3']['p_emp']:.4f})")

    print(f"\n=== RADIAL-SHELL DIAGNOSTIC ON FAINT NON-LMC-CORE (M={M}) ===")
    f33 = df55[(df55['M_V'] > -8.0) & (~df55['key'].isin(lmc_core))].reset_index(drop=True)
    for rlbl, mask in [
        ('r_le_100kpc', f33['d_gc_calc'] <= 100.0),
        ('r_le_150kpc', f33['d_gc_calc'] <= 150.0),
        ('r_gt_80kpc',  f33['d_gc_calc'] > 80.0),
        ('r_le_350kpc', f33['d_gc_calc'] <= 350.0),
    ]:
        sub = f33[mask].reset_index(drop=True)
        c = sub[['X', 'Y', 'Z']].values.astype(np.float64)
        r = np.linalg.norm(c, axis=1)
        ni = _sample_directions_masked(np.broadcast_to(r[None, :], (M, len(sub))).copy(), 15.0, 2, 0.0, np.eye(3), X_SUN_GALCEN, R_GC_TO_GAL, 501)
        ns = t25.sample_sky(sub, 'pop', M=M, seed=502)
        ei = evaluate_obs_vs_null(c, ni)['self_calibrated']
        es = evaluate_obs_vs_null(c, ns)['self_calibrated']
        res['radial_shells_faint_nonlmc_core'][rlbl] = {
            'N': len(sub),
            'Iso_exactR': {'mean_p': ei['mean_p']['obs'], 'p_mP': ei['mean_p']['p_emp'], 'p_lnD': ei['mean_ln_d']['p_emp']},
            'SF_T25_pop': {'mean_p': es['mean_p']['obs'], 'p_mP': es['mean_p']['p_emp'], 'p_lnD': es['mean_ln_d']['p_emp']},
        }
        print(f"  {rlbl:14s} (N={len(sub):2d}): Iso mP={ei['mean_p']['obs']:.3f} (p={ei['mean_p']['p_emp']:.4f}) | "
              f"SF_pop mP={es['mean_p']['obs']:.3f} (p={es['mean_p']['p_emp']:.4f}, p_lnD={es['mean_ln_d']['p_emp']:.4f})")

    out_path = os.path.join(RES_DIR, 'kth_nn_check.json')
    with open(out_path, 'w') as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == '__main__':
    main(M=20000)

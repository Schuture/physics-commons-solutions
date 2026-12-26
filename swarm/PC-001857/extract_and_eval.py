#!/usr/bin/env python3
"""Unloaded neighborhood predictors, independent configuration splits and AQS labels.

The two static feature views are computed from .cfg only. Outcomes and the
eligibility masks for conditional tests come from .lbl. See solution.md.
"""
import argparse
import os
import struct
from pathlib import Path
from functools import lru_cache

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd
from scipy.spatial import Voronoi, cKDTree
from scipy.stats import spearmanr, rankdata
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.neural_network import MLPClassifier
from generate import manifest


def load_cfg(path):
    with open(path, "rb") as f:
        N, mtype, L, gamma = struct.unpack("<iidd", f.read(24))
        x, y, sigma = np.frombuffer(f.read(24*N), "<f8").reshape(3, N)
        types = np.frombuffer(f.read(4*N), "<i4").reshape(N)
        if gamma != 0 or f.read(1):
            raise ValueError(f"invalid unloaded geometry in {path}")
    return dict(N=N, mtype=mtype, L=L, gamma=gamma, x=x, y=y, sigma=sigma, type=types)


def load_lbl(path):
    """First-event arrays are all NaN for a sign with nd=0. Never replace them."""
    with open(path, "rb") as f:
        N, = struct.unpack("<i", f.read(4))
        key = "u0 P0 G_init gd1_p ds1_p du1_p gd1_m ds1_m du1_m nd_p nd_m".split()
        result = dict(zip(key, struct.unpack("<9d2i", f.read(80))))
        for kind in ("drop1", "tot1", "cum3", "fixed", "cycle1"):
            for sign in ("p", "m"):
                a = np.frombuffer(f.read(8*N), "<f8").reshape(N)
                missing = kind in ("drop1", "tot1", "cycle1") and result["nd_"+sign] == 0
                if not (np.isnan(a).all() if missing else (np.isfinite(a).all() and a.min() >= 0)):
                    raise ValueError(f"invalid {kind}/{sign} field in {path}")
                result[f"d2_{kind}_{sign}"] = a
        result["sxy0"], result["fmax0"] = struct.unpack("<dd", f.read(16))
        if f.read(1):
            raise ValueError(f"invalid label size in {path}")
    return dict(N=N, **result)


def estimate_r1_from_gr(cfg):
    """First peak r_1 of g(r) from unloaded coordinates ONLY (no species/radii)."""
    N, L = cfg["N"], cfg["L"]
    a0 = L / np.sqrt(N)
    pts = np.column_stack([cfg["x"] % L, cfg["y"] % L])
    tree = cKDTree(pts, boxsize=L)
    pairs = tree.query_pairs(2.0 * a0, output_type="ndarray")
    dx = pts[pairs[:, 1], 0] - pts[pairs[:, 0], 0]
    dy = pts[pairs[:, 1], 1] - pts[pairs[:, 0], 1]
    dx -= L * np.round(dx / L)
    dy -= L * np.round(dy / L)
    rs = np.hypot(dx, dy)
    bins = np.linspace(0.45 * a0, 1.85 * a0, 71)
    hist, edges = np.histogram(rs, bins=bins)
    rc = 0.5 * (edges[:-1] + edges[1:])
    gr = hist / (rc + 1e-12)
    mask = (rc >= 0.55 * a0) & (rc <= 1.35 * a0)
    # Smooth slightly with [0.25, 0.5, 0.25]
    gr_s = np.convolve(gr, [0.25, 0.5, 0.25], mode="same")
    ipk = int(np.argmax(np.where(mask, gr_s, -1.0)))
    r1 = rc[ipk]
    if 0 < ipk < len(rc) - 1:
        y0, y1, y2 = gr_s[ipk - 1], gr_s[ipk], gr_s[ipk + 1]
        den = (y0 - 2 * y1 + y2)
        if abs(den) > 1e-12:
            r1 = rc[ipk] + 0.5 * (y0 - y2) / den * (rc[1] - rc[0])
    return float(np.clip(r1, 0.55 * a0, 1.35 * a0))


class Groups:
    """Segment reductions and circular successor within each sorted neighborhood."""
    def __init__(self, i, n):
        self.i = i
        self.count = np.bincount(i, minlength=n)
        if self.count.min() < 3 or np.any(np.diff(i) < 0):
            raise ValueError("invalid neighborhood")
        self.first = self.count.cumsum() - self.count
        self.next = np.arange(1, len(i) + 1)
        self.next[self.first + self.count - 1] = self.first

    def sum(self, v):
        return np.add.reduceat(v, self.first)

    def mean(self, v):
        return self.sum(v) / self.count

    def std(self, v):
        return np.sqrt(self.mean((v - self.mean(v)[self.i])**2))

    def low(self, v):
        return np.minimum.reduceat(v, self.first)

    def high(self, v):
        return np.maximum.reduceat(v, self.first)


def geometry(cfg, include_rad_aware):
    """Same descriptors as the original extraction, vectorized over ridges and cells."""
    n, L = cfg["N"], cfg["L"]
    pts = np.column_stack([cfg["x"] % L, cfg["y"] % L])
    tiles = np.vstack([pts + [a, b] for a in (0., -L, L) for b in (0., -L, L)])
    vor = Voronoi(tiles)
    reg = [vor.regions[j] for j in vor.point_region[:n]]
    vi = np.repeat(np.arange(n), [len(v) for v in reg])
    vj = np.concatenate(reg)
    if vj.min() < 0:
        raise ValueError("unbounded periodic Voronoi cell")
    vx, vy = (vor.vertices[vj] - pts[vi]).T
    order = np.lexsort((np.arctan2(vy, vx), vi))
    vg = Groups(vi, n)
    x, y = vx[order], vy[order]
    x1, y1 = x[vg.next], y[vg.next]
    cross = x*y1 - x1*y
    A2 = vg.sum(cross)
    area = A2 / 2
    if area.min() <= 0 or abs(area.sum()/L**2 - 1.) > 1.e-10:
        raise ValueError("bad periodic tessellation")
    perimeter = vg.sum(np.hypot(x1-x, y1-y))
    cx = vg.sum((x+x1)*cross)/(3*A2)
    cy = vg.sum((y+y1)*cross)/(3*A2)
    cxx = vg.sum((x*x+x*x1+x1*x1)*cross)/(6*A2) - cx*cx
    cyy = vg.sum((y*y+y*y1+y1*y1)*cross)/(6*A2) - cy*cy
    cxy = vg.sum((x*y1+2*x*y+2*x1*y1+x1*y)*cross)/(12*A2) - cx*cy
    tr = np.maximum(cxx + cyy, 1.e-14)
    vr = np.hypot(x, y)

    # Orient each Voronoi ridge toward a neighbor of a central image.
    ridges = vor.ridge_points
    i, side = np.where(ridges < n)
    u, v = ridges[i, side], ridges[i, 1-side]
    rv = np.asarray(vor.ridge_vertices)[i]
    a, b = (vor.vertices[rv[:, 0]]-vor.vertices[rv[:, 1]]).T
    edge = np.hypot(a, b)
    dx, dy = (tiles[v] - pts[u]).T
    ang = np.arctan2(dy, dx)
    order = np.lexsort((ang, u))
    i, j, dx, dy, edge, ang = (w[order] for w in (u, v % n, dx, dy, edge, ang))
    g = Groups(i, n)
    k = g.next
    z = g.count.astype(float)
    d = np.hypot(dx, dy)
    weights = edge / g.sum(edge)[i]
    em = g.mean(edge) + 1.e-12
    dm, sd = g.mean(d), g.std(d)
    psi = {m: g.sum(weights*np.exp(1j*m*ang)) for m in (2,4,5,6,7,8,10,12)}
    gaps = (ang[k] - ang) % (2*np.pi)
    prob = np.clip(gaps / (2*np.pi), 1.e-12, 1.)
    qxx = g.mean((dx/d)**2)-.5
    qxy = g.mean((dx/d)*(dy/d))
    # Triangles incident on i. "pers" fields below are local radius differences,
    # not persistence intervals from a homology computation.
    def angle(a, b, c):
        return np.arccos(np.clip((a*a+b*b-c*c)/(2*a*b), -1., 1.))
    c = np.hypot(dx[k]-dx, dy[k]-dy)
    theta_i, theta_j, theta_k = angle(d,d[k],c), angle(d[k],c,d), angle(d,c,d[k])
    hi = np.maximum.reduce([theta_i, theta_j, theta_k])
    lo = np.minimum.reduce([theta_i, theta_j, theta_k])
    a_rel = area / (L*L/n)
    dref = dm + 1.e-12
    feats = dict(
        vor_area=a_rel, vor_log_area=np.log(a_rel), vor_circ=4*np.pi*area/perimeter**2,
        vor_z=z, vor_edge_cv=g.std(edge)/em, vor_edge_min=g.low(edge)/em,
        vor_edge_max=g.high(edge)/em, vor_cent_off=np.hypot(cx,cy)/np.sqrt(area),
        vor_max_vr=vg.high(vr), vor_min_vr=vg.low(vr), vor_vr_cv=vg.std(vr)/vg.mean(vr),
        vor_aniso=np.hypot(cxx-cyy, 2*cxy)/tr,
        **{f"boo_psi{m}": abs(psi[m]) for m in (4,5,6,7,8,10,12)},
        boo_q6_coh=g.mean((psi[6][i]*np.conj(psi[6][j])).real),
        boo_psi6_diff=abs(psi[6])-g.mean(abs(psi[6][j])),
        boo_max_dth=g.high(gaps), boo_std_dth=g.std(gaps),
        boo_ang_ent=-g.sum(prob*np.log(prob)), boo_Q_mag=np.hypot(qxx,qxy),
        topo_alpha_maxR=vg.high(vr), topo_alpha_minR=vg.low(vr),
        topo_alpha_pers_max=vg.high(vr)-g.low(d)/2,
        topo_alpha_pers_mean=vg.mean(vr)-dm/2, topo_alpha_aspect=vg.high(vr)/dm,
        topo_tri_min_ang=g.low(lo), topo_tri_max_ang=g.high(hi),
        topo_tri_obtuse=g.mean((hi>np.pi/2).astype(float)),
        topo_bond_cv=sd/dref, topo_bond_skew=g.mean(((d-dref[i])/np.maximum(sd[i],1.e-12))**3),
        topo_nbr_area_diff=abs(a_rel-g.mean(a_rel[j])), topo_nbr_z_diff=z-g.mean(z[j]),
        ori_vor_xy=2*cxy/tr, ori_Q_xy=qxy, ori_sin4=psi[4].imag, ori_cos4=psi[4].real,
        ori_sin2=psi[2].imag, ori_cos2=psi[2].real)
    if include_rad_aware:
        sigma = cfg["sigma"]
        s = sigma[i]
        sj = sigma[j]
        sk = sj[k]
        ideal = angle((s+sj)/2, (s+sk)/2, (sj+sk)/2)
        feats["aware_theta"] = g.mean(abs(theta_i - ideal))
        feats["aware_sigma_norm"] = sigma / sigma.mean()
    dists, idx = cKDTree(pts, boxsize=L).query(pts, k=min(40,n))
    return feats, dists[:,1:], idx[:,1:]


def scaled_view(base, r1, raw=False):
    """Use rscl=1 for the raw view, or r1 for the reference normalization."""
    feats, dists, idx = base
    cols = feats.copy()
    rscl = 1. if raw else r1
    for col in ("vor_max_vr", "vor_min_vr", "topo_alpha_maxR", "topo_alpha_minR",
                "topo_alpha_pers_max", "topo_alpha_pers_mean"):
        cols[col] = cols[col] / rscl
    dr = dists / rscl
    for m, mu in enumerate([.75,.85,.95,1.05,1.15,1.25,1.4,1.6,1.85,2.15,2.45]):
        cols[f"rad_G{m:02d}"] = np.where(dr < 2.70, np.exp(-.5*((dr-mu)/.08)**2), 0.).sum(axis=1)
    for rk in (1, 3, 5, 6, 7, 12):
        cols[f"rad_d{rk}"] = dr[:, rk-1]
    cols["rad_gap67"] = dr[:, 6] - dr[:, 5]
    cols["rad_gap16"] = dr[:, 5] - dr[:, 0]
    for r in (1.5,2.5):
        cols[f"rad_local_n{int(10*r)}"] = (dr < r).sum(axis=1).astype(float)
    w = np.where(dr < 2.6, np.exp(-.5*(dr/1.2)**2), 0.)
    den = 1. + w.sum(axis=1)
    cg = ("vor_log_area vor_circ vor_cent_off vor_max_vr vor_aniso boo_psi6 boo_psi5 "
          "boo_q6_coh boo_max_dth boo_Q_mag topo_alpha_pers_max topo_tri_obtuse "
          "rad_d6 topo_bond_cv").split()
    if "aware_theta" in cols:
        cg.append("aware_theta")
    for k in cg:
        col = cols[k]
        prefix = "aware_cg_" if k.startswith("aware_") else "cg_"
        cols[prefix+k] = (col + (w*col[idx]).sum(axis=1)) / den
    frame = pd.DataFrame(cols)
    frame["r1_est"] = r1
    if not np.isfinite(frame.to_numpy()).all():
        raise ValueError("invalid descriptor")
    return frame


def extract_features_cfg(cfg, scale_mode="r1", include_rad_aware=True, fixed_r1=None):
    r1 = estimate_r1_from_gr(cfg) if fixed_r1 is None else fixed_r1
    return scaled_view(geometry(cfg, include_rad_aware), r1, scale_mode == "raw")


def get_feature_sets(df):
    cols = [c for c in df.columns if any(c.startswith(p) for p in ("vor_", "rad_", "boo_", "topo_", "cg_"))]
    f_iso_all = cols
    f_iso_nocg = [c for c in cols if not c.startswith("cg_")]
    f_vor = [c for c in cols if c.startswith("vor_")]
    f_rad = [c for c in cols if c.startswith("rad_")]
    f_boo = [c for c in cols if c.startswith("boo_")]
    f_topo = [c for c in cols if c.startswith("topo_")]
    f_cg = [c for c in cols if c.startswith("cg_")]
    f_ori = [c for c in df.columns if c.startswith("ori_")]
    f_aware = f_iso_all + [c for c in df.columns if c.startswith("aware_")]
    return dict(
        iso_all=f_iso_all, iso_nocg=f_iso_nocg,
        no_rad=[c for c in cols if c not in f_rad and c != "cg_rad_d6"],
        vor=f_vor, rad=f_rad, boo=f_boo, topo=f_topo, cg=f_cg,
        ori_plus_iso=f_iso_all + f_ori, aware_all=f_aware,
        motif_psi6=["boo_psi6"], motif_area=["vor_log_area"], motif_z=["vor_z"],
        motif_theta=["aware_cg_aware_theta"] if "aware_cg_aware_theta" in df.columns else ["aware_theta"],
    )


MIXED = "y_cum3_iso"
EVENT = "y_cycle1_iso"
MAIN = (MIXED, EVENT)
FEATURES = ("iso_all", "no_rad", "motif_theta")
MATCHED = "y_cum3_both1"
SENSITIVITY = ("y_drop1_iso", "y_drop1_p", "y_drop1_m", "y_fixed_iso",
               MATCHED, "y_cum3_both3", "y_cycle1_later")
B = 2000


def outcomes(lbl, dgamma=None):
    """A missing first event propagates to missing two-sign targets."""
    out = {}
    for kind in ("cum3", "fixed", "drop1", "cycle1"):
        sides = []
        for sign in ("p", "m"):
            v = lbl[f"d2_{kind}_{sign}"]
            a = v / max(np.median(v), 1.e-18) if np.isfinite(v).all() else v
            sides.append(a)
            if kind == "drop1":
                out["y_drop1_"+sign] = np.log1p(a)
        out[f"y_{kind}_iso"] = np.log1p(.5 * (sides[0]+sides[1]))
    # Retain both the same source training groups and the same held-out groups
    # when comparing the cumulative endpoint to the first-event return field.
    out[MATCHED] = (out[MIXED] if min(lbl["nd_p"], lbl["nd_m"]) >= 1
                    else np.full(lbl["N"], np.nan))
    out["y_cum3_both3"] = (out[MIXED] if min(lbl["nd_p"], lbl["nd_m"]) >= 3
                           else np.full(lbl["N"], np.nan))
    if dgamma is not None:
        later = min(lbl["gd1_p"], lbl["gd1_m"]) > 1.5*dgamma
        out["y_cycle1_later"] = out[EVENT] if later else np.full(lbl["N"], np.nan)
    return out


def top5(y):
    # y has one row per eligible configuration. Match the posted quantile rule.
    if not np.isfinite(y).all():
        raise ValueError("missing outcome included in a fit or score")
    a = y >= np.quantile(y, .95, axis=1, keepdims=True)
    if not np.all(a.sum(axis=1) == int(np.ceil(.05*y.shape[1]))):
        raise ValueError("ambiguous top-5% boundary")
    return a


def static_views(path, cache=None):
    # Optional cache only for development/repeated analyses, keyed on exact inputs.
    if cache:
        from hashlib import sha256
        digest = sha256(Path(__file__).read_bytes().split(b"MIXED =")[0] + path.read_bytes()).hexdigest()
        record = cache / (digest + ".npz")
        if record.exists():
            with np.load(record, allow_pickle=False) as a:
                return a["cols"].tolist(), a["r1"], a["raw"], a["L"].item()
    cfg = load_cfg(path)
    base = geometry(cfg, True)
    r1 = estimate_r1_from_gr(cfg)
    scaled = scaled_view(base, r1)
    raw = scaled_view(base, r1, raw=True)
    cols = scaled.columns.tolist()
    values = scaled.to_numpy(), raw.to_numpy()
    if cache:
        np.savez(record, cols=cols, r1=values[0], raw=values[1], L=cfg["L"])
    return cols, *values, cfg["L"]


class Glass:
    """The first axis of every matrix is an independent configuration."""
    def __init__(self, root, name, row, cache=None):
        self.name = name
        self.n = int(row["N"])
        self.stream = int(row["stream"])
        start = int(row["seed_start"])
        self.ids = np.arange(start, start + int(row["n_cfg"]))
        split = np.random.default_rng(101).permutation(self.ids)[:int(.7*len(self.ids))]
        self.train = np.isin(self.ids, split)
        self.test = ~self.train
        stats, r1, raw, targets = [], [], [], []
        for cid, tr in zip(self.ids, self.train):
            base = root / name / f"c{cid}"
            cols, x1, xraw, L = static_views(base.with_suffix(".cfg"), cache)
            if r1 and cols != self.cols:
                raise ValueError("inconsistent feature columns")
            self.cols = cols
            r1.append(x1)
            raw.append(xraw)
            lbl = load_lbl(base.with_suffix(".lbl"))
            if self.n != lbl["N"] or len(x1) != self.n:
                raise ValueError("manifest mismatch")
            targets.append(outcomes(lbl, float(row["dgamma"])))
            seed = self.stream*1000000007 + 2000003*(cid+1) + 4999*self.n + round(float(row["Tp"])*1.e5)
            stats.append(dict(glass=name, cfg_id=cid, split="train" if tr else "test",
                              seed=seed, L=L, r1=x1[0, cols.index("r1_est")],
                              **{k:v for k,v in lbl.items() if not k.startswith("d2_")}))
        self.meta = pd.DataFrame(stats)
        self.x = {"r1": np.stack(r1), "raw": np.stack(raw)}
        self.y = {k:np.stack([t[k] for t in targets]) for k in targets[0]}
        self.valid = {k:np.isfinite(a).all(axis=1) for k,a in self.y.items()}
        self.groups = get_feature_sets(pd.DataFrame(columns=self.cols))
        if [len(self.groups[k]) for k in FEATURES] != [72,50,1]:
            raise ValueError("wrong feature dimensions")
        for f in ("iso_all", "no_rad"):
            if any(k.startswith("aware_") for k in self.groups[f]):
                raise ValueError("diameters in geometry-only features")
        if not np.array_equal(self.valid[EVENT], (self.meta.nd_p>0) & (self.meta.nd_m>0)):
            raise ValueError("event eligibility mismatch")
        for key in (MATCHED, "y_drop1_iso"):
            if not np.array_equal(self.valid[key], self.valid[EVENT]):
                raise ValueError("unequal configuration groups in matched comparison")
        print(f"{name}: {len(self.ids)} configurations, {sum(self.valid[EVENT])} with both signs", flush=True)

    def design(self, mask, fset, scale="r1"):
        view = self.x["raw" if scale=="raw" else "r1"]
        idx = [self.cols.index(c) for c in self.groups[fset]]
        return np.ascontiguousarray(view[mask][:,:,idx].reshape(-1,len(idx)))


@lru_cache(None)
def bootstrap_weights(n, stream):
    # Reuse identical resamples of each destination across all source models.
    rng = np.random.default_rng(3901 + stream)
    return rng.multinomial(n, np.full(n, 1./n), size=B) / n


def auc_components(binary, scores):
    """M[i,j] = P(score of positive from i > score of negative from j)
    with half credit for ties. All configurations have the same class counts.
    A pooled, group-resampled AUC with relative multiplicities w is w' M w.
    """
    n = len(binary)
    p = scores[binary].reshape(n, -1)
    neg = np.sort(scores[~binary].reshape(n, -1), axis=1)
    return np.column_stack([(.5 * (np.searchsorted(v, p, "left") +
                                    np.searchsorted(v, p, "right"))).mean(axis=1) / len(v)
                            for v in neg])


def precision(binary, scores):
    # Fractional expectation under uniform tie breaking at the budget boundary.
    k = max(1, int(.05*scores.size))
    cut = np.partition(scores.ravel(), -k)[-k]
    gt, eq = scores>cut, scores==cut
    return (binary[gt].sum() + (k-gt.sum())*binary[eq].mean()) / k


def metrics(y, scores, stream):
    binary = top5(y)
    M = auc_components(binary, scores)
    auc = roc_auc_score(binary.ravel(), scores.ravel())
    if abs(M.mean()-auc) > 2.e-12:
        raise ValueError("pooled rank calculation failed")
    weights = bootstrap_weights(len(y), stream)
    boot = ((weights @ M)*weights).sum(axis=1)
    low, high = np.quantile(boot, [.025,.975]) if len(y)>1 else (np.nan,np.nan)
    rho = spearmanr(y.ravel(), scores.ravel()).statistic if np.ptp(scores)>0 else np.nan
    return dict(auc=auc, auc_lo=low, auc_hi=high, auc_cfg=M.diagonal().mean(),
                rho=rho, p5=precision(binary, scores)), boot, M.diagonal()


def classifier(model):
    if model == "logreg":
        return LogisticRegression(C=.3, class_weight="balanced", max_iter=1000, solver="lbfgs")
    if model == "gbm":
        return HistGradientBoostingClassifier(max_depth=4, max_iter=150, learning_rate=.06,
                                              min_samples_leaf=80, random_state=42)
    if model == "mlp":
        return MLPClassifier(hidden_layer_sizes=(32,16), alpha=.5, max_iter=200,
                             early_stopping=True, random_state=42)
    raise ValueError(model)


def train(src, mask, target, fset, model, scale):
    X = src.design(mask, fset, scale)
    y = top5(src.y[target][mask]).ravel()
    scaler = StandardScaler().fit(X)
    clf = classifier(model).fit(np.clip(scaler.transform(X), -8, 8), y)
    return scaler, clf


def predict(fitted, dst, mask, fset, scale, adapt):
    scaler, clf = fitted
    X = dst.design(mask, fset, scale)
    if adapt:  # separate transductive diagnostic only
        scaler = StandardScaler().fit(X)
    X = np.clip(scaler.transform(X), -8, 8)
    return clf.predict_proba(X)[:,1].reshape(-1, dst.n)


def evaluate(sources, destinations, target, fset="iso_all", model="logreg",
             scale="r1", limit=None, direction=None, per_config=None):
    """One fit per source. A row with too few train/test groups stays explicit."""
    rows, boots = [], []
    test_target = direction or target
    for src in sources:
        tr = src.train & src.valid[target]
        if limit is not None:
            tr = tr & (np.cumsum(tr) <= limit)
        if tr.sum() >= 2:
            fitted = train(src, tr, target, fset, model, scale)
        for dst in destinations:
            te = dst.test & dst.valid[test_target]
            if direction:
                te &= dst.valid["y_drop1_iso"]  # identical test configurations for + and -
            row = dict(target=target, fset=fset, n_feat=len(src.groups[fset]), model=model,
                       scaling=scale, src=src.name, dst=dst.name, same=src.name==dst.name,
                       n_train_cfg=int(tr.sum()), n_test_cfg=int(te.sum()))
            if direction:
                row["eval_dir"] = direction
            if min(tr.sum(), te.sum()) < 2:
                row["status"] = "insufficient"
                boot = None
            else:
                scores = predict(fitted, dst, te, fset, scale, scale=="r1_z" and src.name!=dst.name)
                result, boot, within = metrics(dst.y[test_target][te], scores, dst.stream)
                row.update(status="ok", **result)
                if per_config is not None:
                    for cid, auc in zip(dst.ids[te], within):
                        per_config.append(dict(target=target, fset=fset, src=src.name,
                                               dst=dst.name, cfg_id=cid, auc=auc))
            rows.append(row)
            boots.append(boot)
    return rows, boots


def aggregate(rows, boots, size):
    """Unweighted macro average over the available directed pairs."""
    summaries = []
    for key in (["cross_size"] if size=="400_to_1024" else ["within", "transfer"]):
        mask = [j for j,r in enumerate(rows) if r["status"]=="ok"
                and (key=="cross_size" or (key=="within")==r["same"])]
        if not mask:
            continue
        part = pd.DataFrame([rows[j] for j in mask])
        boot = np.mean([boots[j] for j in mask], axis=0)
        low,high = np.quantile(boot, [.025,.975])
        row = {k:rows[0][k] for k in ("target","fset","model","scaling","n_feat")}
        row.update(size=size, comparison=key, n_pairs=len(part), above_half=(part.auc>.5).sum(),
                   auc=part.auc.mean(), auc_lo=low, auc_hi=high,
                   auc_cfg=part.auc_cfg.mean(), min_auc=part.auc.min(), max_auc=part.auc.max(),
                   rho=part.rho.mean(), n_rho=part.rho.count(), p5=part.p5.mean())
        summaries.append(row)
    return summaries


def single_features(glasses):
    """Descriptive, over all eligible configurations (no feature selection)."""
    rows = []
    cols = glasses[0].groups["iso_all"] + ["aware_theta", "aware_cg_aware_theta"]
    for target in MAIN:
        out = pd.DataFrame({"target":target, "feature":cols})
        for g in glasses:
            mask = g.valid[target]
            corrs = np.full(len(cols), np.nan)
            if mask.sum() >= 2:
                y = rankdata(g.y[target][mask].ravel())
                for i, col in enumerate(cols):
                    x = g.x["r1"][mask,:,g.cols.index(col)].ravel()
                    if np.ptp(x)>0:
                        corrs[i] = np.corrcoef(rankdata(x), y)[0,1]
            out["rho_"+g.name] = corrs
        mat = out.filter(regex="^rho_")
        out["n_glasses"] = mat.count(axis=1)
        out["min_abs_rho"] = mat.abs().min(axis=1)
        out["mean_signed_rho"] = mat.mean(axis=1)
        out["same_sign"] = ((mat.min(axis=1)>0) | (mat.max(axis=1)<0)) & (out.n_glasses>=2)
        rows.append(out.sort_values("min_abs_rho", ascending=False))
    return pd.concat(rows, ignore_index=True)


def paired_targets(reference, other, size):
    """AUC(other) - AUC(first-event residual) on the same configuration draws."""
    ref, br = reference
    alt, ba = other
    for r, a in zip(ref, alt, strict=True):
        for k in ("src","dst","model","fset","scaling","n_train_cfg","n_test_cfg","status"):
            if r[k] != a[k]:
                raise ValueError("mismatched target comparison")
    for within in (True, False):
        keep = [i for i,r in enumerate(ref) if r["same"]==within and r["status"]=="ok"]
        if not keep:
            continue
        diff = np.mean([alt[i]["auc"] - ref[i]["auc"] for i in keep])
        draws = np.mean([ba[i] - br[i] for i in keep], axis=0)
        lo,hi = np.quantile(draws,[.025,.975])
        yield dict(size=size, comparison="within" if within else "transfer",
                   fset=ref[0]["fset"], target=alt[0]["target"], reference=EVENT,
                   n_pairs=len(keep), difference=diff, lo=lo, hi=hi)


def pipl_check(g):
    """Positive theta as a fixed ranking on the PIPL_lo subsets, no model fit."""
    theta = g.x["r1"][:,:,g.cols.index("aware_cg_aware_theta")]
    nsign = (g.meta.nd_p>0).astype(int).to_numpy() + (g.meta.nd_m>0).astype(int).to_numpy()
    rows = []
    for target, group, mask in [
        (MIXED, "all", nsign>=0), (MIXED,"neither",nsign==0), (MIXED,"one",nsign==1),
        (MIXED,"both",nsign==2), ("y_drop1_iso","both",nsign==2), (EVENT,"both",nsign==2),
        ("y_drop1_p","plus",g.valid["y_drop1_p"]), ("y_drop1_m","minus",g.valid["y_drop1_m"])]:
        row = dict(glass=g.name, target=target, subset=group, n_cfg=mask.sum(),
                   ids=" ".join(map(str,g.ids[mask])))
        if mask.sum():
            row.update(metrics(g.y[target][mask], theta[mask], g.stream)[0])
        rows.append(row)
    return rows


def within_size(gs, out, summaries, cfg_auc):
    size = str(gs[0].n)
    prefix = "n"+size+"_"

    def write(data, name):
        pd.DataFrame(data).to_csv(out / (prefix+name+".csv"), index=False)

    write(pd.concat([g.meta for g in gs]), "meta")
    transfer, ablation, sensitivity, orientation, conv = [], [], [], [], []
    reference, matches = {}, []
    for target in MAIN:
        for fset in gs[0].groups:
            if fset == "ori_plus_iso":
                continue
            rows, boots = evaluate(gs, gs, target, fset,
                                   per_config=cfg_auc if fset in FEATURES else None)
            ablation.extend(rows)
            summaries.extend(aggregate(rows, boots, size))
            if fset == "iso_all":
                transfer.extend(rows)
            if fset in FEATURES:
                sensitivity.extend(rows)
                if target==EVENT:
                    reference[fset] = rows, boots
        for model, scale in [("logreg","raw"), ("logreg","r1_z"), ("gbm","r1"), ("mlp","r1")]:
            rows, boots = evaluate(gs, gs, target, model=model, scale=scale)
            transfer.extend(rows)
            summaries.extend(aggregate(rows, boots, size))
        src = gs[0] if size=="400" or target==MIXED else gs[1]
        ntr = int((src.train & src.valid[target]).sum())
        for k in sorted({q for q in [5,10,20,40,60,ntr] if 2<=q<=ntr}):
            conv.extend(evaluate([src],gs,target,limit=k)[0])
        print("Evaluated", size, target, flush=True)
    for target in SENSITIVITY:
        for fset in FEATURES:
            rows, boots = evaluate(gs, gs, target, fset)
            sensitivity.extend(rows)
            summaries.extend(aggregate(rows, boots, size))
            if target in ("y_drop1_iso", MATCHED):
                matches.extend(paired_targets(reference[fset], (rows,boots), size))
    for fset in ("iso_all", "ori_plus_iso"):
        for direction in ("y_drop1_p", "y_drop1_m"):
            orientation.extend(evaluate(gs,gs,"y_drop1_p",fset,direction=direction)[0])
    write(transfer, "transfer_matrix")
    write(ablation, "ablation")
    write([r for r in ablation if r["fset"]=="no_rad"], "norad_transfer")
    write(sensitivity, "targets")
    write(matches, "matched_targets")
    write(orientation, "orientation")
    write(conv, "train_conv")
    write(single_features(gs), "single_features")


def run_study(data, out, cache=None, limit=None, sizes=(400,1024)):
    """Save each size as soon as it is evaluated, retaining fits' inputs for size transfer."""
    sets = {}
    summaries, cfg_auc, pipl = [], [], []
    for n in sizes:
        gs = []
        for name, row in manifest().items():
            if int(row["N"]) != n:
                continue
            if limit:
                row["n_cfg"] = min(int(row["n_cfg"]), limit)
            g = Glass(data, name, row, cache)
            gs.append(g)
            if name.startswith("PIPL_lo"):
                pipl.extend(pipl_check(g))
        sets[n] = gs
        within_size(gs, out, summaries, cfg_auc)
        if 1024 in sets:
            xsize = []
            for target in MAIN:
                for fset in FEATURES:
                    rows, boots = evaluate(sets[400],sets[1024],target,fset,per_config=cfg_auc)
                    xsize.extend(rows)
                    summaries.extend(aggregate(rows, boots, "400_to_1024"))
            pd.DataFrame(xsize).to_csv(out/"xsize_400_to_1024.csv", index=False)
        pd.DataFrame(pipl).to_csv(out/"pipl_lo_check.csv", index=False)
        pd.DataFrame(cfg_auc).to_csv(out/"per_config_auc.csv", index=False)
        pd.DataFrame(summaries).to_csv(out/"mean_scores.csv", index=False)
        yield n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=Path("."))
    parser.add_argument("--cache", type=Path, help="optional static feature cache")
    parser.add_argument("--n400-only", action="store_true", help="evaluate just the five small ensembles")
    parser.add_argument("--limit", type=int, help="debug with a prefix of each ensemble")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.cache:
        args.cache.mkdir(parents=True, exist_ok=True)
    sizes = (400,) if args.n400_only else (400,1024)
    for n in run_study(args.data, args.out, args.cache, args.limit, sizes):
        print(f"Saved tables through N={n}", flush=True)


if __name__ == "__main__":
    main()

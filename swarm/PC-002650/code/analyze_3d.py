#!/usr/bin/env python3
"""PC-002650: Extract self-selected 3D X-line orientation alpha_3D from hall_mhd_3d slice CSVs."""
import csv, json, math, sys
import numpy as np

def analyze_slice(path, theta_deg, Lx=24.0, Ly=24.0, r_max=9.0):
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(path))]
    x = np.array([r["x"] for r in rows]) - 0.5 * Lx
    y = np.array([r["y"] for r in rows]) - 0.5 * Ly
    rad = np.hypot(x, y)
    # Subtract axisymmetric/edge background (outer annulus r > 0.42*Lx)
    edge = rad > 0.42 * Lx
    def bgsub(arr, use_abs=False):
        v = np.abs(arr) if use_abs else arr.copy()
        bg = np.median(v[edge]) if np.any(edge) else np.min(v)
        return np.maximum(0.0, v - bg)

    j2m = bgsub(np.array([r["J2_max"] for r in rows]))
    j4i = bgsub(np.array([r["J4_int"] for r in rows]))
    ep  = bgsub(np.array([r["Epar_max"] for r in rows]), use_abs=True)
    bz  = np.abs(np.array([r["Bz_mid"] for r in rows]))

    # Restrict to interior disk to avoid periodic boundary wrapping biases
    mask = rad <= r_max

    def pca_angle(w, thresh_frac=0.25):
        ww = w.copy()
        ww[~mask] = 0.0
        mx = np.max(ww)
        if mx <= 1e-12:
            return None, 0.0, 0.0
        ww[ww < thresh_frac * mx] = 0.0
        ws = np.sum(ww)
        if ws <= 0:
            return None, 0.0, 0.0
        cx = np.sum(ww * x) / ws
        cy = np.sum(ww * y) / ws
        dx, dy = x - cx, y - cy
        Cxx = np.sum(ww * dx * dx) / ws
        Cyy = np.sum(ww * dy * dy) / ws
        Cxy = np.sum(ww * dx * dy) / ws
        evals, evecs = np.linalg.eigh(np.array([[Cxx, Cxy], [Cxy, Cyy]]))
        # Largest eigenvalue eigenvector is the X-line long axis
        vx, vy = evecs[0, 1], evecs[1, 1]
        ang = math.degrees(math.atan2(vy, vx)) % 180.0
        aniso = float(evals[1] / max(evals[0], 1e-12))
        return round(ang, 2), round(aniso, 2), round(math.sqrt(max(evals[1], 0.0)), 2)

    # Also test perpendicular-to-Bz-gradient (X-line has dBz/dl != 0 perpendicular to X-line, ~0 along it!)
    # Reconstruct 2D grid of Bz_mid and compute structure tensor J = <grad Bz grad Bz^T>
    nx = len(np.unique(np.array([r["i"] for r in rows])))
    ny = len(np.unique(np.array([r["j"] for r in rows])))
    bzg = np.zeros((nx, ny)); xg = np.zeros((nx, ny)); yg = np.zeros((nx, ny))
    for r in rows:
        i, j = int(r["i"]), int(r["j"])
        bzg[i, j] = r["Bz_mid"]; xg[i, j] = r["x"] - 0.5*Lx; yg[i, j] = r["y"] - 0.5*Ly
    dx_g = Lx / nx; dy_g = Ly / ny
    gx = (np.roll(bzg, -1, axis=0) - np.roll(bzg, 1, axis=0)) / (2 * dx_g)
    gy = (np.roll(bzg, -1, axis=1) - np.roll(bzg, 1, axis=1)) / (2 * dy_g)
    rg = np.hypot(xg, yg)
    mg = (rg <= r_max).astype(float)
    Gxx = np.sum(mg * gx * gx); Gyy = np.sum(mg * gy * gy); Gxy = np.sum(mg * gx * gy)
    evg, evecg = np.linalg.eigh(np.array([[Gxx, Gxy], [Gxy, Gyy]]))
    # Smallest eigenvalue eigenvector = direction of minimal Bz variation = X-line!
    ang_bz = math.degrees(math.atan2(evecg[1, 0], evecg[0, 0])) % 180.0
    aniso_bz = float(evg[1] / max(evg[0], 1e-12))

    # Also compute angle of principal peak using ONLY top percentile r <= 6.5 (strictly no edge!)
    def wrap_to_sector(a):
        if a is None: return None
        # B1 is at 0 deg, B2 is at theta_deg; sector is [0, theta_deg]
        return round(a if a <= 180.0 else a - 180.0, 2)

    out = {
        "dJ2_t25": pca_angle(j2m, 0.25),
        "dJ2_t40": pca_angle(j2m, 0.40),
        "dJ4_t25": pca_angle(j4i, 0.25),
        "dEpar_t25": pca_angle(ep, 0.25),
        "dEpar_t40": pca_angle(ep, 0.40),
        "Bz_struct": (round(ang_bz, 2), round(aniso_bz, 2)),
        "Bz_max": round(float(np.max(bz)), 4),
        "dJ2_max": round(float(np.max(j2m)), 4),
        "dEpar_max": round(float(np.max(ep)), 5),
        "theta_deg": theta_deg,
    }
    return out

if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(p, json.dumps(analyze_slice(p, 90.0)))

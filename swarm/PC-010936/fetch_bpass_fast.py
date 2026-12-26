#!/usr/bin/env python3
"""Fast downloader for real BPASS v2.2.1 & v2.3 SSP grids via bib.warwick.ac.uk JSON API (~1.2s/age)."""
import hashlib
import json
import os
import sys
import time
import urllib.request
import numpy as np

OUT_DIR = sys.argv[1] if len(sys.argv) > 1 else ".tmp/PC-010936/bpass_fast"
os.makedirs(OUT_DIR, exist_ok=True)
API = "https://bib.warwick.ac.uk/api/v1"

# Fetch population catalogue
req = urllib.request.Request(f"{API}/populations", headers={"User-Agent": "PC-010936-research/1.0"})
POPS = json.loads(urllib.request.urlopen(req, timeout=30).read())

def find_pop_id(release, imf, pop_type, z_label, alpha_label=None):
    for p in POPS:
        if (p["release"] == release and p["imf"] == imf and p["pop_type"] == pop_type
                and p["z_label"] == z_label and p.get("alpha_label") == alpha_label):
            return p["id"], p
    raise ValueError(f"Population not found: {(release, imf, pop_type, z_label, alpha_label)}")

# Age indices on BPASS 0.1 dex grid: log_age = 6.0 + 0.1 * idx
# 16 strategic ages spanning 1 Myr to 501 Myr (dense in 1-25 Myr where O/WR stars evolve!)
AGE_INDICES = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20, 23, 27]
# log_age: 6.0, 6.1, 6.2, 6.3, 6.4, 6.5, 6.6, 6.7, 6.8, 6.9, 7.0, 7.2, 7.4, 7.6, 7.8, 8.0, 8.3, 8.7
# ages Myr: 1.0, 1.26, 1.58, 2.0, 2.51, 3.16, 3.98, 5.01, 6.31, 7.94, 10.0, 15.8, 25.1, 39.8, 63.1, 100, 200, 501

CONFIGS = [
    # Primary grid matching Giovinazzo et al. (2025, 2507.01096): v2.2.1 imf_chab300 binary
    ("2.2.1", "imf_chab300", "bin", "zem4", None),   # 0.005 Zsun (Z=0.0001)
    ("2.2.1", "imf_chab300", "bin", "z001", None),   # 0.05 Zsun
    ("2.2.1", "imf_chab300", "bin", "z002", None),   # 0.10 Zsun
    ("2.2.1", "imf_chab300", "bin", "z004", None),   # 0.20 Zsun
    ("2.2.1", "imf_chab300", "bin", "z008", None),   # 0.40 Zsun
    ("2.2.1", "imf_chab300", "bin", "z020", None),   # 1.00 Zsun
    # Systematics at Z = 0.002 (0.1 Zsun) and Z = 0.004 (0.2 Zsun)
    ("2.2.1", "imf_chab300", "sin", "z002", None),   # single vs binary
    ("2.2.1", "imf_chab300", "sin", "z004", None),
    ("2.2.1", "imf_chab100", "bin", "z002", None),   # M_max = 100 vs 300 Msun
    ("2.2.1", "imf_chab100", "bin", "z004", None),
    ("2.3",   "imf135_300",  "bin", "z002", "a+00"), # v2.3 solar [alpha/Fe]
    ("2.3",   "imf135_300",  "bin", "z002", "a+04"), # v2.3 [alpha/Fe] = +0.4
    ("2.3",   "imf135_300",  "bin", "z004", "a+00"),
    ("2.3",   "imf135_300",  "bin", "z004", "a+04"),
]

H_PLANCK = 6.62607015e-27
C_ANG_S = 2.99792458e18
LSUN_ERG_S = 3.828e33

def fetch_json(url, retries=3):
    for a in range(retries):
        try:
            r = urllib.request.Request(url, headers={"User-Agent": "PC-010936-research/1.0", "Accept-Encoding": "gzip"})
            with urllib.request.urlopen(r, timeout=45) as resp:
                raw = resp.read()
                if resp.info().get("Content-Encoding") == "gzip":
                    import gzip
                    raw = gzip.decompress(raw)
                return json.loads(raw)
        except Exception as e:
            if a == retries - 1:
                raise
            time.sleep(2 * (a + 1))

manifest_path = os.path.join(OUT_DIR, "manifest.json")
manifest = json.load(open(manifest_path)) if os.path.exists(manifest_path) else {}

uv_mask = None
opt_mask = None

for (rel, imf, pop, z, alpha) in CONFIGS:
    atag = f"_{alpha}" if alpha else ""
    tag = f"bpass_v{rel}_{imf}_{pop}_{z}{atag}"
    out_npz = os.path.join(OUT_DIR, f"{tag}.npz")
    if os.path.exists(out_npz):
        print(f"[SKIP] {tag}", flush=True)
        continue
    pop_id, pmeta = find_pop_id(rel, imf, pop, z, alpha)
    print(f"[FETCH] {tag} (id={pop_id}) ...", flush=True)
    t0 = time.time()
    sed_uv, sed_opt, q_h0, q_he0, q_he1, log_ages, log_lbol = [], [], [], [], [], [], []
    for ai in AGE_INDICES:
        d = fetch_json(f"{API}/populations/{pop_id}/sed?age_index={ai}")
        w = np.array(d["wavelength"], dtype=np.float64)
        f = np.array(d["flux"], dtype=np.float64)  # Lsun/A per 1e6 Msun formed
        if uv_mask is None:
            uv_mask = (w >= 900.0) & (w <= 3000.0)
            opt_mask = (w >= 3001.0) & (w <= 7000.0)
            np.savez_compressed(os.path.join(OUT_DIR, "waves.npz"),
                                wave_uv=w[uv_mask], wave_opt=w[opt_mask])
        sed_uv.append(f[uv_mask] * LSUN_ERG_S)   # erg/s/A per 1e6 Msun formed (matches SB99!)
        sed_opt.append(f[opt_mask] * LSUN_ERG_S)
        log_ages.append(d["log_age"])
        log_lbol.append(d["log_lbol"])
        def q_int(lm):
            m = w <= lm
            return float(np.trapezoid(f[m] * LSUN_ERG_S * w[m] / (H_PLANCK * C_ANG_S), w[m])) if np.sum(m) >= 2 else 0.0
        q_h0.append(q_int(911.75))
        q_he0.append(q_int(504.26))
        q_he1.append(q_int(227.84))
    np.savez_compressed(
        out_npz,
        log_ages=np.array(log_ages, dtype=np.float64),
        ages_myr=10.0 ** (np.array(log_ages, dtype=np.float64) - 6.0),
        sed_uv=np.array(sed_uv, dtype=np.float64),
        sed_opt=np.array(sed_opt, dtype=np.float64),
        q_h0=np.array(q_h0, dtype=np.float64),
        q_he0=np.array(q_he0, dtype=np.float64),
        q_he1=np.array(q_he1, dtype=np.float64),
        log_lbol=np.array(log_lbol, dtype=np.float64),
        z_value=pmeta["z_value"],
    )
    sha = hashlib.sha256(open(out_npz, "rb").read()).hexdigest()
    manifest[tag] = {
        "pop_id": pop_id, "release": rel, "imf": imf, "pop_type": pop,
        "z_label": z, "z_value": pmeta["z_value"], "alpha_label": alpha,
        "source_url": f"{API}/populations/{pop_id}/sed?age_index=...",
        "sha256_npz": sha, "size_bytes": os.path.getsize(out_npz),
        "age_indices": AGE_INDICES,
    }
    json.dump(manifest, open(manifest_path, "w"), indent=2)
    print(f"  done {time.time()-t0:.1f}s | {os.path.getsize(out_npz)/1e6:.2f} MB | logQ_H0[1,3,10Myr]="
          f"{np.log10(max(q_h0[0],1)):.2f},{np.log10(max(q_h0[5],1)):.2f},{np.log10(max(q_h0[10],1)):.2f}", flush=True)

print("ALL BPASS FAST DOWNLOADS DONE!", flush=True)

"""Download the curated 18-simulation multi-resolution SXS Catalog v3 suite from CaltechDATA.

All files are public CC-BY-4.0 datasets served via CaltechDATA (https://data.caltech.edu).
Verifies MD5 checksums against each accompanying Strain_N2.json metadata file.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

# Curated 18-simulation, 65-dataset suite covering:
#   - q=1 nonspinning baseline (5 Levs) & longer (3 Levs)
#   - mass-ratio ladder q=1.5, 2, 3, 4, 7, 10 (nonspinning, 3-4 Levs)
#   - aligned spin: high positive chi_eff=+0.98 (4 Levs), unequal-mass q=2,3 (4 Levs)
#   - strong precession: chi1_perp=0.78-0.85 at q=1,2,4,6 (3-4 Levs)
#   - eccentricity: e=0.221, 0.364 (5 Levs each)
#   - ultra-long inspiral: 147.7 and 175.7 orbits (3-4 Levs)
SUITE = [
    # (sxs_id, caltech_record_id, category)
    ("SXS:BBH:0304", "qdh4d-zf436", "q1_ns_5lev"),
    ("SXS:BBH:1154", "vstn4-yhh16", "q1_ns_41orb"),
    ("SXS:BBH:3984", "m1202-mbk15", "q1.5_ns_marsat"),
    ("SXS:BBH:1167", "z2jft-5zv44", "q2_ns_41orb"),
    ("SXS:BBH:2265", "258wv-a5t45", "q3_ns_66orb"),
    ("SXS:BBH:1220", "c91dz-82f98", "q4_ns"),
    ("SXS:BBH:1107", "tnzwg-vvz27", "q10_ns"),
    ("SXS:BBH:0172", "rnhtg-1bf83", "q1_aligned_hi"),
    ("SXS:BBH:2128", "amrmb-f9d52", "q2_aligned_marsat"),
    ("SXS:BBH:2160", "7d94a-4rx17", "q3_aligned_marsat"),
    ("SXS:BBH:1205", "c4p8v-v0274", "q1_prec"),
    ("SXS:BBH:1215", "x0tqr-fqp08", "q2_prec"),
    ("SXS:BBH:2075", "p312n-hbp83", "q4_prec"),
    ("SXS:BBH:0165", "2ebcm-gh043", "q6_prec"),
    ("SXS:BBH:1357", "jtnht-mx884", "q1_ecc_0.22"),
    ("SXS:BBH:1360", "576wd-kvn85", "q1_ecc_0.36"),
    ("SXS:BBH:1415", "5g653-j2p75", "q1.5_aligned_148orb"),
    ("SXS:BBH:1110", "fb7ch-rtq03", "q7_ns_176orb"),
]


def fetch_url(url: str, dest: Path, retries: int = 3) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "curl/8.0"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = resp.read()
            tmp = dest.with_suffix(dest.suffix + ".part")
            tmp.write_bytes(data)
            tmp.replace(dest)
            return
        except Exception as exc:
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)
            print(f"  retry {attempt+1} for {url}: {exc}", flush=True)


def main(out_dir: str | None = None, manifest_path: str | None = None):
    import os
    if out_dir is None:
        out_dir = os.environ.get("SXS_DATA_DIR", ".tmp/PC-016208/sxs_data")
    if manifest_path is None:
        manifest_path = str(Path(__file__).resolve().parent / "sxs_manifest.json")
    root = Path(out_dir)
    root.mkdir(parents=True, exist_ok=True)
    manifest = {}
    total_bytes = 0

    for sid, rec_id, cat in SUITE:
        api_url = f"https://data.caltech.edu/api/records/{rec_id}"
        req = urllib.request.Request(api_url, headers={"User-Agent": "curl/8.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            rec = json.loads(resp.read().decode())
        ents = rec["files"]["entries"]
        levs = sorted({k.split(":")[0] for k in ents if k.endswith(":Strain_N2.h5")}, key=lambda s: int(s.replace("Lev", "")))
        sim_dir = root / sid.replace(":", "_")
        sim_dir.mkdir(parents=True, exist_ok=True)
        sim_info = {
            "sxs_id": sid,
            "caltech_id": rec_id,
            "doi": rec.get("doi"),
            "category": cat,
            "levs": {},
        }
        print(f"[{sid}] ({cat}) rec={rec_id} levs={levs}", flush=True)
        for lev in levs:
            lev_dir = sim_dir / lev
            lev_dir.mkdir(parents=True, exist_ok=True)
            for suffix in ("metadata.json", "Strain_N2.json", "Strain_N2.h5"):
                fname = f"{lev}:{suffix}"
                dest = lev_dir / suffix
                expected_size = ents[fname]["size"]
                if not dest.exists() or dest.stat().st_size != expected_size:
                    furl = f"https://data.caltech.edu/records/{rec_id}/files/{fname}"
                    fetch_url(furl, dest)
                total_bytes += dest.stat().st_size
            # Verify MD5 against Strain_N2.json
            smeta = json.loads((lev_dir / "Strain_N2.json").read_text())
            md5 = hashlib.md5((lev_dir / "Strain_N2.h5").read_bytes()).hexdigest()
            exp_md5 = smeta["validation"]["md5sum"]
            if md5 != exp_md5:
                raise RuntimeError(f"MD5 mismatch for {sid}/{lev}: {md5} != {exp_md5}")
            meta = json.loads((lev_dir / "metadata.json").read_text())
            sim_info["levs"][lev] = {
                "h5_size": ents[f"{lev}:Strain_N2.h5"]["size"],
                "md5": md5,
                "n_times": smeta["validation"]["n_times"],
                "reference_mass_ratio": meta.get("reference_mass_ratio"),
                "reference_dimensionless_spin1": meta.get("reference_dimensionless_spin1"),
                "reference_dimensionless_spin2": meta.get("reference_dimensionless_spin2"),
                "reference_eccentricity": meta.get("reference_eccentricity"),
                "reference_orbital_frequency": meta.get("reference_orbital_frequency"),
                "reference_time": meta.get("reference_time"),
                "relaxation_time": meta.get("relaxation_time"),
                "common_horizon_time": meta.get("common_horizon_time"),
                "number_of_orbits": meta.get("number_of_orbits"),
                "remnant_mass": meta.get("remnant_mass"),
                "remnant_dimensionless_spin": meta.get("remnant_dimensionless_spin"),
                "initial_separation": meta.get("initial_separation"),
            }
        manifest[sid] = sim_info
        # Incremental write
        Path(manifest_path).write_text(json.dumps(manifest, indent=2))
    print(f"\nDONE: {len(manifest)} simulations, total {total_bytes/1e6:.1f} MB verified.", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

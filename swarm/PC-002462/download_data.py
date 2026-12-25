#!/usr/bin/env python3
"""Download curated public full-GR SXS v3 and SXS BBH CCE waveform subsets
from CaltechDATA (legitimate public REST API + OSN S3 HTTP Range zip extraction).

All downloads are cached inside .tmp/PC-002462/data/ (never /tmp).
"""

from __future__ import annotations

import json
import os
import struct
import subprocess
import sys
import urllib.request
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / ".tmp" / "PC-002462" / "data"
SIMS_JSON = ROOT / ".tmp" / "PC-002462" / "simulations_v3.json"
SIMS_URL = "https://raw.githubusercontent.com/sxs-collaboration/sxscatalogdata/main/simulations.json"

# Curated matrix covering head-on, boundary tests, AlmostHeadOn, eccentric (nonspin & spin),
# and quasicircular (nonspin & extreme spin)
SXS_SERIES = {
    # Series A: Head-on benchmarks (De Amicis et al. 2024, arXiv:2412.06887)
    "3994": {"series": "A_headon", "extra": True},   # q=1, D0=100, Rout=8000
    "3996": {"series": "A_headon", "extra": False},  # q=1, D0=400, Rout=8000
    "3991": {"series": "A_headon", "extra": True},   # q=1, D0=100, Rout=4000
    "3997": {"series": "A_headon", "extra": False},  # q=2, D0=100, Rout=4000
    "3998": {"series": "A_headon", "extra": False},  # q=3, D0=100, Rout=4000
    "3985": {"series": "A_headon_bdry", "extra": False},  # q=1, D0=100, Rout=1300
    "3988": {"series": "A_headon_bdry", "extra": False},  # q=1, D0=100, Rout=2300
    # Series B: AlmostHeadOn (SXS:BBH:3873-3890, q=1 & q=1.5, chi_f=0..0.74)
    "3873": {"series": "B_almost_ho", "extra": True},
    "3877": {"series": "B_almost_ho", "extra": True},
    "3879": {"series": "B_almost_ho", "extra": False},
    "3881": {"series": "B_almost_ho", "extra": True},
    "3883": {"series": "B_almost_ho", "extra": False},
    "3885": {"series": "B_almost_ho", "extra": True},
    "3887": {"series": "B_almost_ho", "extra": False},
    "3889": {"series": "B_almost_ho", "extra": True},
    "3874": {"series": "B_almost_ho_q15", "extra": False},
    "3878": {"series": "B_almost_ho_q15", "extra": False},
    "3882": {"series": "B_almost_ho_q15", "extra": False},
    "3886": {"series": "B_almost_ho_q15", "extra": False},
    "3890": {"series": "B_almost_ho_q15", "extra": False},
    # Series C: Bound eccentric (nonspinning & spinning, e=0.06..0.80)
    "2527": {"series": "C_ecc_nospin", "extra": False},  # q=1, e=0.799, dt_pm=599 Mf! (extra=95MB skipped)
    "2526": {"series": "C_ecc_nospin", "extra": False},  # q=1, e=0.712
    "2524": {"series": "C_ecc_nospin", "extra": False},  # q=1, e=0.702
    "2550": {"series": "C_ecc_nospin", "extra": False},  # q=4, e=0.702
    "1362": {"series": "C_ecc_nospin", "extra": False},  # q=1, e=0.353
    "1363": {"series": "C_ecc_nospin", "extra": False},  # q=1, e=0.351
    "1360": {"series": "C_ecc_nospin", "extra": False},  # q=1, e=0.268
    "1355": {"series": "C_ecc_nospin", "extra": False},  # q=1, e=0.095
    "1136": {"series": "C_ecc_spin", "extra": True},     # q=1, e=0.127, chi_eff=-0.75, dt_pm=322 Mf!
    "0324": {"series": "C_ecc_spin", "extra": False},    # q=1.22, e=0.310, s1z=+0.33, s2z=-0.44
    "1169": {"series": "C_ecc_spin", "extra": False},    # q=3, e=0.062, chi_eff=-0.675
    "1149": {"series": "C_ecc_spin", "extra": False},    # q=3, e=0.068, chi_eff=+0.675
    # Series D: Quasicircular (nonspinning & spinning)
    "3188": {"series": "D_qc_spin", "extra": False},     # precessing QC q=1
    "0156": {"series": "D_qc_spin", "extra": False},     # q=1, chi_eff=-0.949
    "0158": {"series": "D_qc_spin", "extra": False},     # q=1, chi_eff=+0.970
    "1137": {"series": "D_qc_spin", "extra": False},     # q=1, chi_eff=-0.969
    "0001": {"series": "D_qc_nospin", "extra": False},   # q=1, nonspinning
}

# Bondi CCE catalog entries (CaltechDATA record dg36q-8nm21)
CCE_ZIPS = [
    "bbh_q1_nospin.zip",
    "bbh_q1_antialigned_chi0_6.zip",
    "bbh_q1_aligned_chi0_6.zip",
    "bbh_q1_superkick.zip",
    "bbh_q4_nospin.zip",
    "bbh_q4_antialigned_chi0_4.zip",
]


def curl_download(url: str, dst: Path, timeout: int = 60) -> None:
    if dst.exists() and dst.stat().st_size > 100:
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".part")
    subprocess.check_call(["curl", "-sSL", "--fail", "-m", str(timeout), url, "-o", str(tmp)])
    tmp.replace(dst)


def find_caltech_record(sid: str):
    """Look up CaltechDATA record for SXS:BBH:{sid} using exact title match."""
    # Try multiple queries because CaltechDATA search ranks short numbers differently
    for q in (f"%22SXS%3ABBH%3A{sid}%22", f"{sid}", f"BBH+{sid}"):
        url = f"https://data.caltech.edu/api/records?q={q}&size=25"
        try:
            raw = subprocess.check_output(["curl", "-sSL", "-m", "20", url])
            d = json.loads(raw)
        except Exception:
            continue
        for h in d.get("hits", {}).get("hits", []):
            title = h.get("metadata", {}).get("title", "")
            if title.endswith(f"SXS:BBH:{sid}") or f"SXS:BBH:{sid} " in title:
                return h["id"], h.get("files", {}).get("entries", {})
    return None, {}


def extract_zip_members_via_range(zip_name: str, largest_n_radii: int = 2) -> list[str]:
    """Extract only metadata.json + largest worldtube radii News/Strain/Psi4 from a CaltechDATA OSN S3 zip."""
    import re
    out_dir = DATA_DIR / "cce" / zip_name.replace(".zip", "")
    out_dir.mkdir(parents=True, exist_ok=True)
    url = f"https://data.caltech.edu/records/dg36q-8nm21/files/{zip_name}?download=1"
    def get_s3url():
        u = subprocess.check_output(["curl", "-sS", "-o", "/dev/null", "-w", "%{redirect_url}", url]).decode().strip()
        if not u.startswith("http"):
            raise RuntimeError(f"Failed redirect for {zip_name}")
        return u
    s3url = get_s3url()

    def range_get(start: int, end: int) -> bytes:
        nonlocal s3url
        try:
            return subprocess.check_output(
                ["curl", "-sSL", "--fail", "-m", "90", "-r", f"{start}-{end}", s3url]
            )
        except subprocess.CalledProcessError:
            s3url = get_s3url()
            return subprocess.check_output(
                ["curl", "-sSL", "--fail", "-m", "90", "-r", f"{start}-{end}", s3url]
            )

    p = subprocess.check_output(["curl", "-sSL", "-D", "-", "-o", "/dev/null", "-r", "0-0", s3url]).decode("latin1")
    size = None
    for line in p.splitlines():
        if line.lower().startswith("content-range:"):
            size = int(line.split("/")[-1].strip())
    if size is None:
        raise RuntimeError(f"No Content-Range for {zip_name}")

    tail = min(size, 131072)
    buf = range_get(size - tail, size - 1)
    eocd = buf.rfind(b"PK\x05\x06")
    if eocd < 0:
        raise RuntimeError(f"EOCD not found in {zip_name}")
    cd_size, cd_offset = struct.unpack("<II", buf[eocd + 12 : eocd + 20])
    if cd_offset >= size - tail:
        cd_buf = buf[cd_offset - (size - tail) : cd_offset - (size - tail) + cd_size]
    else:
        cd_buf = range_get(cd_offset, cd_offset + cd_size - 1)

    members = []
    radii = set()
    pos = 0
    while pos < len(cd_buf) and cd_buf[pos : pos + 4] == b"PK\x01\x02":
        method = struct.unpack("<H", cd_buf[pos + 10 : pos + 12])[0]
        comp_sz, uncomp_sz, fn_len, ex_len, cm_len = struct.unpack("<IIHHH", cd_buf[pos + 20 : pos + 34])
        lh_offset = struct.unpack("<I", cd_buf[pos + 42 : pos + 46])[0]
        fn = cd_buf[pos + 46 : pos + 46 + fn_len].decode("utf-8", "ignore")
        pos += 46 + fn_len + ex_len + cm_len
        if "__MACOSX" in fn or fn.endswith("/"):
            continue
        m = re.search(r"_BondiCce_R(\d{4})\.(h5|json)$", fn)
        if m:
            radii.add(m.group(1))
        members.append((fn, method, comp_sz, uncomp_sz, lh_offset))

    top_radii = sorted(radii)[-largest_n_radii:]
    rmax = top_radii[-1] if top_radii else ""
    def want(fn: str) -> bool:
        if fn.endswith("/metadata.json"):
            return True
        for r in top_radii:
            if f"r2News_BondiCce_R{r}." in fn:
                return True
        if rmax and (f"rhOverM_BondiCce_R{rmax}." in fn or f"rMPsi4_BondiCce_R{rmax}." in fn):
            return True
        return False

    extracted = []
    for fn, method, comp_sz, uncomp_sz, lh_offset in members:
        if not want(fn):
            continue
        rel = "/".join(fn.split("/")[1:])
        dst = out_dir / rel
        if dst.exists() and dst.stat().st_size == uncomp_sz:
            extracted.append(str(rel))
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        lh = range_get(lh_offset, lh_offset + 29)
        l_fn_len, l_ex_len = struct.unpack("<HH", lh[26:30])
        data_start = lh_offset + 30 + l_fn_len + l_ex_len
        comp_data = range_get(data_start, data_start + comp_sz - 1)
        if method == 0:
            raw = comp_data
        elif method == 8:
            raw = zlib.decompress(comp_data, -15)
        else:
            raise RuntimeError(f"Unsupported zip method {method} for {fn}")
        dst.write_bytes(raw)
        extracted.append(str(rel))
    return extracted


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    if not SIMS_JSON.exists():
        curl_download(SIMS_URL, SIMS_JSON, timeout=60)
    sims = json.loads(SIMS_JSON.read_text())

    # Copy any previously fetched files from .tmp/PC-002462/ into data/sxs/
    sxs_dir = DATA_DIR / "sxs"
    sxs_dir.mkdir(parents=True, exist_ok=True)
    tmp_root = ROOT / ".tmp" / "PC-002462"
    for p in tmp_root.glob("*_Lev*"):
        dst = sxs_dir / p.name
        if not dst.exists() and p.is_file():
            os.link(p, dst)

    manifest = {"sxs": {}, "cce": {}}
    for sid, cfg in SXS_SERIES.items():
        key = f"SXS:BBH:{sid}"
        if key not in sims:
            print(f"[SKIP] {key} not in simulations_v3.json")
            continue
        levs = sorted(sims[key]["lev_numbers"])
        keep_levs = levs[-3:] if len(levs) >= 3 else levs
        # Check if all Strain_N2 already cached
        all_cached = all((sxs_dir / f"{sid}_Lev{lv}_Strain_N2.h5").exists() for lv in keep_levs[-2:])
        rid, ent = find_caltech_record(sid) if (not all_cached or cfg["extra"]) else ("cached", {})
        if rid is None:
            print(f"[MISS] {key} not found on CaltechDATA")
            continue
        got_files = []
        if rid != "cached":
            for lv in keep_levs:
                for base in (f"Lev{lv}:Strain_N2.h5", f"Lev{lv}:Strain_N2.json", f"Lev{lv}:metadata.json"):
                    if base in ent:
                        dst = sxs_dir / f"{sid}_{base.replace(':', '_')}"
                        curl_download(f"https://data.caltech.edu/records/{rid}/files/{base}?download=1", dst, timeout=45)
                        got_files.append(dst.name)
            lv_hi = keep_levs[-1]
            if cfg["extra"]:
                for base in (f"Lev{lv_hi}:ExtraWaveforms.h5", f"Lev{lv_hi}:ExtraWaveforms.json"):
                    if base in ent and ent[base]["size"] < 60_000_000:
                        dst = sxs_dir / f"{sid}_{base.replace(':', '_')}"
                        curl_download(f"https://data.caltech.edu/records/{rid}/files/{base}?download=1", dst, timeout=60)
                        got_files.append(dst.name)
        manifest["sxs"][sid] = {"series": cfg["series"], "rid": rid, "levs": keep_levs, "files": got_files}
        print(f"[OK] {key} ({cfg['series']}) rid={rid} levs={keep_levs}")

    for zn in CCE_ZIPS:
        try:
            ext = extract_zip_members_via_range(zn, largest_n_radii=2)
            manifest["cce"][zn] = ext
            print(f"[CCE OK] {zn}: {len(ext)} files")
        except Exception as e:
            print(f"[CCE ERR] {zn}: {e}")

    (DATA_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print("Wrote", DATA_DIR / "manifest.json")


if __name__ == "__main__":
    main()

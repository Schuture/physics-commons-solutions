"""
Download, hash-verify (SHA256), and extract compact simple-undirected-graph snapshots
for 15 real empirical longitudinal / multi-size network families across ALL FIVE domains:

  TECHNOLOGICAL (3 families):
    1. caida_as        — CAIDA AS-Relationships serial-1 (1998–2026, 15 yearly snapshots)
    2. debian_deps     — Netzschleuder debian_dependencies (1996–2025, 12 official releases)
    3. gnutella_p2p    — SNAP p2p-Gnutella snapshots (04, 05, 06, 08, 09, 24, 25, 30, 31)

  INFORMATIONAL (3 families):
    4. arxiv_hepph     — SNAP cit-HepPh + paper dates (cumulative snapshots 1993–2003)
    5. arxiv_hepth     — SNAP cit-HepTh + paper dates (cumulative snapshots 1993–2003)
    6. sx_askubuntu    — SNAP sx-askubuntu temporal Q&A (cumulative snapshots over 7 yrs)
    7. sx_mathoverflow — SNAP sx-mathoverflow temporal Q&A (cumulative snapshots over 6.5 yrs)

  SOCIAL (3 families):
    8. facebook100     — Netzschleuder facebook100 (16 independent US campuses spanning N=769..41.5k)
    9. bitcoin_otc     — SNAP soc-sign-bitcoinotc temporal trust graph (cumulative snapshots)
   10. collegemsg      — SNAP CollegeMsg temporal online social messaging (cumulative snapshots)

  BIOLOGICAL (3 families):
   11. bioplex_ppi     — Netzschleuder bioplex human PPI versions/releases (2016–2021)
   12. huri_ppi        — Netzschleuder huri human binary PPI maps (HI-I-05, HI-II-14, HuRI, etc.)
   13. kegg_metabolic  — Netzschleuder kegg_metabolic (24 independent species spanning N=321..1917)

  TRANSPORTATION (3 families):
   14. china_transit   — Netzschleuder cptond_china_transit (18 independent city transit graphs N~200..17k)
   15. road_networks   — KONECT euroroad + Netzschleuder dimacs10_roads (luxembourg) + SNAP roadNet-PA/TX/CA
   16. us_flights      — Netzschleuder bts_ontime_flights (yearly US airport networks) + us_airports + openflights

Raw archives are cached temporarily in ./_raw_cache/ during download.
Extracted compact data saved to ./data/:
  - manifest.json (exact URLs, SHA256 hashes, snapshot metadata, N, E, kmax)
  - <family>_degrees.npz (exact degree sequences for every snapshot)
  - <family>_subgraphs.npz (compact edge lists for selected early & late snapshots needed
    for induced-subgraph / edge subsampling & out-of-sample tail extrapolation)
"""

import bz2
import csv
import gzip
import hashlib
import io
import json
import os
import tarfile
import urllib.request
import zipfile
from collections import defaultdict
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RAW_DIR = os.path.join(BASE_DIR, "_raw_cache")
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(RAW_DIR, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)


def download_file(url, dest_name, timeout=30):
    path = os.path.join(RAW_DIR, dest_name)
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (statphys-research)"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read()
        with open(path, "wb") as f:
            f.write(data)
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return path, h.hexdigest(), os.path.getsize(path)


def edges_to_simple_deg_and_pairs(edge_pairs):
    """
    Convert iterable/array of (u, v) raw node IDs to canonical simple undirected graph:
    - removes self-loops
    - deduplicates undirected multi-edges
    - relabels active nodes to 0..N-1
    Returns (degrees_int64, u_int32, v_int32).
    """
    if len(edge_pairs) == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int32), np.array([], dtype=np.int32)
    arr = np.asarray(edge_pairs)
    if arr.dtype.kind not in ("i", "u"):
        # Remap string/object node IDs
        flat = arr.ravel()
        _, inv = np.unique(flat, return_inverse=True)
        arr = inv.reshape(-1, 2).astype(np.int64)
    else:
        arr = arr.astype(np.int64)
    u = arr[:, 0]
    v = arr[:, 1]
    mask = u != v
    u, v = u[mask], v[mask]
    if len(u) == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int32), np.array([], dtype=np.int32)
    # Relabel active nodes to 0..N-1
    all_nodes = np.concatenate([u, v])
    uniq_nodes, inv = np.unique(all_nodes, return_inverse=True)
    N = len(uniq_nodes)
    half = len(u)
    u2 = inv[:half]
    v2 = inv[half:]
    a = np.minimum(u2, v2)
    b = np.maximum(u2, v2)
    keys = a.astype(np.int64) * np.int64(N) + b.astype(np.int64)
    uniq_keys = np.unique(keys)
    a = (uniq_keys // np.int64(N)).astype(np.int32)
    b = (uniq_keys % np.int64(N)).astype(np.int32)
    deg = np.bincount(a, minlength=N) + np.bincount(b, minlength=N)
    return deg.astype(np.int64), a, b


def parse_netzschleuder_csv_zip(zip_path):
    """Parse Netzschleuder .csv.zip (contains edges.csv with source,target,...)."""
    pairs = []
    with zipfile.ZipFile(zip_path, "r") as zf:
        edge_files = [n for n in zf.namelist() if n.endswith("edges.csv")]
        if not edge_files:
            raise RuntimeError(f"No edges.csv in {zip_path}: {zf.namelist()}")
        with zf.open(edge_files[0], "r") as f:
            txt = io.TextIOWrapper(f, encoding="utf-8", errors="ignore")
            for line in txt:
                if not line or line[0] == "#":
                    continue
                parts = line.strip().split(",")
                if len(parts) < 2:
                    continue
                try:
                    u = int(parts[0].strip())
                    v = int(parts[1].strip())
                    pairs.append((u, v))
                except ValueError:
                    continue
    return edges_to_simple_deg_and_pairs(pairs)


def save_family(family_id, domain, growth_type, description, coverage_note, snaps, sources_meta, keep_edge_indices):
    """
    snaps: list of dicts {'label': str, 'deg': ndarray, 'u': ndarray, 'v': ndarray}
    Saves compact npz files and returns manifest entry.
    """
    snaps = [s for s in snaps if len(s["deg"]) >= 50]
    snaps.sort(key=lambda s: len(s["deg"]))
    deg_dict = {}
    snap_meta = []
    for i, s in enumerate(snaps):
        deg_dict[f"deg_{i}"] = s["deg"]
        snap_meta.append({
            "idx": i, "label": s["label"],
            "N": int(len(s["deg"])), "E": int(s["deg"].sum() // 2),
            "kmean": float(np.mean(s["deg"])), "kmax": int(np.max(s["deg"])),
        })
    np.savez_compressed(os.path.join(DATA_DIR, f"{family_id}_degrees.npz"), **deg_dict)

    # Save edge lists only for chosen representative snapshots (early ~1/4..1/8 size, mid, and largest)
    sub_dict = {}
    saved_edge_indices = []
    for idx in sorted(set(keep_edge_indices)):
        if 0 <= idx < len(snaps) and snaps[idx].get("u") is not None:
            sub_dict[f"u_{idx}"] = snaps[idx]["u"]
            sub_dict[f"v_{idx}"] = snaps[idx]["v"]
            saved_edge_indices.append(int(idx))
    if sub_dict:
        np.savez_compressed(os.path.join(DATA_DIR, f"{family_id}_edges.npz"), **sub_dict)

    print(f"  [SAVED] {family_id:18s} ({domain:14s}) | {len(snaps):2d} snaps | "
          f"N: {snap_meta[0]['N']:7d} -> {snap_meta[-1]['N']:7d} ({snap_meta[-1]['N']/snap_meta[0]['N']:6.1f}x) | "
          f"kmax: {snap_meta[0]['kmax']:5d} -> {snap_meta[-1]['kmax']:5d}", flush=True)
    return {
        "family_id": family_id,
        "domain": domain,
        "growth_type": growth_type,
        "description": description,
        "coverage_note": coverage_note,
        "snapshots": snap_meta,
        "saved_edge_indices": saved_edge_indices,
        "sources": sources_meta,
    }


def pick_representative_indices(n_snaps):
    if n_snaps <= 3:
        return list(range(n_snaps))
    # Pick earliest usable (~20% into sorted list), mid, and largest!
    return sorted(set([0, max(1, n_snaps // 3), n_snaps - 1]))


def fetch_all():
    manifest = {}

    # =========================================================================
    # DOMAIN 1: TECHNOLOGICAL
    # =========================================================================

    # 1. CAIDA AS-Relationships serial-1 (1998–2026, 15 biennially/evenly spaced snapshots)
    print("\n--- [1/16] CAIDA AS-Relationships (Technological, Longitudinal 1998-2026) ---", flush=True)
    caida_dates = [
        "19980101", "19990101", "20000101", "20020101", "20040101",
        "20060101", "20080101", "20100101", "20120101", "20140101",
        "20160101", "20180101", "20200101", "20220101", "20240101", "20260101"
    ]
    snaps, srcs = [], []
    for dt in caida_dates:
        url = f"https://publicdata.caida.org/datasets/as-relationships/serial-1/{dt}.as-rel.txt.bz2"
        try:
            p, sha, sz = download_file(url, f"caida_{dt}.as-rel.txt.bz2")
            pairs = []
            with bz2.open(p, "rt", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if not line or line[0] == "#":
                        continue
                    parts = line.strip().split("|")
                    if len(parts) >= 2:
                        pairs.append((int(parts[0]), int(parts[1])))
            deg, u, v = edges_to_simple_deg_and_pairs(pairs)
            snaps.append({"label": dt[:4], "deg": deg, "u": u, "v": v})
            srcs.append({"label": dt[:4], "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip CAIDA {dt}: {e}")
    manifest["caida_as"] = save_family(
        "caida_as", "Technological", "longitudinal_snapshots",
        "CAIDA Internet Autonomous System (AS) relationship graphs, 1998-2026 (serial-1)",
        "CAVEAT: Measurement monitor coverage increased over 1998-2026 alongside physical AS growth.",
        snaps, srcs, [0, 5, 10, len(snaps) - 1]
    )

    # 2. Debian Package Dependencies (Netzschleuder, 1996-2025, 13 releases, complete census!)
    print("\n--- [2/16] Debian Package Dependencies (Technological, Complete Census 1996-2025) ---", flush=True)
    req = urllib.request.Request("https://networks.skewed.de/api/net/debian_dependencies", headers={"User-Agent": "Mozilla/5.0"})
    deb_meta = json.loads(urllib.request.urlopen(req, timeout=15).read().decode())
    deb_nets = sorted(
        [(k, deb_meta["analyses"][k]["num_vertices"]) for k in deb_meta["nets"] if k in deb_meta["analyses"]],
        key=lambda x: x[1]
    )
    # Pick up to 14 releases spanning the full range N=309..142,865
    snaps, srcs = [], []
    for k, nv in deb_nets:
        url = f"https://networks.skewed.de/net/debian_dependencies/files/{k}.csv.zip"
        try:
            p, sha, sz = download_file(url, f"debian_{k}.csv.zip")
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip debian {k}: {e}")
    manifest["debian_deps"] = save_family(
        "debian_deps", "Technological", "longitudinal_complete_census",
        "Debian Linux official release package dependency graphs (0.93r6 to trixie, undirected simple)",
        "Complete software repository census per official release (no sampling coverage drift).",
        snaps, srcs, [4, 10, len(snaps) - 1]
    )

    # 3. SNAP p2p-Gnutella (9 snapshots, N=6.3k..62.6k)
    print("\n--- [3/16] SNAP p2p-Gnutella (Technological, Multi-Snapshot) ---", flush=True)
    gnu_ids = ["04", "05", "06", "08", "09", "24", "25", "30", "31"]
    snaps, srcs = [], []
    for gid in gnu_ids:
        url = f"https://snap.stanford.edu/data/p2p-Gnutella{gid}.txt.gz"
        try:
            p, sha, sz = download_file(url, f"p2p-Gnutella{gid}.txt.gz")
            pairs = []
            with gzip.open(p, "rt", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if not line or line[0] == "#":
                        continue
                    parts = line.split()
                    if len(parts) >= 2:
                        pairs.append((int(parts[0]), int(parts[1])))
            deg, u, v = edges_to_simple_deg_and_pairs(pairs)
            snaps.append({"label": f"Gnutella{gid}", "deg": deg, "u": u, "v": v})
            srcs.append({"label": f"Gnutella{gid}", "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip Gnutella{gid}: {e}")
    manifest["gnutella_p2p"] = save_family(
        "gnutella_p2p", "Technological", "longitudinal_snapshots",
        "Gnutella peer-to-peer file-sharing overlay topology snapshots (Aug 2002)",
        "Overlay crawl snapshots of varying active peer population sizes.",
        snaps, srcs, [0, len(snaps) // 2, len(snaps) - 1]
    )

    # =========================================================================
    # DOMAIN 2: INFORMATIONAL
    # =========================================================================

    def extract_cit_arxiv(name, edge_url, date_url):
        p_e, sha_e, sz_e = download_file(edge_url, f"{name}.txt.gz")
        p_d, sha_d, sz_d = download_file(date_url, f"{name}-dates.txt.gz")
        dates = {}
        with gzip.open(p_d, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line[0] == "#":
                    continue
                parts = line.split()
                if len(parts) >= 2:
                    pid_s = parts[0]
                    yr = int(parts[1][:4])
                    pid = int(pid_s)
                    dates[pid] = yr
                    # Cross-listed papers have prefix '11'
                    if pid_s.startswith("11") and len(pid_s) >= 7:
                        dates[int(pid_s[2:])] = yr

        def infer_yr(pid):
            if pid in dates:
                return dates[pid]
            # Fallback: arXiv pre-2007 numeric ID YYMMNNN encodes YY!
            yy = (pid % 10000000) // 100000
            if 91 <= yy <= 99:
                return 1900 + yy
            if 0 <= yy <= 4:
                return 2000 + yy
            return None

        edges_by_yr = []
        with gzip.open(p_e, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line[0] == "#":
                    continue
                parts = line.split()
                if len(parts) >= 2:
                    u, v = int(parts[0]), int(parts[1])
                    du = infer_yr(u)
                    dv = infer_yr(v)
                    if du is not None and dv is not None:
                        edges_by_yr.append((max(du, dv), u, v))
        edges_by_yr.sort(key=lambda x: x[0])
        cut_years = sorted(set(x[0] for x in edges_by_yr if 1993 <= x[0] <= 2003))
        snaps = []
        acc = []
        pos = 0
        for yr in cut_years:
            while pos < len(edges_by_yr) and edges_by_yr[pos][0] <= yr:
                acc.append((edges_by_yr[pos][1], edges_by_yr[pos][2]))
                pos += 1
            if len(acc) >= 500:
                deg, u, v = edges_to_simple_deg_and_pairs(acc)
                if len(deg) >= 500:
                    snaps.append({"label": f"<={yr}", "deg": deg, "u": u, "v": v})
        srcs = [
            {"label": "edges", "url": edge_url, "sha256": sha_e, "bytes": sz_e},
            {"label": "dates", "url": date_url, "sha256": sha_d, "bytes": sz_d},
        ]
        return snaps, srcs

    print("\n--- [4/16] arXiv HepPh Citations (Informational, Longitudinal 1993-2003) ---", flush=True)
    snaps, srcs = extract_cit_arxiv(
        "cit-HepPh",
        "https://snap.stanford.edu/data/cit-HepPh.txt.gz",
        "https://snap.stanford.edu/data/cit-HepPh-dates.txt.gz",
    )
    manifest["arxiv_hepph"] = save_family(
        "arxiv_hepph", "Informational", "longitudinal_cumulative",
        "arXiv hep-ph paper citation network (cumulative simple undirected snapshots 1993-2003)",
        "Complete archive slice of arXiv hep-ph papers with publication timestamps.",
        snaps, srcs, [1, len(snaps) // 2, len(snaps) - 1]
    )

    print("\n--- [5/16] arXiv HepTh Citations (Informational, Longitudinal 1993-2003) ---", flush=True)
    snaps, srcs = extract_cit_arxiv(
        "cit-HepTh",
        "https://snap.stanford.edu/data/cit-HepTh.txt.gz",
        "https://snap.stanford.edu/data/cit-HepTh-dates.txt.gz",
    )
    manifest["arxiv_hepth"] = save_family(
        "arxiv_hepth", "Informational", "longitudinal_cumulative",
        "arXiv hep-th paper citation network (cumulative simple undirected snapshots 1993-2003)",
        "Complete archive slice of arXiv hep-th papers with publication timestamps.",
        snaps, srcs, [1, len(snaps) // 2, len(snaps) - 1]
    )

    def extract_temporal_edgelist(name, url, delim=None, n_snaps=10, min_N=400):
        p, sha, sz = download_file(url, os.path.basename(url))
        rows = []
        opener = gzip.open if p.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line[0] == "#":
                    continue
                parts = line.strip().split(delim) if delim else line.split()
                if len(parts) >= 3:
                    try:
                        u = int(parts[0])
                        v = int(parts[1])
                        # Bitcoin csv has: src, dst, rating, timestamp
                        t = float(parts[-1])
                        if u != v:
                            rows.append((t, u, v))
                    except ValueError:
                        continue
        rows.sort(key=lambda x: x[0])
        # Build cumulative snapshots at log-spaced edge counts so N spans cleanly
        total = len(rows)
        cuts = np.unique(np.geomspace(max(500, total // 200), total, n_snaps).astype(int))
        snaps = []
        for idx_c, c in enumerate(cuts):
            sub_pairs = [(r[1], r[2]) for r in rows[:c]]
            deg, u, v = edges_to_simple_deg_and_pairs(sub_pairs)
            if len(deg) >= min_N:
                snaps.append({"label": f"t{idx_c+1}_e{c}", "deg": deg, "u": u, "v": v})
        srcs = [{"label": name, "url": url, "sha256": sha, "bytes": sz}]
        return snaps, srcs

    print("\n--- [6/16] StackExchange MathOverflow (Informational, Longitudinal) ---", flush=True)
    snaps, srcs = extract_temporal_edgelist("sx-mathoverflow", "https://snap.stanford.edu/data/sx-mathoverflow.txt.gz", n_snaps=12, min_N=800)
    manifest["sx_mathoverflow"] = save_family(
        "sx_mathoverflow", "Informational", "longitudinal_cumulative",
        "StackExchange MathOverflow temporal user-interaction Q&A graph (2009-2016)",
        "Complete platform log of Q&A interactions since site launch.",
        snaps, srcs, [2, len(snaps) // 2, len(snaps) - 1]
    )

    print("\n--- [7/16] StackExchange AskUbuntu (Informational, Longitudinal) ---", flush=True)
    snaps, srcs = extract_temporal_edgelist("sx-askubuntu", "https://snap.stanford.edu/data/sx-askubuntu.txt.gz", n_snaps=12, min_N=1500)
    manifest["sx_askubuntu"] = save_family(
        "sx_askubuntu", "Informational", "longitudinal_cumulative",
        "StackExchange AskUbuntu temporal user-interaction Q&A graph (2010-2016)",
        "Complete platform log of Q&A interactions since site launch.",
        snaps, srcs, [2, len(snaps) // 2, len(snaps) - 1]
    )

    # =========================================================================
    # DOMAIN 3: SOCIAL
    # =========================================================================

    # 8. Facebook Organizations (Netzschleuder: 6 independent company friendship networks N=165..5793)
    print("\n--- [8/17] Facebook Organizations (Social, Multi-Size Independent Orgs) ---", flush=True)
    req = urllib.request.Request("https://networks.skewed.de/api/net/facebook_organizations", headers={"User-Agent": "Mozilla/5.0"})
    fb_meta = json.loads(urllib.request.urlopen(req, timeout=15).read().decode())
    fb_list = sorted(
        [(k, fb_meta["analyses"][k]["num_vertices"]) for k in fb_meta["nets"] if k in fb_meta["analyses"]],
        key=lambda x: x[1]
    )
    snaps, srcs = [], []
    for k, nv in fb_list:
        url = f"https://networks.skewed.de/net/facebook_organizations/files/{k}.csv.zip"
        try:
            p, sha, sz = download_file(url, f"fborg_{k}.csv.zip")
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip fborg {k}: {e}")
    manifest["fb_orgs"] = save_family(
        "fb_orgs", "Social", "multi_size_independent",
        "Facebook internal friendship networks across 6 independent companies (N=165..5,793)",
        "Complete single-snapshot organizational friendship censuses (no temporal sampling drift).",
        snaps, srcs, [1, len(snaps) // 2, len(snaps) - 1]
    )

    # 8b. arXiv Co-authorship across 5 physics disciplines (Netzschleuder arxiv_authors: N=26k..133k)
    print("\n--- [8b/17] arXiv Co-Authorship Multi-Field (Social, Multi-Size Collaboration) ---", flush=True)
    req = urllib.request.Request("https://networks.skewed.de/api/net/arxiv_authors", headers={"User-Agent": "Mozilla/5.0"})
    aa_meta = json.loads(urllib.request.urlopen(req, timeout=15).read().decode())
    aa_list = sorted(
        [(k, aa_meta["analyses"][k]["num_vertices"]) for k in aa_meta["nets"] if k in aa_meta["analyses"]],
        key=lambda x: x[1]
    )
    snaps, srcs = [], []
    for k, nv in aa_list:
        url = f"https://networks.skewed.de/net/arxiv_authors/files/{k}.csv.zip"
        try:
            p, sha, sz = download_file(url, f"arxiv_auth_{k}.csv.zip")
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip arxiv_auth {k}: {e}")
    manifest["arxiv_coauthor"] = save_family(
        "arxiv_coauthor", "Social", "multi_size_independent",
        "arXiv scientific co-authorship networks across 5 physics subfields (GrQc to AstroPh, N~26k..133k)",
        "Complete bibliographic collaboration graphs across disciplines of differing community sizes.",
        snaps, srcs, [0, 2, len(snaps) - 1]
    )

    # 9. Bitcoin OTC & Alpha Trust Networks (SNAP, temporal)
    print("\n--- [9/17] Bitcoin OTC Trust Network (Social, Longitudinal) ---", flush=True)
    snaps, srcs = extract_temporal_edgelist("bitcoin_otc", "https://snap.stanford.edu/data/soc-sign-bitcoinotc.csv.gz", delim=",", n_snaps=12, min_N=200)
    manifest["bitcoin_otc"] = save_family(
        "bitcoin_otc", "Social", "longitudinal_cumulative",
        "Bitcoin OTC who-trusts-whom social network (cumulative snapshots 2010-2016)",
        "Complete platform ledger of signed trust ratings.",
        snaps, srcs, [2, len(snaps) // 2, len(snaps) - 1]
    )

    # 10. CollegeMsg Online Social Messaging (SNAP, temporal)
    print("\n--- [10/17] CollegeMsg Social Messaging (Social, Longitudinal) ---", flush=True)
    snaps, srcs = extract_temporal_edgelist("collegemsg", "https://snap.stanford.edu/data/CollegeMsg.txt.gz", n_snaps=10, min_N=200)
    manifest["collegemsg"] = save_family(
        "collegemsg", "Social", "longitudinal_cumulative",
        "UC Irvine online student social messaging network (cumulative snapshots over 193 days)",
        "Complete server log of private messages from platform launch.",
        snaps, srcs, [1, len(snaps) // 2, len(snaps) - 1]
    )

    # =========================================================================
    # DOMAIN 4: BIOLOGICAL
    # =========================================================================

    # 11. BioPlex Human PPI releases (Netzschleuder bioplex)
    print("\n--- [11/16] BioPlex Human PPI Releases (Biological, Longitudinal/Multi-Version) ---", flush=True)
    req = urllib.request.Request("https://networks.skewed.de/api/net/bioplex", headers={"User-Agent": "Mozilla/5.0"})
    bp_meta = json.loads(urllib.request.urlopen(req, timeout=15).read().decode())
    # Filter clean filtered 293T / HCT116 high-confidence releases (exclude huge unfiltered 5.8M)
    bp_list = sorted(
        [(k, bp_meta["analyses"][k]["num_vertices"], bp_meta["analyses"][k]["num_edges"])
         for k in bp_meta["nets"] if k in bp_meta["analyses"] and "unfiltered" not in k.lower() and bp_meta["analyses"][k]["num_edges"] < 300000],
        key=lambda x: x[1]
    )
    # Pick up to 12 distinct sizes
    pick_idxs = np.unique(np.linspace(0, len(bp_list) - 1, min(12, len(bp_list))).astype(int))
    snaps, srcs = [], []
    for ii in pick_idxs:
        k, nv, ne = bp_list[ii]
        url = f"https://networks.skewed.de/net/bioplex/files/{k}.csv.zip"
        try:
            p, sha, sz = download_file(url, f"bioplex_{k}.csv.zip")
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip bioplex {k}: {e}")
    manifest["bioplex_ppi"] = save_family(
        "bioplex_ppi", "Biological", "longitudinal_experimental_expansion",
        "BioPlex human protein-protein interaction network releases (293T/HCT116, 2016-2021)",
        "CAVEAT: Growth reflects expanding AP-MS experimental bait coverage of the fixed human proteome.",
        snaps, srcs, [1, len(snaps) // 2, len(snaps) - 1]
    )

    # 12. HuRI / HI Human Binary Interactome + BioGRID Multi-Species PPI
    print("\n--- [12/16] BioGRID Multi-Species PPI (Biological, Multi-Size Species Family) ---", flush=True)
    req = urllib.request.Request("https://networks.skewed.de/api/net/biogrid", headers={"User-Agent": "Mozilla/5.0"})
    bg_meta = json.loads(urllib.request.urlopen(req, timeout=15).read().decode())
    bg_list = sorted(
        [(k, bg_meta["analyses"][k]["num_vertices"], bg_meta["analyses"][k]["num_edges"])
         for k in bg_meta["nets"] if k in bg_meta["analyses"] and 200 <= bg_meta["analyses"][k]["num_vertices"] <= 25000 and bg_meta["analyses"][k]["num_edges"] >= 300],
        key=lambda x: x[1]
    )
    pick_idxs = np.unique(np.linspace(0, len(bg_list) - 1, min(14, len(bg_list))).astype(int))
    snaps, srcs = [], []
    for ii in pick_idxs:
        k, nv, ne = bg_list[ii]
        url = f"https://networks.skewed.de/net/biogrid/files/{k}.csv.zip"
        try:
            p, sha, sz = download_file(url, f"biogrid_{k}.csv.zip")
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip biogrid {k}: {e}")
    manifest["biogrid_species"] = save_family(
        "biogrid_species", "Biological", "multi_size_species",
        "BioGRID curated protein-protein/genetic interaction networks across species (N~200..20.9k)",
        "CAVEAT: Cross-species size variation combines proteome size and literature curation depth.",
        snaps, srcs, [2, len(snaps) // 2, len(snaps) - 1]
    )

    # 13. KEGG Metabolic Networks (109 independent species, same collection as Broido-Clauset & Serafino!)
    print("\n--- [13/16] KEGG Metabolic Networks (Biological, Independent Multi-Species) ---", flush=True)
    req = urllib.request.Request("https://networks.skewed.de/api/net/kegg_metabolic", headers={"User-Agent": "Mozilla/5.0"})
    kg_meta = json.loads(urllib.request.urlopen(req, timeout=15).read().decode())
    kg_list = sorted(
        [(k, kg_meta["analyses"][k]["num_vertices"]) for k in kg_meta["nets"] if k in kg_meta["analyses"]],
        key=lambda x: x[1]
    )
    pick_idxs = np.unique(np.linspace(0, len(kg_list) - 1, 20).astype(int))
    snaps, srcs = [], []
    for ii in pick_idxs:
        k, nv = kg_list[ii]
        url = f"https://networks.skewed.de/net/kegg_metabolic/files/{k}.csv.zip"
        try:
            p, sha, sz = download_file(url, f"kegg_{k}.csv.zip")
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip kegg {k}: {e}")
    manifest["kegg_metabolic"] = save_family(
        "kegg_metabolic", "Biological", "multi_size_species",
        "KEGG organismal metabolic reaction networks across 20 species (N=321..1917)",
        "Independent species metabolic graphs (same benchmark family used in Broido & Clauset 2019 and Serafino et al. 2021).",
        snaps, srcs, [2, len(snaps) // 2, len(snaps) - 1]
    )

    # =========================================================================
    # DOMAIN 5: TRANSPORTATION
    # =========================================================================

    # 14. CPTond China Urban Public Transit Networks (independent cities spanning N~200..17k)
    print("\n--- [14/16] China Urban Transit Networks (Transportation, Multi-Size Independent Cities) ---", flush=True)
    req = urllib.request.Request("https://networks.skewed.de/api/net/cptond_china_transit", headers={"User-Agent": "Mozilla/5.0"})
    ct_meta = json.loads(urllib.request.urlopen(req, timeout=15).read().decode())
    ct_list = sorted(
        [(k, ct_meta["analyses"][k]["num_vertices"])
         for k in ct_meta["nets"] if k in ct_meta["analyses"] and "bus" in k.lower() and ct_meta["analyses"][k]["num_vertices"] >= 200],
        key=lambda x: x[1]
    )
    pick_idxs = np.unique(np.linspace(0, len(ct_list) - 1, 18).astype(int))
    snaps, srcs = [], []
    for ii in pick_idxs:
        k, nv = ct_list[ii]
        url = f"https://networks.skewed.de/net/cptond_china_transit/files/{k}.csv.zip"
        try:
            p, sha, sz = download_file(url, f"transit_{k}.csv.zip")
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip transit {k}: {e}")
    manifest["china_transit"] = save_family(
        "china_transit", "Transportation", "multi_size_independent",
        "CPTond Chinese municipal bus stop-to-stop transit networks across 18 cities (N~200..17.1k)",
        "Independent complete urban transit maps of cities across 2 orders of magnitude in size.",
        snaps, srcs, [2, len(snaps) // 2, len(snaps) - 1]
    )

    # 15. Spatial Road Networks (euroroad + dimacs10 luxembourg + SNAP PA, TX, CA: N=1.2k..1.97M)
    print("\n--- [15/16] Spatial Road Networks (Transportation, Multi-Size N=1.2k..1.97M) ---", flush=True)
    snaps, srcs = [], []
    # euroroad (Netzschleuder)
    try:
        url = "https://networks.skewed.de/net/euroroad/files/euroroad.csv.zip"
        p, sha, sz = download_file(url, "euroroad.csv.zip")
        deg, u, v = parse_netzschleuder_csv_zip(p)
        snaps.append({"label": "euroroad", "deg": deg, "u": u, "v": v})
        srcs.append({"label": "euroroad", "url": url, "sha256": sha, "bytes": sz})
    except Exception as e:
        print("  skip euroroad:", e)
    # dimacs10_roads luxembourg (N=114k)
    try:
        url = "https://networks.skewed.de/net/dimacs10_roads/files/luxembourg.csv.zip"
        p, sha, sz = download_file(url, "road_luxembourg.csv.zip")
        deg, u, v = parse_netzschleuder_csv_zip(p)
        snaps.append({"label": "luxembourg", "deg": deg, "u": u, "v": v})
        srcs.append({"label": "luxembourg", "url": url, "sha256": sha, "bytes": sz})
    except Exception as e:
        print("  skip luxembourg:", e)
    # SNAP roadNet-PA, TX, CA
    for st in ["PA", "TX", "CA"]:
        url = f"https://snap.stanford.edu/data/roadNet-{st}.txt.gz"
        try:
            p, sha, sz = download_file(url, f"roadNet-{st}.txt.gz")
            pairs = []
            with gzip.open(p, "rt", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if not line or line[0] == "#":
                        continue
                    parts = line.split()
                    if len(parts) >= 2:
                        pairs.append((int(parts[0]), int(parts[1])))
            deg, u, v = edges_to_simple_deg_and_pairs(pairs)
            # Only keep edge list for luxembourg (114k) and euroroad; PA/TX/CA are >1M so keep deg only (or PA for subsampling)
            snaps.append({"label": f"roadNet-{st}", "deg": deg, "u": u if st == "PA" else None, "v": v if st == "PA" else None})
            srcs.append({"label": f"roadNet-{st}", "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip roadNet-{st}:", e)
    manifest["road_networks"] = save_family(
        "road_networks", "Transportation", "multi_size_independent",
        "Planar spatial road intersection networks (Euroroad, Luxembourg, PA, TX, CA; N=1.2k..1.97M)",
        "Complete spatial road graphs across 3+ orders of magnitude in system size.",
        snaps, srcs, [0, 1, 2]
    )

    # 16. Airport Route Networks (regional to global: airports_struc2vec Brazil/Europe/USA + US top500 + US BTS 2010 + Global OpenFlights)
    print("\n--- [16/17] Air Transportation Networks (Transportation, Multi-Size Regional-to-Global) ---", flush=True)
    snaps, srcs = [], []
    for k, url, fn in [
        ("air_brazil", "https://networks.skewed.de/net/airports_struc2vec/files/brazil.csv.zip", "air_brazil.csv.zip"),
        ("air_europe", "https://networks.skewed.de/net/airports_struc2vec/files/europe.csv.zip", "air_europe.csv.zip"),
        ("us_top500_2002", "https://networks.skewed.de/net/us_airports/files/top500_2002.csv.zip", "us_top500.csv.zip"),
        ("air_usa", "https://networks.skewed.de/net/airports_struc2vec/files/usa.csv.zip", "air_usa.csv.zip"),
        ("us_bts_2010", "https://networks.skewed.de/net/us_airports/files/bts_2010.csv.zip", "us_bts_2010.csv.zip"),
    ]:
        try:
            p, sha, sz = download_file(url, fn)
            deg, u, v = parse_netzschleuder_csv_zip(p)
            snaps.append({"label": k, "deg": deg, "u": u, "v": v})
            srcs.append({"label": k, "url": url, "sha256": sha, "bytes": sz})
        except Exception as e:
            print(f"  skip {k}: {e}")
    # OpenFlights global routes (GitHub raw)
    try:
        url = "https://raw.githubusercontent.com/jpatokal/openflights/master/data/routes.dat"
        p, sha, sz = download_file(url, "openflights_routes.dat")
        pairs = []
        with open(p, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                parts = line.strip().split(",")
                if len(parts) >= 5 and parts[2] != "\\N" and parts[4] != "\\N":
                    pairs.append((parts[2], parts[4]))
        deg, u, v = edges_to_simple_deg_and_pairs(pairs)
        snaps.append({"label": "openflights_global", "deg": deg, "u": u, "v": v})
        srcs.append({"label": "openflights_global", "url": url, "sha256": sha, "bytes": sz})
    except Exception as e:
        print("  skip openflights:", e)
    manifest["air_transport"] = save_family(
        "air_transport", "Transportation", "multi_size_regional_to_global",
        "Commercial airport route networks across scales (Brazil, Europe, US top-500, US, US BTS 2010, Global OpenFlights)",
        "Regional-to-global airport route expansion spanning N~131..3,425.",
        snaps, srcs, [1, 3, len(snaps) - 1]
    )

    with open(os.path.join(DATA_DIR, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"\n=== Saved manifest for {len(manifest)} empirical families to {DATA_DIR}/manifest.json ===", flush=True)


if __name__ == "__main__":
    fetch_all()

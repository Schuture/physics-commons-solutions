#!/usr/bin/env python3
"""Optional online provenance step for the UniProtKB parent-protein sample.

The analysis itself reads the bundled snapshot. Rebuild in a fresh directory
to avoid mixing releases in the cache.
"""
import gzip
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd

WORK_DIR = sys.argv[1] if len(sys.argv) > 1 else "."
ACC_RE = re.compile(r"([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$")


def extract_acc(iri):
    if not isinstance(iri, str) or not iri:
        return None
    s = iri.strip()
    if "uniprot" not in s.lower() and not ACC_RE.search(s):
        return None
    tail = s.rsplit("/", 1)[-1].split(":")[-1].strip()
    m = ACC_RE.match(tail)
    return m.group(1) if m else None


def fetch_batch(accs, retries=3):
    q = " OR ".join(f"accession:{a}" for a in accs)
    url = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=" + urllib.parse.quote(f"({q})")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PC-013536-reproduction/1.0"})
            with urllib.request.urlopen(req, timeout=45) as r:
                release = r.headers.get("X-UniProt-Release", "unknown")
                txt = r.read().decode("utf-8")
            seqs = {}
            cur_acc, buf = None, []
            for line in txt.splitlines():
                if line.startswith(">"):
                    if cur_acc and buf:
                        seqs[cur_acc] = "".join(buf)
                    parts = line.split("|")
                    cur_acc = parts[1].strip() if len(parts) >= 2 else line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line.strip().upper())
            if cur_acc and buf:
                seqs[cur_acc] = "".join(buf)
            missing = set(accs) - set(seqs)
            if missing:
                raise ValueError(f"Missing {len(missing)} requested accessions: {sorted(missing)[:5]}")
            return {a: seqs[a] for a in accs}, release
        except Exception as e:
            if attempt == retries - 1:
                raise RuntimeError(f"Batch failed ({len(accs)} accessions): {e}") from e
            time.sleep(2.0 * (attempt + 1))


def requested_accessions(df):
    """Reconstruct the original draw, including the order of first appearance."""
    df9 = df[df["len"] == 9].copy()
    df9["acc"] = df9["mol_parent_iri"].apply(extract_acc)

    # Keep the posted org_cls filter. Toxoplasma is other_nonhuman in this
    # column, so the source-protein comparisons here apply to viruses only.
    for_accs = sorted(df9[df9["org_cls"].isin(["virus", "bacteria", "parasite", "fungus"])]["acc"].dropna().unique())
    hum_accs_all = df9[df9["org_cls"] == "human"]["acc"].dropna().unique()
    rng = np.random.default_rng(42)
    if len(hum_accs_all) > 3000:
        hum_accs = sorted(rng.choice(hum_accs_all, size=3000, replace=False))
    else:
        hum_accs = sorted(hum_accs_all)
    return for_accs, hum_accs


def main():
    df = pd.read_csv(os.path.join(WORK_DIR, "matched_ms_peptides_curated.tsv.gz"), sep="\t")
    for_accs, hum_accs = requested_accessions(df)
    all_accs = sorted(set(for_accs) | set(hum_accs))
    if not for_accs or not hum_accs:
        raise ValueError("Expected both human and foreign parent accessions")
    print(f"Fetching UniProt sequences: foreign={len(for_accs)}, human={len(hum_accs)}, total={len(all_accs)}", flush=True)

    out_path = os.path.join(WORK_DIR, "source_proteins.json.gz")
    cached = {}
    if os.path.exists(out_path):
        with gzip.open(out_path, "rt") as f:
            cached = json.load(f)
    todo = [a for a in all_accs if a not in cached]
    print(f"Already cached: {len(cached)}, to fetch: {len(todo)}", flush=True)

    bs = 100
    releases = set()
    for i in range(0, len(todo), bs):
        batch = todo[i:i + bs]
        res, release = fetch_batch(batch)
        releases.add(release)
        if len(releases) > 1:
            raise RuntimeError("UniProtKB release changed during download")
        if i == 0:
            print(f"UniProtKB release: {release}", flush=True)
        cached.update(res)
        if (i // bs + 1) % 5 == 0 or i + bs >= len(todo):
            print(f"  fetched {min(i+bs, len(todo))}/{len(todo)} (total seqs: {len(cached)})", flush=True)
        time.sleep(0.15)

    if set(cached) != set(all_accs):
        raise ValueError("Unexpected accession set. Rebuild in a fresh directory.")
    payload = json.dumps(cached, sort_keys=True, separators=(",", ":")).encode("ascii")
    with open(out_path + ".part", "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
            f.write(payload)
    os.replace(out_path + ".part", out_path)
    f_hit = sum(a in cached for a in for_accs)
    h_hit = sum(a in cached for a in hum_accs)
    print(f"Saved {out_path}: foreign hits={f_hit}/{len(for_accs)}, human hits={h_hit}/{len(hum_accs)}", flush=True)


if __name__ == "__main__":
    main()

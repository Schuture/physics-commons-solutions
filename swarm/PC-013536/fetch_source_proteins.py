#!/usr/bin/env python3
"""Fetch UniProt FASTA sequences for the exact source proteins (mol_parent_iri)
of matched within-study self & foreign HLA-I 9-mer MS-eluted peptides, enabling
exact organism + source-protein + anchor-motif matched null controls!
"""
import gzip
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import pandas as pd

WORK_DIR = sys.argv[1] if len(sys.argv) > 1 else "work/PC-013536"
ACC_RE = re.compile(r"([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$")


def extract_acc(iri):
    if not isinstance(iri, str) or not iri:
        return None
    s = iri.strip()
    if "uniprot" not in s.lower() and not ACC_RE.search(s):
        return None
    tail = s.rsplit("/", 1)[-1].split(":")[ -1].strip()
    m = ACC_RE.match(tail)
    return m.group(1) if m else None


def fetch_batch(accs, retries=3):
    q = " OR ".join(f"accession:{a}" for a in accs)
    url = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=" + urllib.parse.quote(f"({q})")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=45) as r:
                txt = r.read().decode("utf-8", errors="ignore")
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
            return seqs
        except Exception as e:
            if attempt == retries - 1:
                print(f"  batch failed ({len(accs)} accs): {e}", flush=True)
                return {}
            time.sleep(2.0 * (attempt + 1))
    return {}


def main():
    df = pd.read_csv(os.path.join(WORK_DIR, "matched_ms_peptides_curated.tsv.gz"), sep="\t")
    df9 = df[df["len"] == 9].copy()
    df9["acc"] = df9["mol_parent_iri"].apply(extract_acc)

    # Fetch ALL unique foreign source protein accessions (plus matched-size sample of human source proteins)
    for_accs = sorted(df9[df9["org_cls"].isin(["virus", "bacteria", "parasite", "fungus"])]["acc"].dropna().unique())
    hum_accs_all = df9[df9["org_cls"] == "human"]["acc"].dropna().unique()
    # Cap human at 3000 diverse proteins (deterministic sample) to keep download fast (<1 min)
    rng = __import__("numpy").random.default_rng(42)
    if len(hum_accs_all) > 3000:
        hum_accs = sorted(rng.choice(hum_accs_all, size=3000, replace=False))
    else:
        hum_accs = sorted(hum_accs_all)
    all_accs = sorted(set(for_accs) | set(hum_accs))
    print(f"Fetching UniProt sequences: foreign={len(for_accs)}, human={len(hum_accs)}, total={len(all_accs)}", flush=True)

    out_path = os.path.join(WORK_DIR, "source_proteins.json.gz")
    cached = {}
    if os.path.exists(out_path):
        with gzip.open(out_path, "rt") as f:
            cached = json.load(f)
    todo = [a for a in all_accs if a not in cached]
    print(f"Already cached: {len(cached)}, to fetch: {len(todo)}", flush=True)

    bs = 100
    for i in range(0, len(todo), bs):
        batch = todo[i:i + bs]
        res = fetch_batch(batch)
        cached.update(res)
        if (i // bs + 1) % 5 == 0 or i + bs >= len(todo):
            print(f"  fetched {min(i+bs, len(todo))}/{len(todo)} (total seqs: {len(cached)})", flush=True)
        time.sleep(0.15)

    with gzip.open(out_path, "wt") as f:
        json.dump(cached, f)
    f_hit = sum(a in cached for a in for_accs)
    h_hit = sum(a in cached for a in hum_accs)
    print(f"Saved {out_path}: foreign hits={f_hit}/{len(for_accs)}, human hits={h_hit}/{len(hum_accs)}", flush=True)


if __name__ == "__main__":
    main()

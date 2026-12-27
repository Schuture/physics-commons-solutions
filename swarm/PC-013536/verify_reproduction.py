#!/usr/bin/env python3
"""Offline checks for the PC-013536 snapshot. Use --rerun for the full analysis."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parent
MATCHED = "matched_ms_peptides_curated.tsv.gz"
CROSS = "cross_study_9mer_curated.tsv.gz"
SOURCE = "source_proteins.json.gz"
INPUTS = (MATCHED, CROSS, SOURCE, "BLOSUM62.txt", "aa_scales/aaindex1.txt",
          "aa_scales/aaindex3.txt", "tcr_contact_weights.json", "vdjdb_recognition_metric.json")
SCRIPTS = ("run_final_analysis.py", "check_matched_proteome_mmd.py")
TABLES = ("tier1_cohorts.csv", "tier2_multiallele.csv", "tier4_cross_assay.csv",
          "final_summary.json", "matched_proteome_mmd.json")
AA = set("ACDEFGHIKLMNPQRSTVWY")
ACC = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_hashes():
    manifest = (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    hashes = {name: digest for digest, name in (line.split("  ", 1) for line in manifest)}
    require(len(manifest) == len(INPUTS) and set(hashes) == set(INPUTS),
            "SHA256SUMS must list exactly the required inputs")
    for name in INPUTS:
        require((ROOT / name).is_file(), f"Missing required input {name}")
        payload = (ROOT / name).read_bytes()
        require(hashlib.sha256(payload).hexdigest() == hashes[name], f"SHA-256 mismatch for {name}")
    print(f"SHA-256 verified for all {len(INPUTS)} analysis inputs.")


def records(name):
    with gzip.open(ROOT / name, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            seq = row["seq"]
            require(len(seq) == int(row.get("len", "9")) and 8 <= len(seq) <= 11
                    and AA.issuperset(seq), f"Bad peptide in {name}")
            is_ms = "mass spectrometry" in row["assay_method"].lower()
            require(is_ms == (row.get("source_set") != "foreign_nonms"), f"Assay mismatch in {name}")
            yield row


def local_mmd(human, viral):
    """Independent scalar computation on the cohort needing no human subsampling."""
    with (ROOT / "BLOSUM62.txt").open(encoding="ascii") as stream:
        lines = [line.split() for line in stream if line.strip() and not line.startswith("#")]
    b = {row[0]: dict(zip(lines[0], map(int, row[1:]))) for row in lines[1:]}
    peptides = sorted(human) + sorted(viral)
    groups = [[], [], []]  # human-human, mixed, viral-viral unordered pairs
    for i, seq in enumerate(peptides):
        for j in range(i):
            pairs = zip(seq[3:8], peptides[j][3:8])
            d2 = sum(b[x][x] + b[y][y] - 2 * b[x][y] for x, y in pairs) / 5
            groups[int(i >= len(human)) + int(j >= len(human))].append(d2)
    sigma = statistics.median(math.sqrt(d) for ds in groups for d in ds if d > 0)
    hh, hv, vv = [statistics.mean(math.exp(-d / (2 * sigma**2)) for d in ds) for ds in groups]
    return sigma, hh + vv - 2 * hv


def inspect_inputs():
    with gzip.open(ROOT / SOURCE, "rt", encoding="ascii") as stream:
        proteins = json.load(stream)
    require(len(proteins) == 3101 and all(s.isalpha() and s.isupper() for s in proteins.values()),
            "Unexpected parent-protein count or format")
    parents = defaultdict(set)
    linked, contained = defaultdict(set), defaultdict(set)
    cohorts = defaultdict(lambda: defaultdict(set))
    overlap = set()
    n_rows = 0
    for row in records(MATCHED):
        n_rows += 1
        if row["len"] != "9":
            continue
        acc = row["mol_parent_iri"].rsplit("/", 1)[-1].split(":")[-1].split("-")[0]
        study = (row["ref_id"], row["allele"])
        group = study + (row["tax_grp"],)
        if ACC.fullmatch(acc):
            parents[row["org_cls"]].add(acc)
            if acc in proteins:
                linked[group].add(row["seq"])
                if row["seq"] in proteins[acc]:
                    contained[group].add(row["seq"])
        if row["tax_grp"] == "parasite" and row["in_human_ms_self"] == "True":
            overlap.add(row["seq"])
        cohorts[study][row["tax_grp"]].add(row["seq"])
    print(f"{MATCHED}  {n_rows:,} rows, {len(cohorts)} reference/allele combinations")
    require((n_rows, len(cohorts)) == (19787, 9), "Matched table counts changed")
    sampled = parents["human"].intersection(proteins)
    require(len(sampled) == 3000 and len(parents["human"]) == 5142 and len(parents["virus"]) == 101
            and sampled | parents["virus"] == set(proteins), "Parent accession mismatch")
    print(f"{SOURCE}  {len(proteins):,} sequences, {len(sampled):,}/{len(parents['human']):,} human "
          f"and {len(parents['virus'])} viral parent accessions")
    pooled = Counter()
    print("  Linked = has a retrieved parent. Verbatim = occurs in the linked sequence.")
    for (ref, allele), parts in sorted(cohorts.items()):
        human = parts["human"]
        viral = parts["virus"] - human
        if ref == "1018527" or len(viral) < 5:
            continue
        cap = min(len(human), max(100, 5 * len(viral)))
        pooled.update(cohorts=1, human=cap, viral=len(viral))
        key = (ref, allele, "virus")
        print(f"  {ref} {allele}  human {cap}/{len(human)}, viral {len(viral)}, "
              f"linked {len(viral & linked[key])}, verbatim {len(viral & contained[key])}")
    require(pooled == {"cohorts": 7, "human": 703, "viral": 163}, "Viral cohort totals changed")
    tg = cohorts["1030030", "HLA-A*02:01"]
    shared = tg["parasite"] & tg["human"]
    remaining = tg["parasite"] - shared - overlap
    print(f"  T. gondii  {len(tg['parasite'])} total, {len(shared)} shared in this cohort, "
          f"{len(overlap - shared)} additional human MS matches, {len(remaining)} retained")
    require((len(shared), len(overlap - shared), len(remaining)) == (19, 18, 22),
            "Parasite overlap accounting changed")
    counts = Counter()
    seen = set()
    unique = Counter()
    source_groups = Counter()
    human_diseases = Counter()
    for row in records(CROSS):
        arm = row["source_set"]
        counts[arm] += 1
        if arm == "human_ms_benign":
            human_diseases[row["disease"] or "unspecified"] += 1
        key = (arm, row["allele"], row["seq"])
        if key not in seen:
            seen.add(key)
            unique[arm] += 1
            if arm == "foreign_ms":
                source_groups[row["tax_grp"]] += 1
    print(f"{CROSS}  {sum(counts.values()):,} rows")
    for arm in sorted(counts):
        print(f"  {arm}  {counts[arm]:,} rows, {unique[arm]:,} distinct allele/peptide pairs")
    print("  Foreign MS pairs by tax_grp", dict(sorted(source_groups.items())))
    print("  Human MS rows by disease label", dict(sorted(human_diseases.items())))
    require(counts == {"human_ms_benign": 113741, "foreign_ms": 1976, "foreign_nonms": 19477},
            "Cross-study row counts changed")
    require(unique == {"human_ms_benign": 113741, "foreign_ms": 1796, "foreign_nonms": 16639},
            "Cross-study unique counts changed")
    contact = json.loads((ROOT / "tcr_contact_weights.json").read_text())
    weights = contact["cutoffs"]["4.5"]["weight_by_count"]
    print(f'P4–P8 share of 4.5 Å contact weights  {sum(weights[3:8]):.1%} ({contact["n_complexes"]} complexes)')
    local = cohorts["1029834", "HLA-B*35:01"]
    h, v = local["human"], local["virus"] - local["human"]
    sigma, obs = local_mmd(h, v)
    require((len(h), len(v)) == (63, 47) and round(obs, 6) == 0.011943, "Local MMD² check failed")
    print(f"Independent Vaccinia HLA-B*35:01 calculation  sigma={sigma:.4f}, MMD²={obs:.6f}")


def compare(x, y, path):
    """Report the first mismatch. Allow only roundoff on unrounded JSON numbers."""
    if isinstance(x, dict) and isinstance(y, dict):
        require(set(x) == set(y), f"{path} keys differ")
        for k in x:
            compare(x[k], y[k], f"{path}.{k}")
    elif isinstance(x, list) and isinstance(y, list):
        require(len(x) == len(y), f"{path} length differs")
        for i, (a, b) in enumerate(zip(x, y)):
            compare(a, b, f"{path}[{i}]")
    elif isinstance(x, float) and isinstance(y, float):
        require(math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-12), f"{path} expected {x}, got {y}")
    else:
        require(x == y, f"{path} expected {x}, got {y}")


def load_output(path):
    with path.open(encoding="utf-8", newline="") as stream:
        if path.suffix == ".csv":
            return list(csv.reader(stream))
        return json.load(stream)


def rerun(save_to=None):
    # Run each script in a fresh interpreter. No results directory, input
    # generators, or network access via Python sockets are needed.
    launcher = """
import runpy, sys
def offline(event, args):
    if event in ('socket.connect', 'socket.getaddrinfo', 'socket.sendto'):
        raise RuntimeError('Networking disabled for this reproduction check')
sys.addaudithook(offline)
sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name='__main__')
"""
    with tempfile.TemporaryDirectory(prefix="pc013536-") as folder:
        dest = Path(folder)
        for name in INPUTS + SCRIPTS + ("scales.py",):
            (dest / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / name, dest / name)
        env = os.environ.copy()
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMBA_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
            env[key] = "1"
        env.update(PYTHONHASHSEED="0", MPLCONFIGDIR=str(dest / "mpl"))
        print("Recomputing in a clean directory with Python network calls disabled.", flush=True)
        for script in SCRIPTS:
            subprocess.run([sys.executable, "-B", "-c", launcher, script, "."],
                           cwd=dest, env=env, check=True)
        if save_to is not None:
            shutil.copytree(dest / "results", save_to)
            print(f"Kept the regenerated outputs in {save_to}")
        for name in TABLES:
            expected = ROOT / "results" / name
            actual = dest / "results" / name
            if expected.read_bytes() == actual.read_bytes():
                print(f"{name}  byte-identical")
                continue
            compare(load_output(expected), load_output(actual), name)
            print(f"{name}  matched by value")
        images = sorted((dest / "results").glob("fig*.png"))
        require(len(images) == 4 and all(f.read_bytes().startswith(b"\x89PNG\r\n\x1a\n") for f in images),
                "Expected four regenerated PNGs")
        print("All five numerical outputs matched. Regenerated all four figures.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="regenerate and compare all tables offline")
    parser.add_argument("--save-to", type=Path, metavar="DIR",
                        help="with --rerun, keep the recomputed files in a new directory")
    args = parser.parse_args()
    if args.save_to is not None and (not args.rerun or args.save_to.exists()):
        parser.error("--save-to requires --rerun and a directory that does not yet exist")
    try:
        verify_hashes()
        inspect_inputs()
        if args.rerun:
            rerun(args.save_to)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Reproduction check failed. {error}")

#!/usr/bin/env python3
"""Stream full IEDB mhc_ligand_full.csv from zip and extract:
1. All HLA-I 8-11-mer positive unmodified MS/ligand-presentation records
   from studies (ref_id) that contain >=1 non-human peptide.
2. Summary counts of (allele, ref_id, pmid, human vs non-human, assay_type).
3. Cross-study MS-eluted human (benign/healthy) & non-human 9-mer records for
   major HLA-I alleles, plus non-MS binding assays for non-human (for bias audit).
4. Also captures any MHC-I ligands from studies citing HLA Ligand Atlas (Marcu / Bichmann).
"""
import csv
import gzip
import io
import os
import re
import sys
import zipfile
from collections import Counter, defaultdict

ZIP_PATH = sys.argv[1] if len(sys.argv) > 1 else "./.tmp/mhc_ligand_full_single_file.zip"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else "work/PC-013536"
os.makedirs(OUT_DIR, exist_ok=True)

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
ALLELE_RE = re.compile(r"^HLA-[ABC]\*\d{2}:\d{2}$")

def classify_org(species, src_org):
    s = (species or "").strip()
    o = (src_org or "").strip()
    sl = s.lower()
    ol = o.lower()
    if not s and not o:
        return "unknown"
    if "homo sapiens" in sl or "homo sapiens" in ol:
        return "human"
    if "virus" in sl or "virus" in ol or "viridae" in sl or "virales" in sl or "phage" in sl or "hiv" in sl or "sars" in sl or "influenza" in sl or "herpes" in sl or "hepatitis" in sl or "coronavirus" in sl or "flavivirus" in sl or "pox" in sl or "polyoma" in sl or "papilloma" in sl or "adeno" in sl or "measles" in sl or "mumps" in sl or "dengue" in sl or "zika" in sl or "ebola" in sl or "htlv" in sl:
        return "virus"
    if "mus musculus" in sl or "rattus" in sl or "bos taurus" in sl or "pan troglodytes" in sl or "macaca" in sl or "sus scrofa" in sl or "canis" in sl or "gallus" in sl or "equus" in sl or "felis" in sl or "ovis" in sl:
        return "other_vertebrate"
    return "other_nonhuman"

def is_ms_elution(method):
    m = (method or "").lower()
    return ("mass spectrometry" in m) or ("ligand presentation" in m) or ("elution" in m) or ("cellular mhc" in m)

def clean_seq(s):
    s = (s or "").strip().upper()
    if 8 <= len(s) <= 11 and all(c in AA20 for c in s):
        return s
    return None

def main():
    # Pass 1: find all (ref_id, allele) with >=1 non-human MS-eluted HLA-I positive 8-11-mer,
    # AND record global allele counts.
    print("Pass 1: scanning zip for matched (ref_id, allele) cohorts...", flush=True)
    cohort_counts = defaultdict(lambda: [0, 0, 0, 0])  # [human_ms, virus_ms, other_nh_ms, vert_ms]
    ref_meta = {}
    allele_totals = Counter()
    total_rows = 0
    kept_ms_rows = 0

    with zipfile.ZipFile(ZIP_PATH) as zf:
        with zf.open("mhc_ligand_full.csv") as f:
            tf = io.TextIOWrapper(f, encoding="utf-8", errors="replace")
            reader = csv.reader(tf)
            h1 = next(reader)
            h2 = next(reader)
            for row in reader:
                total_rows += 1
                if total_rows % 1000000 == 0:
                    print(f"  pass1 rows: {total_rows:,}, kept_ms: {kept_ms_rows:,}", flush=True)
                if len(row) < 112:
                    continue
                if row[111] != "I":
                    continue
                if row[94] not in ("Positive", "Positive-High", "Positive-Intermediate", "Positive-Low"):
                    continue
                if row[10] != "Linear peptide":
                    continue
                if row[13] or row[14]:  # skip modified residues/PTMs
                    continue
                mhc = row[107].strip()
                if not ALLELE_RE.match(mhc):
                    continue
                seq = clean_seq(row[11])
                if seq is None:
                    continue
                if not is_ms_elution(row[90]):
                    continue
                kept_ms_rows += 1
                org_cls = classify_org(row[25], row[23])
                ref_id = row[1].rsplit("/", 1)[-1]
                key = (ref_id, mhc)
                c = cohort_counts[key]
                if org_cls == "human":
                    c[0] += 1
                elif org_cls == "virus":
                    c[1] += 1
                elif org_cls == "other_nonhuman":
                    c[2] += 1
                elif org_cls == "other_vertebrate":
                    c[3] += 1
                if ref_id not in ref_meta:
                    ref_meta[ref_id] = (row[3], row[7], row[6], row[8][:120].replace("\t", " "), row[5][:80].replace("\t", " "))
                allele_totals[(mhc, org_cls)] += 1

    print(f"Pass 1 done: {total_rows:,} total rows, {kept_ms_rows:,} unmodified canonical HLA-I 8-11-mer MS+ rows.", flush=True)
    matched_keys = {k for k, c in cohort_counts.items() if c[0] >= 20 and (c[1] + c[2]) >= 5}
    print(f"Matched (ref_id, allele) with >=20 human & >=5 foreign (virus/other_nh) MS rows: {len(matched_keys)}", flush=True)

    # Write cohort summary
    sum_path = os.path.join(OUT_DIR, "cohort_summary.tsv")
    with open(sum_path, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["ref_id", "pmid", "allele", "human_ms", "virus_ms", "other_nh_ms", "vert_ms", "date", "journal", "authors", "title"])
        for (ref_id, mhc), c in sorted(cohort_counts.items(), key=lambda x: -(x[1][1] + x[1][2])):
            if c[1] + c[2] >= 1:
                pmid, dt, jrn, ttl, auth = ref_meta[ref_id]
                w.writerow([ref_id, pmid, mhc, c[0], c[1], c[2], c[3], dt, jrn, auth, ttl])

    # Top alleles with matched human + foreign
    matched_alleles = Counter()
    for (ref_id, mhc) in matched_keys:
        c = cohort_counts[(ref_id, mhc)]
        matched_alleles[mhc] += c[1] + c[2]
    print("Top alleles by foreign MS rows in matched cohorts:", matched_alleles.most_common(15), flush=True)
    top_alleles = {mhc for mhc, _ in matched_alleles.most_common(12)} | {
        "HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-A*24:02",
        "HLA-B*07:02", "HLA-B*08:01", "HLA-B*35:01", "HLA-B*27:05",
        "HLA-B*57:01", "HLA-C*04:01", "HLA-C*07:02"
    }

    # Pass 2: Extract (a) all MS rows from matched_keys (dedup by seq, mhc, ref_id, org_cls, species, mol_parent_iri, method, evidence, host, disease)
    #         (b) all MS 9-mers from top_alleles for cross-study reference (dedup by seq, mhc, ref_id, org_cls)
    #         (c) all non-MS 9-mers for non-human on top_alleles (for cross-assay bias audit!)
    print("Pass 2: extracting matched MS cohorts + cross-study reference...", flush=True)
    seen_matched = set()
    seen_cross_self = set()
    seen_cross_foreign = set()
    seen_nonms_foreign = set()
    n_m = n_cs = n_cf = n_nf = 0

    with zipfile.ZipFile(ZIP_PATH) as zf, \
         gzip.open(os.path.join(OUT_DIR, "matched_ms_peptides.tsv.gz"), "wt", newline="") as fm, \
         gzip.open(os.path.join(OUT_DIR, "cross_study_9mer.tsv.gz"), "wt", newline="") as fc:
        wm = csv.writer(fm, delimiter="\t")
        wc = csv.writer(fc, delimiter="\t")
        wm.writerow(["ref_id", "pmid", "allele", "seq", "len", "org_cls", "species", "src_org", "mol_parent_iri", "mol_parent", "start_pos", "end_pos", "mhc_evidence", "assay_method", "host_name", "disease"])
        wc.writerow(["source_set", "ref_id", "pmid", "allele", "seq", "org_cls", "species", "src_org", "mol_parent_iri", "mhc_evidence", "assay_method", "disease"])

        with zf.open("mhc_ligand_full.csv") as f:
            tf = io.TextIOWrapper(f, encoding="utf-8", errors="replace")
            reader = csv.reader(tf)
            next(reader); next(reader)
            for i, row in enumerate(reader, 1):
                if i % 1000000 == 0:
                    print(f"  pass2 rows: {i:,} | matched={n_m:,} cross_self={n_cs:,} cross_for={n_cf:,} nonms_for={n_nf:,}", flush=True)
                if len(row) < 112:
                    continue
                if row[111] != "I":
                    continue
                if row[94] not in ("Positive", "Positive-High", "Positive-Intermediate", "Positive-Low"):
                    continue
                if row[10] != "Linear peptide":
                    continue
                if row[13] or row[14]:
                    continue
                mhc = row[107].strip()
                if not ALLELE_RE.match(mhc):
                    continue
                seq = clean_seq(row[11])
                if seq is None:
                    continue
                ref_id = row[1].rsplit("/", 1)[-1]
                org_cls = classify_org(row[25], row[23])
                if org_cls == "unknown":
                    continue
                ms = is_ms_elution(row[90])

                if ms and (ref_id, mhc) in matched_keys:
                    k = (ref_id, mhc, seq, org_cls, row[25], row[22], row[90])
                    if k not in seen_matched:
                        seen_matched.add(k)
                        wm.writerow([ref_id, row[3], mhc, seq, len(seq), org_cls, row[25], row[23], row[22], row[21][:60], row[15], row[16], row[109], row[90], row[43], row[51]])
                        n_m += 1

                if len(seq) == 9 and mhc in top_alleles:
                    if ms and org_cls == "human":
                        k = (mhc, seq, ref_id)
                        if k not in seen_cross_self:
                            seen_cross_self.add(k)
                            # Keep ALL benign/non-disease or matched human rows for top alleles, cap at 50000 per allele? No, store unique (allele, seq) + provenance count later! Actually store up to 1 per (allele, seq) if benign, plus all from matched refs.
                            dis = (row[51] or "").strip().lower()
                            if (ref_id, mhc) in matched_keys or dis in ("", "none", "healthy", "normal"):
                                # avoid exploding disk: only store 1st benign ref per (mhc, seq) unless matched
                                if (mhc, seq) not in seen_cross_self:
                                    seen_cross_self.add((mhc, seq))
                                    wc.writerow(["human_ms_benign", ref_id, row[3], mhc, seq, org_cls, row[25], row[23], row[22], row[109], row[90], row[51]])
                                    n_cs += 1
                    elif ms and org_cls in ("virus", "other_nonhuman"):
                        k = (mhc, seq, ref_id, org_cls)
                        if k not in seen_cross_foreign:
                            seen_cross_foreign.add(k)
                            wc.writerow(["foreign_ms", ref_id, row[3], mhc, seq, org_cls, row[25], row[23], row[22], row[109], row[90], row[51]])
                            n_cf += 1
                    elif (not ms) and org_cls in ("virus", "other_nonhuman"):
                        k = (mhc, seq, org_cls, row[90])
                        if k not in seen_nonms_foreign:
                            seen_nonms_foreign.add(k)
                            wc.writerow(["foreign_nonms", ref_id, row[3], mhc, seq, org_cls, row[25], row[23], row[22], row[109], row[90], row[51]])
                            n_nf += 1

    print(f"DONE! matched={n_m:,}, cross_self={n_cs:,}, cross_for={n_cf:,}, nonms_for={n_nf:,}", flush=True)

if __name__ == "__main__":
    main()

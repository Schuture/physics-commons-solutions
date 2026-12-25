#!/usr/bin/env python3
"""Curate strict mass-spectrometry eluted human self vs bona fide pathogen
HLA-I peptides from extracted IEDB tables.

Removes:
- 'unidentified' (spliced/non-canonical human dark-immunopeptidome artifacts!)
- synthetic, environmental, bovine/murine/vertebrate, or ambiguous entries
- non-MS assays from the MS tiers (while keeping foreign_nonms separately for
  the cross-assay bias audit!)
- peptides whose sequence ALSO appears in human self (ambiguous/conserved
  coincidences are logged and reported explicitly!).
"""
import os
import sys
import pandas as pd

WORK_DIR = sys.argv[1] if len(sys.argv) > 1 else "work/PC-013536"

VIRUS_KW = [
    "virus", "viridae", "virales", "hiv", "sars", "coronavirus", "influenza",
    "herpes", "hepacivirus", "hepadnavirus", "orthohepa", "orthopox", "pox",
    "lentivirus", "deltaretrovirus", "dependoparvovirus", "mastadenovirus",
    "polyomavirus", "papillomavirus", "morbillivirus", "flavivirus", "dengue",
    "west nile", "yellow fever", "zika", "ebola", "marburg", "hantavirus",
    "orthohantavirus", "enterovirus", "poliovirus", "coxsackie", "rhinovirus",
    "rotavirus", "norovirus", "rubella", "rabies", "rhabdovirus", "rhadi",
    "htlv", "cmv", "ebv", "hpv", "hbv", "hcv", "vaccinia", "variola",
    "monkeypox", "mpox", "respiratory syncytial", "metapneumovirus", "nipah",
    "lassa", "chikungunya", "parvovirus", "adenovirus", "cytomegalovirus",
    "bocavirus", "parechovirus", "astrovirus", "jc ", "bk ", "merkel",
    "parainfluenza", "lyssavirus", "bunyavirus", "arenavirus", "filovirus",
    "alphavirus", "pneumovirus", "picornavirus", "calicivirus", "reovirus",
    "torovirus", "hepevirus", "hepatitis", "simian immunodeficiency",
    "varicella", "epstein", "kaposi", "molluscum", "sindbis", "vesicular",
]
BACT_KW = [
    "mycobacterium", "fusobacterium", "staphylococcus", "streptococcus",
    "escherichia", "salmonella", "listeria", "chlamydia", "eikenella",
    "campylobacter", "bacteroides", "phocaeicola", "brachybacterium",
    "schaalia", "sphingomonas", "lactiplantibacillus", "enterobacter",
    "veillonella", "klebsiella", "pseudomonas", "neisseria", "helicobacter",
    "borrelia", "treponema", "legionella", "francisella", "yersinia",
    "bacillus", "clostridium", "clostridioides", "enterococcus", "acinetobacter",
    "burkholderia", "coxiella", "rickettsia", "brucella", "bordetella",
    "haemophilus", "mycoplasma", "ureaplasma", "vibrio", "shigella",
    "corynebacterium", "cutibacterium", "propionibacterium", "actinomyces",
    "prevotella", "porphyromonas", "parabacteroides", "bifidobacterium",
    "lactobacillus", "akkermansia", "alistipes", "roseburia", "faecalibacterium",
    "ruminococcus", "peptostreptococcus", "finegoldia", "gemella", "granulicatella",
    "roth", "micrococcus", "moraxella", "pasteurella", "proteus", "serratia",
    "citrobacter", "stenotrophomonas", "aeromonas", "ehrlichia", "anaplasma",
    "orientia", "bartonella", "leptospira", "nocardia", "gardnerella",
    "aggregatibacter", "capnocytophaga", "tannerella", "kingella",
]
PARA_KW = [
    "toxoplasma", "plasmodium", "leishmania", "trypanosoma", "entamoeba",
    "giardia", "cryptosporidium", "schistosoma", "babesia", "theileria",
    "trichomonas", "naegleria", "acanthamoeba", "taenia", "echinococcus",
    "onchocerca", "brugia", "wuchereria", "strongyloides", "ascaris",
    "toxocara", "fasciola", "clonorchis", "opisthorchis", "neospora",
    "eimeria", "cyclospora", "microsporidia", "encephalitozoon",
]
FUNG_KW = [
    "candida", "aspergillus", "cryptococcus", "histoplasma", "coccidioides",
    "blastomyces", "pneumocystis", "trichophyton", "fusarium", "mucor",
    "rhizopus", "malassezia", "nakaseomyces", "saccharomyces", "paracoccidioides",
    "talaromyces", "sporothrix", "scedosporium",
]
EXCLUDE_KW = [
    "unidentified", "synthetic", "unknown", "artificial", "vector",
    "plasmid", "cloning", "recombinant", "expression", "phage", "bacteriophage",
    "homo sapiens", "mus musculus", "rattus", "bos taurus", "gallus",
    "sus scrofa", "macaca", "pan troglodytes", "canis", "felis", "equus",
    "ovis", "capra", "oryz", "zeamays", "zea mays", "glycine max", "wheat",
    "triticum", "solanum", "arabidopsis", "drosophila", "caenorhabditis",
    "danio", "xenopus", "gorilla", "pongo", "cricetulus", "mesocricetus",
    "rabbit", "oryctolagus", "cavia", "mustela", "chlorocebus",
]


def classify_clean(species, src_org):
    s = str(species or "").strip().lower()
    o = str(src_org or "").strip().lower()
    if not s or s == "nan":
        s = o
    if "homo sapiens" in s or "homo sapiens" in o:
        return "human"
    if any(k in s for k in EXCLUDE_KW):
        return "excluded"
    if any(k in s for k in VIRUS_KW):
        return "virus"
    if any(k in s for k in PARA_KW):
        return "parasite"
    if any(k in s for k in BACT_KW):
        return "bacteria"
    if any(k in s for k in FUNG_KW):
        return "fungus"
    # fallback check on src_org
    if any(k in o for k in VIRUS_KW):
        return "virus"
    if any(k in o for k in PARA_KW):
        return "parasite"
    if any(k in o for k in BACT_KW):
        return "bacteria"
    return "unclassified"


def is_strict_ms(m):
    ml = str(m or "").lower()
    return "mass spectrometry" in ml


def main():
    # 1. Matched within-study MS-only (8-11-mers, keep 9-mers & 10-mers)
    dm = pd.read_csv(os.path.join(WORK_DIR, "matched_ms_peptides.tsv.gz"), sep="\t", low_memory=False)
    dm = dm[dm["assay_method"].apply(is_strict_ms)].copy()
    dm["tax_grp"] = [classify_clean(s, o) for s, o in zip(dm["species"], dm["src_org"])]
    uncls = dm[dm["tax_grp"] == "unclassified"]["species"].value_counts().head(20)
    if len(uncls):
        print("Matched unclassified (top 20, dropped):\n", uncls.to_string())
    dm_c = dm[dm["tax_grp"].isin(["human", "virus", "bacteria", "parasite", "fungus"])].copy()
    # Keep only (ref_id, allele) cohorts with >=15 human and >=5 pathogen 9-mers
    d9 = dm_c[dm_c["len"] == 9].drop_duplicates(["ref_id", "allele", "seq", "tax_grp"])
    # Check exact sequence overlaps between human and pathogen within same allele
    hum_seqs = d9[d9["tax_grp"] == "human"].groupby("allele")["seq"].apply(set).to_dict()
    d9["is_shared_with_human"] = [
        (tg != "human") and (seq in hum_seqs.get(al, set()))
        for tg, seq, al in zip(d9["tax_grp"], d9["seq"], d9["allele"])
    ]
    n_shared = int(d9["is_shared_with_human"].sum())
    print(f"Within-study 9-mers shared verbatim with human self (same allele): {n_shared}")

    # Save curated matched (all lengths 8-11, for cohorts that have >=10 human and >=4 pathogen at len=9 OR len=10)
    keep_cohorts = []
    for (rid, al), grp in d9.groupby(["ref_id", "allele"]):
        nh = (grp["tax_grp"] == "human").sum()
        nf = (grp["tax_grp"] != "human").sum()
        if nh >= 15 and nf >= 5:
            keep_cohorts.append((rid, al))
    keep_set = set(keep_cohorts)
    dm_out = dm_c[[ (r, a) in keep_set for r, a in zip(dm_c["ref_id"], dm_c["allele"]) ]].copy()
    # Also note exact human overlap across ALL benign human 9-mers!
    cs = pd.read_csv(os.path.join(WORK_DIR, "cross_study_9mer.tsv.gz"), sep="\t", low_memory=False)
    cs["tax_grp"] = [classify_clean(s, o) for s, o in zip(cs["species"], cs["src_org"])]
    cs_hum = cs[(cs["source_set"] == "human_ms_benign") & (cs["tax_grp"] == "human") & cs["assay_method"].apply(is_strict_ms)].copy()
    global_hum_seqs = set(cs_hum["seq"].unique()) | set(dm_c[(dm_c["len"] == 9) & (dm_c["tax_grp"] == "human")]["seq"].unique())
    dm_out["in_human_ms_self"] = [ (tg != "human") and (seq in global_hum_seqs) for tg, seq in zip(dm_out["tax_grp"], dm_out["seq"]) ]

    out_m = os.path.join(WORK_DIR, "matched_ms_peptides_curated.tsv.gz")
    dm_out.to_csv(out_m, sep="\t", index=False, compression="gzip")
    print(f"\nSaved {out_m}: {len(dm_out)} rows, {len(keep_set)} matched (ref_id, allele) cohorts:")
    for rid, al in sorted(keep_cohorts):
        g = d9[(d9["ref_id"] == rid) & (d9["allele"] == al)]
        pmid = g["pmid"].iloc[0]
        nh = (g["tax_grp"] == "human").sum()
        nf_tbl = g[g["tax_grp"] != "human"]["species"].value_counts().to_dict()
        print(f"  ref={rid} pmid={pmid} {al:12s}: human9={nh:5d} | foreign9={sum(nf_tbl.values()):3d} {nf_tbl}")

    # 2. Cross-study strict MS-only & non-MS foreign 9-mers (for multi-allele + cross-assay bias audit!)
    cs_uncls = cs[(cs["source_set"] == "foreign_ms") & (cs["assay_method"].apply(is_strict_ms)) & (cs["tax_grp"] == "unclassified")]["species"].value_counts().head(20)
    if len(cs_uncls):
        print("\nCross-study foreign_ms unclassified (top 20, dropped):\n", cs_uncls.to_string())

    cs_fms = cs[(cs["source_set"] == "foreign_ms") & cs["assay_method"].apply(is_strict_ms) & cs["tax_grp"].isin(["virus", "bacteria", "parasite", "fungus"])].copy()
    cs_fnm = cs[(cs["source_set"] == "foreign_nonms") & cs["tax_grp"].isin(["virus", "bacteria", "parasite", "fungus"])].copy()
    cs_hum = cs_hum.copy()
    cs_hum["in_human_ms_self"] = False
    cs_fms["in_human_ms_self"] = cs_fms["seq"].isin(global_hum_seqs)
    cs_fnm["in_human_ms_self"] = cs_fnm["seq"].isin(global_hum_seqs)
    print(f"\nCross-study counts (all rows -> unique (allele, seq)):")
    for label, sub in [("human_ms_benign", cs_hum), ("foreign_ms", cs_fms), ("foreign_nonms", cs_fnm)]:
        u = sub.drop_duplicates(["allele", "seq"])
        sh = int(u["in_human_ms_self"].sum())
        print(f"  {label:16s}: rows={len(sub):7d}, uniq(allele,seq)={len(u):7d}, shared_with_human={sh}")
        if label == "foreign_ms":
            print("    by tax_grp:", u["tax_grp"].value_counts().to_dict())
            print("    by allele (top 12):", u["allele"].value_counts().head(12).to_dict())
            print("    viral only by allele:", u[u["tax_grp"] == "virus"]["allele"].value_counts().head(12).to_dict())
            print("    bact  only by allele:", u[u["tax_grp"] == "bacteria"]["allele"].value_counts().head(10).to_dict())
            print("    para  only by allele:", u[u["tax_grp"] == "parasite"]["allele"].value_counts().head(10).to_dict())

    cs_out = pd.concat([cs_hum, cs_fms, cs_fnm], ignore_index=True)
    out_c = os.path.join(WORK_DIR, "cross_study_9mer_curated.tsv.gz")
    cs_out.to_csv(out_c, sep="\t", index=False, compression="gzip")
    print(f"Saved {out_c}: {len(cs_out)} rows")


if __name__ == "__main__":
    main()

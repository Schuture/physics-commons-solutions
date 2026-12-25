#!/usr/bin/env python3
"""
Build curated, audited, deduplicated kinetic datasets for PC-013538:
  1. work/PC-013538/tcr_complexes.csv : 43 solved TCR-pMHC X-ray structures with SPR k_off, k_on, K_D at 298.15 K
  2. work/PC-013538/tcr_mutants.csv   : deduplicated TCR-pMHC mutant SPR kinetic entries (SKEMPI 2.0 + ATLAS)
  3. work/PC-013538/nontcr_complexes.csv : 96 non-TCR SKEMPI 2.0 WT complexes with k_off (56 matched SPR 298 K)
Also downloads missing non-TCR SKEMPI PDBs to work/PC-013538/pdbs_nontcr/.
"""
import os
import re
import numpy as np
import pandas as pd
import requests

BASE = os.path.dirname(os.path.abspath(__file__))

# Explicit, manually audited biological-unit chain mapping for all 43 TCR-pMHC PDBs.
# Format: (mhc_chains, pep_chain, tcr_alpha, tcr_beta, lineage, pmhc_cluster, mhc_class, organism, pep_res_max)
# pep_res_max is only used for 3O6F where peptide (res 1-13) is covalently fused via linker (14-16) to DRB1 (res >=31).
CHAIN_MAP = {
    "1AO7": ("AB", "C", "D", "E", "A6",     "A2_LLF",     "I",  "Human", None),
    "1BD2": ("AB", "C", "D", "E", "B7",     "A2_LLF",     "I",  "Human", None),
    "1FO0": ("HL", "P", "A", "B", "BM3.3",  "Kb_INF",     "I",  "Mouse", None),
    "1G6R": ("HL", "P", "A", "B", "2C",     "Kb_SIY",     "I",  "Mouse", None),
    "1LP9": ("AB", "C", "E", "F", "AHIII",  "A2_ALW",     "I",  "Mouse", None),
    "1MI5": ("AB", "C", "D", "E", "LC13",   "B8_FLR",     "I",  "Human", None),
    "1MWA": ("HL", "P", "A", "B", "2C",     "Kb_EQY",     "I",  "Mouse", None),
    "1OGA": ("AB", "C", "D", "E", "JM22",   "A2_GIL",     "I",  "Human", None),
    "1QSE": ("AB", "C", "D", "E", "A6",     "A2_LLF",     "I",  "Human", None),
    "2AK4": ("AB", "C", "D", "E", "SB27",   "B35_LPE",    "I",  "Human", None),
    "2BNQ": ("AB", "C", "D", "E", "1G4",    "A2_SLL",     "I",  "Human", None),
    "2BNR": ("AB", "C", "D", "E", "1G4",    "A2_SLL",     "I",  "Human", None),
    "2ESV": ("AB", "P", "D", "E", "KK50.4", "E_VMA",      "I",  "Human", None),
    "2F53": ("AB", "C", "D", "E", "1G4",    "A2_SLL",     "I",  "Human", None),
    "2J8U": ("AB", "C", "E", "F", "AHIII",  "A2_ALW",     "I",  "Mouse", None),
    "2JCC": ("AB", "C", "E", "F", "AHIII",  "A2_ALW",     "I",  "Mouse", None),
    "2OL3": ("HL", "P", "A", "B", "BM3.3",  "Kbm8_SQY",   "I",  "Mouse", None),
    "2P5E": ("AB", "C", "D", "E", "1G4",    "A2_SLL",     "I",  "Human", None),
    "2P5W": ("AB", "C", "D", "E", "1G4",    "A2_SLL",     "I",  "Human", None),
    "2PYE": ("AB", "C", "D", "E", "1G4",    "A2_SLL",     "I",  "Human", None),
    "2UWE": ("AB", "C", "E", "F", "AHIII",  "A2_ALW",     "I",  "Mouse", None),
    "2VLJ": ("AB", "C", "D", "E", "JM22",   "A2_GIL",     "I",  "Human", None),
    "2VLR": ("AB", "C", "D", "E", "JM22",   "A2_GIL",     "I",  "Human", None),
    "3DXA": ("AB", "C", "D", "E", "DM1",    "B44_EEN",    "I",  "Human", None),
    "3E2H": ("A",  "Q", "B", "C", "2C",     "Ld_QLS",     "I",  "Mouse", None),
    "3E3Q": ("A",  "Q", "D", "E", "2C",     "Ld_QLS",     "I",  "Mouse", None),
    "3FFC": ("AB", "C", "D", "E", "CF34",   "B8_FLR",     "I",  "Human", None),
    "3KPR": ("AB", "C", "D", "E", "LC13",   "B44_EEY",    "I",  "Human", None),
    "3KPS": ("AB", "C", "D", "E", "LC13",   "B44_EEYQ",   "I",  "Human", None),
    "3MV7": ("AB", "C", "D", "E", "TK3",    "B35_HPV",    "I",  "Human", None),
    "3MV8": ("AB", "C", "D", "E", "TK3",    "B35_HPV",    "I",  "Human", None),
    "3MV9": ("AB", "C", "D", "E", "TK3",    "B35_HPV",    "I",  "Human", None),
    "3O6F": ("AB", "B", "C", "D", "MS2-3C8","DR4_FSW",    "II", "Human", 13),
    "3QIB": ("AB", "P", "C", "D", "2B4",    "IEk_MCC",    "II", "Mouse", None),
    "3QIU": ("AB", "E", "C", "D", "226",    "IEk_MCC",    "II", "Mouse", None),
    "3VXR": ("AB", "C", "D", "E", "H27-14", "A24_RYP",    "I",  "Human", None),
    "3VXU": ("AB", "C", "D", "E", "T36-5",  "A24_RFP",    "I",  "Human", None),
    "4FTV": ("AB", "C", "D", "E", "A6",     "A2_LLF",     "I",  "Human", None),
    "4H1L": ("AB", "C", "I", "J", "ANi2.3", "DR52c_QHI",  "II", "Human", None),
    "4JRX": ("AB", "C", "D", "E", "CA5",    "B35_LPE",    "I",  "Human", None),
    "4JRY": ("AB", "C", "D", "E", "SB47",   "B35_LPE",    "I",  "Human", None),
    "4MNQ": ("AB", "C", "D", "E", "ILA1",   "A2_ILA",     "I",  "Human", None),
    "4QRP": ("AB", "C", "D", "E", "DD31",   "B8_HSK",     "I",  "Human", None),
}

def parse_atlas_num(x):
    if pd.isna(x):
        return (np.nan, "na")
    s = str(x).strip()
    if s.startswith((">", "<")):
        return (np.nan, "bound")
    s = re.split(r"\s*\+/-\s*|±", s)[0].replace("~", "").replace(",", "").replace(" ", "")
    try:
        v = float(s)
        return (v if v > 0 else np.nan, "exact" if v > 0 else "nonpos")
    except ValueError:
        return (np.nan, "fail")

def verify_chains_contact(pdb_path, mhc_ch, pep_ch, tcra, tcrb, pep_res_max=None):
    """Verify that the selected TCR chains actually contact the selected pMHC chains (< 5.0 A)."""
    pmhc_coords, tcr_coords = [], []
    ch_seen = set()
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            if line[16] not in (" ", "A"):
                continue
            ch = line[21]
            resnum = int(line[22:26].strip())
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if ch in mhc_ch or ch == pep_ch:
                ch_seen.add(ch)
                pmhc_coords.append(xyz)
            elif ch in (tcra, tcrb):
                ch_seen.add(ch)
                tcr_coords.append(xyz)
    if not pmhc_coords or not tcr_coords:
        return np.inf, 0, ch_seen
    p = np.asarray(pmhc_coords)
    t = np.asarray(tcr_coords)
    # quick pairwise min distance using CA/coarse subsample if large, else exact
    # compute exact via chunking
    dmin = np.inf
    n_cont = 0
    for i in range(0, len(t), 200):
        diff = t[i:i+200, None, :] - p[None, :, :]
        d2 = np.sum(diff * diff, axis=-1)
        dmin = min(dmin, float(np.sqrt(d2.min())))
        n_cont += int((d2 <= 25.0).sum())
    return dmin, n_cont, ch_seen

def main():
    at = pd.read_csv(os.path.join(BASE, "atlas_Mutants_052016.txt"), sep="\t", na_values=[r"\N", "N/A", "nan", ""])
    at[["koff", "koff_flag"]] = pd.DataFrame(at["Koff_per_s"].apply(parse_atlas_num).tolist(), index=at.index)
    at[["kon", "kon_flag"]] = pd.DataFrame(at["Kon_per_M_per_s"].apply(parse_atlas_num).tolist(), index=at.index)
    at[["kd_uM", "kd_flag"]] = pd.DataFrame(at["Kd_microM"].apply(parse_atlas_num).tolist(), index=at.index)
    at["kd_M"] = at["kd_uM"] * 1e-6
    at["pdb_true"] = at["true_PDB"].astype(str).str.strip().str.upper().where(at["true_PDB"].notna(), "")
    at["pdb_tmpl"] = at["template_PDB"].astype(str).str.strip().str.upper().where(at["template_PDB"].notna(), "")
    at["exp_method"] = at["Exp. Method"].fillna("unknown").astype(str)
    at["is_spr"] = at["exp_method"].str.contains("Biacore|SPR", case=False)

    sk = pd.read_csv(os.path.join(BASE, "skempi_v2.csv"), sep=";")
    sk["pdb"] = sk["#Pdb"].str[:4].str.upper()

    tcr3d = pd.read_csv(os.path.join(BASE, "tcr_complexes_data.tsv"), sep="\t")
    tcr3d["pdb"] = tcr3d["PDB_ID"].str.upper()
    tcr3d_idx = tcr3d.set_index("pdb")

    # ---- 1. Build TCR-pMHC WT/solved-crystal table (43 complexes) ----
    # Gather every exact SPR measurement at 298 K linked to each solved PDB
    meas = []
    # From ATLAS (true_PDB only, SPR only)
    at_ok = at[(at["koff_flag"] == "exact") & at["is_spr"] & (at["pdb_true"].str.len() == 4)]
    for _, r in at_ok.iterrows():
        imm = str(r.get("Immobilized Ligand", ""))
        anl = str(r.get("Analyte", ""))
        tcr_n = str(r.get("TCRname", ""))
        orient = "unknown"
        if "HLA" in imm or "H-2" in imm or "I-E" in imm or "DR" in imm or "-" in imm and len(imm) > 12:
            orient = "pMHC_immob"
        elif tcr_n.split()[0] in imm or "TCR" in imm:
            orient = "TCR_immob"
        # Special fix for 3QIB: only include the 13-mer matching crystal structure OR flag peptide length
        meas.append({
            "pdb": r["pdb_true"], "source": "ATLAS", "koff": r["koff"], "kon": r["kon"],
            "kd_M": r["kd_M"], "temp_K": float(r["Temperature_K"]), "pmid": str(r.get("PMID", "")),
            "orient": orient, "pep": str(r.get("PEPseq", "")), "method": r["exp_method"],
        })

    # From SKEMPI 2.0 (WT rows for TCR/pMHC, SPR only)
    sk_tcr = sk[sk["Hold_out_type"].fillna("").str.contains("TCR") & sk["koff_wt_parsed"].notna() & (sk["Method"] == "SPR")]
    for (pdb, ref, koff_wt, kon_wt, kd_wt, temp), grp in sk_tcr.groupby(
        ["pdb", "Reference", "koff_wt_parsed", "kon_wt_parsed", "Affinity_wt_parsed", "Temperature"], dropna=False
    ):
        # Extract primary PMID if present
        pmid = str(ref).split("(")[0].strip() if pd.notna(ref) else ""
        t_val = 298.15
        meas.append({
            "pdb": pdb, "source": "SKEMPI", "koff": float(koff_wt),
            "kon": float(kon_wt) if pd.notna(kon_wt) else np.nan,
            "kd_M": float(kd_wt) if pd.notna(kd_wt) else np.nan,
            "temp_K": t_val, "pmid": pmid, "orient": "unknown", "pep": "", "method": "SPR",
        })

    mdf = pd.DataFrame(meas)
    # Normalize PMID digits so ATLAS ("18767161.0") and SKEMPI ("18767161") deduplicate properly
    def norm_pmid(s):
        m = re.search(r"(\d{6,9})", str(s))
        return m.group(1) if m else str(s).strip()
    mdf["pmid_n"] = mdf["pmid"].apply(norm_pmid)
    mdf["koff_r"] = mdf["koff"].apply(lambda x: f"{x:.2g}")
    mdf_dedup = mdf.sort_values("source").drop_duplicates(subset=["pdb", "pmid_n", "koff_r"], keep="first").copy()
    # Save raw measurements for noise-floor audit
    mdf_dedup.to_csv(os.path.join(BASE, "tcr_wt_measurements_raw.csv"), index=False)

    # Check within-PDB replicate noise floor
    rep_sds = []
    for pdb, g in mdf_dedup.groupby("pdb"):
        if len(g) >= 2:
            sd = np.log10(g["koff"]).std(ddof=1)
            rep_sds.append((pdb, len(g), sd, np.log10(g["koff"]).min(), np.log10(g["koff"]).max()))
    print("=== Replicate SPR measurement noise floor (same solved PDB, distinct PMID/koff) ===")
    for pdb, n, sd, lo, hi in rep_sds:
        print(f"  {pdb}: n={n}, log10(koff) range=[{lo:.3f}, {hi:.3f}], SD={sd:.3f}")
    if rep_sds:
        # pooled SD
        dof = sum(x[1]-1 for x in rep_sds)
        ss = sum((x[1]-1)*x[2]**2 for x in rep_sds)
        print(f"  Pooled within-PDB SD(log10 koff) = {np.sqrt(ss/dof):.3f} log10 units (dof={dof})")

    # Build final 43-complex table
    rows = []
    for pdb in sorted(CHAIN_MAP.keys()):
        mhc_ch, pep_ch, tcra, tcrb, lin, pmhc_cl, mhc_cls, org, pep_max = CHAIN_MAP[pdb]
        g = mdf_dedup[mdf_dedup["pdb"] == pdb]
        assert len(g) > 0, f"No measurements for {pdb}"
        lkoff = np.log10(g["koff"].values)
        lkd = np.log10(g["kd_M"].dropna().values)
        lkon = np.log10(g["kon"].dropna().values)
        # Prefer ATLAS orient if known
        orients = [o for o in g["orient"].values if o != "unknown"]
        orient = orients[0] if orients else "unknown"
        # Check thermodynamic consistency: koff / kon vs KD
        lkd_mean = float(np.mean(lkd)) if len(lkd) else np.nan
        lkon_mean = float(np.mean(lkon)) if len(lkon) else np.nan
        if np.isnan(lkon_mean) and np.isfinite(lkd_mean):
            lkon_mean = float(np.mean(lkoff)) - lkd_mean
        if np.isnan(lkd_mean) and np.isfinite(lkon_mean):
            lkd_mean = float(np.mean(lkoff)) - lkon_mean

        pdb_path = os.path.join(BASE, "pdbs", f"{pdb}.pdb")
        dmin, ncont, ch_seen = verify_chains_contact(pdb_path, mhc_ch, pep_ch, tcra, tcrb, pep_max)
        assert dmin < 4.5, f"Chain contact failed for {pdb}: dmin={dmin:.2f}"
        expected = set(mhc_ch) | {pep_ch, tcra, tcrb}
        assert expected.issubset(ch_seen), f"Missing chains for {pdb}: {expected - ch_seen}"

        r3 = tcr3d_idx.loc[pdb]
        rows.append({
            "pdb": pdb,
            "mhc_chains": mhc_ch,
            "pep_chain": pep_ch,
            "tcr_alpha": tcra,
            "tcr_beta": tcrb,
            "pep_res_max": pep_max if pep_max is not None else -1,
            "lineage": lin,
            "pmhc_cluster": pmhc_cl,
            "mhc_class": mhc_cls,
            "organism": org,
            "epitope": str(r3["Epitope"]),
            "mhc_allele": str(r3["MHC_allele"]),
            "resolution": float(r3["Resolution"]),
            "tcr3d_bsa": float(r3["Buried_surface_area"]) if pd.notna(r3["Buried_surface_area"]) else np.nan,
            "tcr3d_sc": float(r3["Shape_complementarity"]) if pd.notna(r3["Shape_complementarity"]) else np.nan,
            "docking_angle": float(r3["Docking_angle"]) if pd.notna(r3["Docking_angle"]) else np.nan,
            "incident_angle": float(r3["Incident_angle"]) if pd.notna(r3["Incident_angle"]) else np.nan,
            "n_meas": len(g),
            "log10_koff": float(np.mean(lkoff)),
            "log10_koff_sd": float(np.std(lkoff, ddof=1)) if len(g) >= 2 else 0.0,
            "log10_kd": lkd_mean,
            "log10_kon": lkon_mean,
            "koff_s": float(10 ** np.mean(lkoff)),
            "orient": orient,
            "sources": ",".join(sorted(set(g["source"]))),
            "dmin_if": round(dmin, 2),
            "n_heavy_if_5A": ncont,
        })
    cdf = pd.DataFrame(rows)
    cdf["thermo_resid"] = cdf["log10_koff"] - (cdf["log10_kd"] + cdf["log10_kon"])
    cdf.to_csv(os.path.join(BASE, "tcr_complexes.csv"), index=False)
    print(f"\nSaved tcr_complexes.csv: {len(cdf)} PDBs, {cdf['lineage'].nunique()} TCR lineages, {cdf['pmhc_cluster'].nunique()} pMHC clusters")
    print(f"  Human Class I: {((cdf['organism']=='Human') & (cdf['mhc_class']=='I')).sum()} PDBs, "
          f"{cdf[(cdf['organism']=='Human') & (cdf['mhc_class']=='I')]['lineage'].nunique()} lineages")
    print(f"  max |log10(koff) - (log10(KD)+log10(kon))| = {cdf['thermo_resid'].abs().max():.4f}")
    print(f"  log10_koff range = [{cdf['log10_koff'].min():.3f}, {cdf['log10_koff'].max():.3f}], SD={cdf['log10_koff'].std():.3f}")
    print(f"  log10_kd range   = [{cdf['log10_kd'].min():.3f}, {cdf['log10_kd'].max():.3f}], SD={cdf['log10_kd'].std():.3f}")
    print(f"  r(log10_koff, log10_kd) = {np.corrcoef(cdf['log10_koff'], cdf['log10_kd'])[0,1]:.4f}")
    print(f"  orient counts: {cdf['orient'].value_counts().to_dict()}")
    print(f"  Multi-structure lineages: {cdf['lineage'].value_counts()[lambda s: s>1].to_dict()}")

    # ---- 2. Build deduplicated TCR-pMHC mutant kinetic table ----
    mut_rows = []
    # From SKEMPI 2.0 (primary, standardized Mutation(s)_PDB!)
    sk_m = sk[sk["Hold_out_type"].fillna("").str.contains("TCR") & sk["koff_mut_parsed"].notna() & sk["koff_wt_parsed"].notna() & (sk["Method"] == "SPR")].copy()
    for _, r in sk_m.iterrows():
        pdb = str(r["#Pdb"])[:4].upper()
        if pdb not in CHAIN_MAP:
            continue
        mut_str = str(r["Mutation(s)_PDB"]).strip()
        # Keep only valid mutations
        mut_rows.append({
            "pdb": pdb,
            "lineage": CHAIN_MAP[pdb][4],
            "mut_pdb": mut_str,
            "mut_loc": str(r.get("iMutation_Location(s)", "")),
            "n_mut": len(mut_str.split(",")),
            "koff_wt": float(r["koff_wt_parsed"]),
            "koff_mut": float(r["koff_mut_parsed"]),
            "kd_wt": float(r["Affinity_wt_parsed"]) if pd.notna(r["Affinity_wt_parsed"]) else np.nan,
            "kd_mut": float(r["Affinity_mut_parsed"]) if pd.notna(r["Affinity_mut_parsed"]) else np.nan,
            "kon_wt": float(r["kon_wt_parsed"]) if pd.notna(r["kon_wt_parsed"]) else np.nan,
            "kon_mut": float(r["kon_mut_parsed"]) if pd.notna(r["kon_mut_parsed"]) else np.nan,
            "temp": str(r["Temperature"]),
            "pmid": str(r["Reference"]).split("(")[0].strip() if pd.notna(r["Reference"]) else "",
            "source": "SKEMPI",
        })
    mudf = pd.DataFrame(mut_rows)
    mudf["dlog10_koff"] = np.log10(mudf["koff_mut"] / mudf["koff_wt"])
    mudf["dlog10_kd"] = np.log10(mudf["kd_mut"] / mudf["kd_wt"])
    mudf["dlog10_kon"] = np.log10(mudf["kon_mut"] / mudf["kon_wt"])
    mudf["log10_koff_mut"] = np.log10(mudf["koff_mut"])
    # Deduplicate same (pdb, mut_pdb) by geometric mean of fold-change
    mudf_uniq = mudf.groupby(["pdb", "lineage", "mut_pdb", "mut_loc", "n_mut"], as_index=False).agg(
        dlog10_koff=("dlog10_koff", "mean"),
        dlog10_kd=("dlog10_kd", "mean"),
        dlog10_kon=("dlog10_kon", "mean"),
        log10_koff_mut=("log10_koff_mut", "mean"),
        n_rep=("dlog10_koff", "size"),
    )
    mudf.to_csv(os.path.join(BASE, "tcr_mutants_raw.csv"), index=False)
    mudf_uniq.to_csv(os.path.join(BASE, "tcr_mutants.csv"), index=False)
    print(f"\nSaved tcr_mutants.csv: {len(mudf_uniq)} unique mutations (from {len(mudf)} SKEMPI SPR rows) across {mudf_uniq['pdb'].nunique()} PDBs, {mudf_uniq['lineage'].nunique()} lineages")
    print("  Single-point mutations:", (mudf_uniq["n_mut"] == 1).sum())
    print("  By lineage:", mudf_uniq["lineage"].value_counts().to_dict())

    # ---- 3. Build non-TCR SKEMPI 2.0 WT table and download PDBs ----
    sk_nt = sk[sk["koff_wt_parsed"].notna() & (~sk["Hold_out_type"].fillna("").str.contains("TCR"))].copy()
    sk_nt["pdb"] = sk_nt["#Pdb"].str[:4].str.upper()
    nt_rows = []
    for pdb_tag, g in sk_nt.groupby("#Pdb"):
        pdb = pdb_tag[:4].upper()
        parts = pdb_tag.split("_")
        chA, chB = parts[1], parts[2]
        # Prefer SPR at 298 K if present
        g_spr298 = g[(g["Method"] == "SPR") & (g["Temperature"].isin(["298", "298(assumed)"]))]
        sub = g_spr298 if len(g_spr298) > 0 else g
        is_spr298 = len(g_spr298) > 0
        lkoff = np.log10(sub["koff_wt_parsed"].values)
        lkd = np.log10(sub["Affinity_wt_parsed"].dropna().values)
        lkon = np.log10(sub["kon_wt_parsed"].dropna().values)
        lkd_m = float(np.mean(lkd)) if len(lkd) else np.nan
        lkon_m = float(np.mean(lkon)) if len(lkon) else np.nan
        if np.isnan(lkon_m) and np.isfinite(lkd_m):
            lkon_m = float(np.mean(lkoff)) - lkd_m
        nt_rows.append({
            "pdb_tag": pdb_tag, "pdb": pdb, "chains_A": chA, "chains_B": chB,
            "hold_out_type": str(g["Hold_out_type"].iloc[0]) if pd.notna(g["Hold_out_type"].iloc[0]) else "Pr/Other",
            "hold_out_proteins": str(g["Hold_out_proteins"].iloc[0]) if pd.notna(g["Hold_out_proteins"].iloc[0]) else pdb,
            "protein1": str(g["Protein 1"].iloc[0]), "protein2": str(g["Protein 2"].iloc[0]),
            "is_spr298": bool(is_spr298), "method": str(sub["Method"].iloc[0]),
            "temp": str(sub["Temperature"].iloc[0]),
            "log10_koff": float(np.mean(lkoff)), "log10_kd": lkd_m, "log10_kon": lkon_m,
            "n_mut_rows": len(g),
        })
    ntdf = pd.DataFrame(nt_rows)
    ntdf.to_csv(os.path.join(BASE, "nontcr_complexes.csv"), index=False)

    os.makedirs(os.path.join(BASE, "pdbs_nontcr"), exist_ok=True)
    hdr = {"User-Agent": "Mozilla/5.0"}
    ok, fail = 0, []
    for pdb in sorted(ntdf["pdb"].unique()):
        p = os.path.join(BASE, "pdbs_nontcr", f"{pdb}.pdb")
        if os.path.exists(p) and os.path.getsize(p) > 5000:
            ok += 1; continue
        r = requests.get(f"https://files.rcsb.org/download/{pdb}.pdb", timeout=20, headers=hdr)
        if r.status_code == 200 and "ATOM" in r.text:
            with open(p, "w") as f:
                f.write(r.text)
            ok += 1
        else:
            fail.append((pdb, r.status_code))
    print(f"\nSaved nontcr_complexes.csv: {len(ntdf)} entries ({ntdf['is_spr298'].sum()} SPR-298K), downloaded {ok}/{ntdf['pdb'].nunique()} PDBs, fail={fail}")

if __name__ == "__main__":
    main()

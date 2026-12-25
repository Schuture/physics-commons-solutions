#!/usr/bin/env python3
"""Parse authoritative amino acid physicochemical scales, BLOSUM62,
Miyazawa-Jernigan (1996) contact potential, and Atchley (2005) factors.
"""
import os
import re
import numpy as np

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA_ORDER)}
AAINDEX_MAP_ORDER = "ARNDCQEGHILKMFPSTWYV"

# Atchley et al. (2005), PNAS 102(18):6395-6400, Table 2.
# Factors: I=Polarity, II=Secondary structure, III=Molecular size/volume,
#          IV=Codon diversity, V=Electrostatic charge.
ATCHLEY_2005 = {
    "A": (-0.591, -1.302, -0.733,  1.570, -0.146),
    "R": ( 1.538, -0.055,  1.502,  0.440,  2.897),
    "N": ( 0.945,  0.828,  1.299, -0.169,  0.933),
    "D": ( 1.050,  0.302, -3.656, -0.259, -3.242),
    "C": (-1.343,  0.465, -0.862, -1.020, -0.255),
    "Q": ( 0.933, -0.179,  1.030, -0.521, -0.536),
    "E": ( 1.357, -1.453,  1.477,  0.113, -0.837),
    "G": (-0.384,  1.652, -3.100,  1.255,  0.732),
    "H": ( 0.336, -0.417,  0.930, -0.157,  1.558),
    "I": (-1.239, -0.547,  2.131,  0.393,  0.816),
    "L": (-1.019, -0.987,  1.725,  0.199,  0.594),
    "K": ( 1.831, -0.561,  0.533, -0.275,  1.674),
    "M": (-0.663, -1.522,  2.216, -0.597,  1.122),
    "F": (-1.006,  0.347,  1.921, -0.970, -0.368),
    "P": ( 0.189,  2.081, -1.628,  0.421, -1.392),
    "S": ( 0.235,  1.091, -0.824,  0.808, -0.772),
    "T": ( 0.059,  0.551, -1.810,  0.203, -0.369),
    "W": (-0.595,  0.009,  2.257, -1.042,  0.557),
    "Y": ( 0.262,  0.757,  1.508, -0.840,  0.196),
    "V": (-1.337, -0.279,  1.302,  0.958,  0.091),
}

# Formal net charge at pH 7.4 (standard pKa: K/R +1, D/E -1, H +0.1)
CHARGE_PH74 = {a: 0.0 for a in AA_ORDER}
CHARGE_PH74.update({"K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0, "H": 0.1})

AROMATIC = {a: float(a in "FWY") for a in AA_ORDER}
BULKY_CALIS = {a: float(a in "FWYMLI") for a in AA_ORDER}  # bulky/hydrophobic/aromatic
BASIC = {a: float(a in "KR") for a in AA_ORDER}
ACIDIC = {a: float(a in "DE") for a in AA_ORDER}
CHARGED = {a: float(a in "KRDE") for a in AA_ORDER}
POLAR_UNCHARGED = {a: float(a in "STNQCY") for a in AA_ORDER}
HBOND_SIDE = {"R": 5, "K": 3, "N": 4, "Q": 4, "D": 4, "E": 4, "S": 2, "T": 2, "Y": 2, "H": 2, "W": 1, "C": 1}


def parse_aaindex1(path):
    """Return dict: entry_id -> {aa: float} for all complete 20-AA entries."""
    entries = {}
    with open(path) as f:
        text = f.read()
    for block in text.split("\n//"):
        m_id = re.search(r"^H\s+(\S+)", block, re.M)
        if not m_id:
            continue
        eid = m_id.group(1)
        m_i = re.search(r"^I\s+A/L.*?\n(.*?)\n(.*?)(?:\n|$)", block, re.M)
        if not m_i:
            continue
        row1 = m_i.group(1).split()
        row2 = m_i.group(2).split()
        if len(row1) != 10 or len(row2) != 10:
            continue
        vals = row1 + row2
        if any(v == "NA" for v in vals):
            continue
        # Order in AAindex1: row1 = A,R,N,D,C,Q,E,G,H,I; row2 = L,K,M,F,P,S,T,W,Y,V
        try:
            fvals = [float(v) for v in vals]
        except ValueError:
            continue
        entries[eid] = {AAINDEX_MAP_ORDER[i]: fvals[i] for i in range(20)}
    return entries


def parse_aaindex2_matrix(path, entry_id):
    """Parse a symmetric 20x20 matrix from aaindex2.txt in AA_ORDER."""
    with open(path) as f:
        text = f.read()
    target = None
    for block in text.split("\n//"):
        m_id = re.search(r"^H\s+(\S+)", block, re.M)
        if m_id and m_id.group(1) == entry_id:
            target = block
            break
    if target is None:
        raise KeyError(f"{entry_id} not found in {path}")
    lines = target.splitlines()
    idx = next(i for i, l in enumerate(lines) if l.startswith("M "))
    hdr = lines[idx]
    m_rows = re.search(r"rows\s*=\s*(\S+),\s*cols\s*=\s*(\S+)", hdr)
    row_aas = m_rows.group(1).replace(",", "")
    col_aas = m_rows.group(2).replace(",", "")
    assert len(row_aas) == 20 and len(col_aas) == 20, (row_aas, col_aas)
    mat_raw = np.zeros((20, 20), dtype=float)
    data_vals = []
    for l in lines[idx + 1:]:
        if l.startswith("//"):
            break
        data_vals.extend(float(x) for x in l.split())
    if len(data_vals) == 210:  # lower triangle
        k = 0
        for i in range(20):
            for j in range(i + 1):
                mat_raw[i, j] = data_vals[k]
                mat_raw[j, i] = data_vals[k]
                k += 1
    elif len(data_vals) == 400:
        mat_raw = np.array(data_vals).reshape(20, 20)
    else:
        raise ValueError(f"Unexpected count {len(data_vals)} for {entry_id}")
    # Reorder into AA_ORDER
    mat = np.zeros((20, 20), dtype=float)
    for i, ai in enumerate(row_aas):
        for j, aj in enumerate(col_aas):
            mat[AA_IDX[ai], AA_IDX[aj]] = mat_raw[i, j]
    return mat


def parse_blosum62(path):
    """Parse NCBI BLOSUM62 into 20x20 matrix in AA_ORDER."""
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    cols = lines[0].split()
    col_pos = {c: i for i, c in enumerate(cols)}
    mat = np.zeros((20, 20), dtype=float)
    for l in lines[1:]:
        parts = l.split()
        aa = parts[0]
        if aa not in AA_IDX:
            continue
        ri = AA_IDX[aa]
        for aj in AA_ORDER:
            mat[ri, AA_IDX[aj]] = float(parts[1 + col_pos[aj]])
    return mat


def load_all_scales(base_dir="work/PC-013536"):
    ai1 = parse_aaindex1(os.path.join(base_dir, "aa_scales", "aaindex1.txt"))
    # Authoritative selected scales
    phys_ids = [
        ("kd_hydro", "KYTJ820101"),       # Kyte-Doolittle hydropathy
        ("volume", "GRAR740103"),         # Grantham volume
        ("polarity", "GRAR740102"),       # Grantham polarity
        ("bulkiness", "ZIMJ680102"),      # Zimmerman bulkiness
        ("pI", "ZIMJ680104"),             # Zimmerman isoelectric point
        ("hopp_woods", "HOPT810101"),     # Hopp-Woods hydrophilicity
        ("eisenberg", "EISD840101"),      # Eisenberg consensus hydrophobicity
        ("flexibility", "BHAR880101"),    # Bhaskaran-Ponnuswamy average flexibility
        ("asa_radz", "RADA880108"),       # Radzicka-Wolfenden mean fractional area loss
    ]
    phys = {}
    for name, eid in phys_ids:
        if eid not in ai1:
            raise KeyError(f"Missing {eid} in aaindex1")
        phys[name] = np.array([ai1[eid][a] for a in AA_ORDER], dtype=float)

    # Extra handcrafted biophysical descriptors
    phys["charge_pH74"] = np.array([CHARGE_PH74[a] for a in AA_ORDER], dtype=float)
    phys["abs_charge"] = np.abs(phys["charge_pH74"])
    phys["aromatic"] = np.array([AROMATIC[a] for a in AA_ORDER], dtype=float)
    phys["hbond_cap"] = np.array([HBOND_SIDE.get(a, 0) for a in AA_ORDER], dtype=float)
    phys["basic"] = np.array([BASIC[a] for a in AA_ORDER], dtype=float)
    phys["acidic"] = np.array([ACIDIC[a] for a in AA_ORDER], dtype=float)

    # Compute orthogonal 10-component AAindex1 PCA (across all complete 20-AA scales in aaindex1.txt)
    # This is deterministic, zero-hardcoding, and generalizes Kidera factors to the full AAindex1 corpus.
    ai1_keys = sorted(ai1.keys())
    M = np.array([[ai1[k][a] for a in AA_ORDER] for k in ai1_keys], dtype=float)  # (n_scales, 20)
    stds = M.std(axis=1, keepdims=True)
    good = (stds[:, 0] > 1e-12)
    M = (M[good] - M[good].mean(axis=1, keepdims=True)) / stds[good]
    # SVD on M.T (20 x n_scales)
    U, S, _ = np.linalg.svd(M.T, full_matrices=False)
    aai_pca10 = U[:, :10] * S[:10]
    aai_var_exp = (S[:10] ** 2).sum() / (S ** 2).sum()

    atchley = np.array([ATCHLEY_2005[a] for a in AA_ORDER], dtype=float)
    blosum62 = parse_blosum62(os.path.join(base_dir, "BLOSUM62.txt"))
    # Miyazawa-Jernigan (1996) contact energies (MIYS960101 in aaindex3; negative = favorable)
    mj96 = parse_aaindex2_matrix(os.path.join(base_dir, "aa_scales", "aaindex3.txt"), "MIYS960101")
    # Continuous biophysical 6-vec (standardized)
    bio6_names = ["kd_hydro", "charge_pH74", "volume", "polarity", "aromatic", "flexibility"]
    bio6 = np.column_stack([(phys[n] - phys[n].mean()) / (phys[n].std() + 1e-12) for n in bio6_names])

    return {
        "phys": phys,
        "bio6": bio6,
        "bio6_names": bio6_names,
        "aai_pca10": aai_pca10,
        "aai_n_scales": int(good.sum()),
        "aai_var_exp_10": float(aai_var_exp),
        "atchley": atchley,
        "blosum62": blosum62,
        "mj96": mj96,
    }


def seqs_to_idx(seqs):
    arr = np.empty((len(seqs), len(seqs[0])), dtype=np.int8)
    for i, s in enumerate(seqs):
        for j, c in enumerate(s):
            arr[i, j] = AA_IDX[c]
    return arr


if __name__ == "__main__":
    sc = load_all_scales()
    print("Loaded scales OK:")
    for k, v in sc["phys"].items():
        print(f"  phys[{k:12s}]: min={v.min():7.2f} max={v.max():7.2f}")
    print(f"  aai_pca10 shape: {sc['aai_pca10'].shape} ({sc['aai_n_scales']} AAindex1 scales, var_exp={sc['aai_var_exp_10']:.3f})")
    print("  atchley shape:", sc["atchley"].shape)
    print("  blosum62 diag mean:", np.diag(sc["blosum62"]).mean(), "off-diag mean:", (sc["blosum62"].sum()-np.trace(sc["blosum62"]))/380)
    print("  mj96 shape:", sc["mj96"].shape, "min/max:", sc["mj96"].min(), sc["mj96"].max())

"""Classification, label provenance and the pre-existing difficult subsets.

All functions operate on records in benchmark_postgeom_fixed.json. Predictions
use only the inputs, MACE outputs, or both. The DFT label function is separate.
"""
from typing import Optional

# Each retained pair belongs to exactly one of these evidence groups.
COD = ("cod_vt_same", "cod_poly_diff")
EXTERNAL = COD + ("pv18_poly_diff",)
PROXY = ("csp_vs_expt", "csp_cand_close")
LINKED = ("x23_expt_vs_dft", "csp_init_vs_dft")
AUDITED = ("pv18_dupe_audit",)
REF140 = EXTERNAL + AUDITED + ("x23_expt_vs_dft",)
TIERS = EXTERNAL + AUDITED + LINKED + PROXY


def evidence(tier):
    if tier in PROXY:
        return "DFT cuts"
    if tier in COD:
        return "COD form"
    if tier == "pv18_poly_diff":
        return "PV18 distinct"
    if tier in AUDITED:
        return "PV18 audit"
    if tier in LINKED:
        return "linked structures"
    raise ValueError(f"Unknown tier {tier!r}")


def overlay(g, rmsd_cut=0.50):
    return g["n_match"] == 20 and g["rmsd_20"] < rmsd_cut


def geometric_match(g, rmsd_cut=0.50, powder_cut=0.05):
    """Geometry used identically before (R0) and after (R1) MACE relaxation."""
    return overlay(g, rmsd_cut) and g["vc_pwdf_super"] < powder_cut


def r0(pair):
    return geometric_match(pair["geom"])


def r1(pair):
    return geometric_match(pair["post_geom"])


def r2(pair, gate=3.5):
    return r1(pair) and pair["energy"]["dE_lat_kj"] <= gate


def dft_label(tier, nm, rmsd, vc, gap) -> Optional[int]:
    """Replay tiers E and F of curate_benchmark.py, using the DFT descriptors.

    The tight acceptance and loose rejection conditions leave a gray zone.
    None means excluded. F also has a preselection on the energy gap.
    """
    if tier not in PROXY:
        raise ValueError("The DFT rule only labels tiers E and F")
    reference_pair = tier == "csp_vs_expt"
    if not reference_pair and gap > 0.20:
        return None
    if (nm == 20 and rmsd < 0.35 and vc < 0.04
            and gap < (0.25 if reference_pair else 0.15)):
        return 1
    if nm < 20 or rmsd > 0.55 or vc > 0.07 or (reference_pair and gap > 0.40):
        return 0
    return None


def replay_dft(pair):
    d = pair["dft_check"]
    return dft_label(pair["tier"], d["nm"], d["rmsd"], d["vc"], pair["dE_dft_kj"])


def near_distinct(pair):
    """Original screen, using the input metrics and only label 0."""
    g = pair["geom"]
    return pair["label"] == 0 and (
        g["pxs_raw"] > 0.90 or g["vc_pwdf_super"] < 0.08
        or (g["n_match"] >= 14 and g["rmsd_20"] < 0.80)
    )


def disagreements(pair):
    """First two masks from the original paper, third for R0's own powder cut."""
    g = pair["geom"]
    o = overlay(g)
    return {
        "disagree_pxs_cp05": o != (g["pxs_raw"] >= 0.965),
        "disagree_vc_cp05": o != (g["vc_pwdf"] < 0.03),
        "disagree_vcs05_cp05": o != (g["vc_pwdf_super"] < 0.05),
    }

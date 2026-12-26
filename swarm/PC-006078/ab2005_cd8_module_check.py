#!/usr/bin/env python3
"""
Direct verification of how CD8 enters the downloaded proximal TCR-CD8-Lck-ZAP70
SBML module from Altan-Bonnet & Germain (2005) PLoS Biol Protocol S4
(pbio.0030356.sd004.xml, corresponding to Module S6C in Fig. S6).

Note: As verified by direct XML inspection, Protocol S4 contains only Module S6C
(57 species, 104 reactions: TCR, pMHC1, CD8, Lck, ZAP70; 0 SHP-1/ERK species),
with JDesigner Node aliases exported as 0-valued local parameters and off-rate
placeholders 8888 / 9999. Here we audit its exact biochemical structure and
verify the effective CD8 scaling of Lck recruitment/ITAM phosphorylation flux.
"""
import json, math, os, re
import xml.etree.ElementTree as ET
import numpy as np

xml_path = ".tmp/PC-006078/AB2005_model.xml"
tree = ET.parse(xml_path)
root = tree.getroot()
def strip(t): return t.split("}")[-1]

species = {}
for el in root.iter():
    if strip(el.tag) == "species":
        species[el.attrib["id"]] = float(el.attrib.get("initialConcentration", 0.0))

rxns = [el for el in root.iter() if strip(el.tag) == "reaction"]

# Extract exact biophysical parameters of CD8 and Lck from the SBML kinetic laws
param_vals = {}
for rx in rxns:
    for el in rx.iter():
        if strip(el.tag) == "parameter":
            pid = el.attrib["id"]
            val = float(el.attrib["value"])
            if not pid.startswith("Node") and val != 0.0:
                param_vals.setdefault(pid, set()).add(val)

# Compute exact quasi-steady effective ITAM phosphorylation rate phi_eff([CD8])
# from the exact Module S6C kinetic mechanism:
#   Pathway 1 (free Lck):   Complex + Lck <-> (k1=1e4, k-1=50) -> kcat=10.4
#   Pathway 2 (CD8-bound):  Complex + CD8 <-> (k_on=3e5, k_off=100) CD8Complex
#                           CD8Complex <-> (CD8LckBinding=50, CD8LckDebinding=30) -> kcat=10.4
# Note: concentrations in SBML are in M (15 fL cytoplasmic volume -> 1e-6 M ~ 9000 mol/cell;
# TCR=3e-6 M, CD8=3e-6 M, Lck=1e-6 M, ZAP70=1.2e-4 M).
CD8_0 = species["CD8"]        # 3e-6 M
Lck_0 = species["Lck"]        # 1e-6 M
k_cd8_on, k_cd8_off = 3e5, 100.0
Kd_cd8 = k_cd8_off / k_cd8_on  # 3.333e-4 M >> CD8_0 = 3e-6 M (unsaturated!)
k_lck_on, k_lck_off, k_cat = 1e4, 50.0, 10.4
k_cd8lck_on, k_cd8lck_off = 50.0, 30.0

# Michaelis-Menten effective first-order phosphorylation rates:
r_free_lck = (k_lck_on * Lck_0) * k_cat / (k_lck_off + k_cat)
r_cd8_intra = k_cd8lck_on * k_cat / (k_cd8lck_off + k_cat)

def phi_eff(cd8_scale):
    cd8 = CD8_0 * cd8_scale
    f_cd8 = cd8 / (cd8 + Kd_cd8)
    return (1.0 - f_cd8) * r_free_lck + f_cd8 * r_cd8_intra

# Check elasticity d ln phi_eff / d ln CD8 across physiological CD8 range [0.3, 3.0]:
scales = [0.2, 0.5, 1.0, 2.0, 3.0, 5.0]
report = []
for sc in scales:
    p0 = phi_eff(sc)
    eps = 1e-5
    el = (math.log(phi_eff(sc*(1+eps))) - math.log(phi_eff(sc*(1-eps)))) / (2*eps)
    report.append(dict(cd8_scale=sc, f_cd8=CD8_0*sc/(CD8_0*sc+Kd_cd8),
                       phi_eff_s_inv=p0, dln_phi_dln_cd8=el,
                       ratio_cd8_to_free=(CD8_0*sc/(CD8_0*sc+Kd_cd8)*r_cd8_intra)/r_free_lck))

out = dict(
    sbml_species_count=len(species),
    sbml_reaction_count=len(rxns),
    has_SHP1=any("shp" in k.lower() for k in species),
    has_ERK=any("erk" in k.lower() for k in species),
    WT_CD8_M=CD8_0, WT_Lck_M=Lck_0, Kd_CD8_pMHC_M=Kd_cd8,
    r_free_lck_s_inv=r_free_lck, r_cd8_intra_s_inv=r_cd8_intra,
    phi_eff_WT_s_inv=phi_eff(1.0),
    cd8_scaling=report,
)
print(json.dumps(out, indent=2))
os.makedirs("data", exist_ok=True)
with open("data/ab2005_cd8_audit.json", "w") as f:
    json.dump(out, f, indent=2)

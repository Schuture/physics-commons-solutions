#!/usr/bin/env python3
"""
Package compact, self-contained Planck PR3 & PR4 low-ell temperature maps,
masks, and power spectra from ./.tmp/planck_cache into submission/PC-002772/data/
so that run_analysis.py is 100% offline-reproducible.
"""
import os, sys, shutil, json
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"
sys.path.insert(0, os.path.abspath("./.local/lib/python3.10/site-packages"))
import numpy as np
import healpy as hp

CACHE = "./.tmp/planck_cache"
OUT_DIR = "submission/PC-002772/data"
os.makedirs(OUT_DIR, exist_ok=True)

# Copy Planck official theory and low-l QML/Blackwell-Rao TT spectra
shutil.copy("./.tmp/planck_theory_cl.txt", os.path.join(OUT_DIR, "planck_theory_cl.txt"))
shutil.copy("./.tmp/planck_tt_full.txt", os.path.join(OUT_DIR, "planck_tt_full.txt"))

def truncate_alm(alm512, lmax_out):
    out = np.zeros(hp.Alm.getsize(lmax_out), dtype=np.complex128)
    for l in range(lmax_out + 1):
        for m in range(l + 1):
            out[hp.Alm.getidx(lmax_out, l, m)] = alm512[hp.Alm.getidx(512, l, m)]
    return out

MAP_NAMES = [
    "pr3_smica",
    "pr3_smica_nosz",
    "pr3_commander",
    "pr3_nilc",
    "pr3_sevem",
    "pr3_smica_hm1",
    "pr3_smica_hm2",
    "pr3_sevem_070",
    "pr4_sevem",
]

MASK_FILES = {
    "common": "common_mask_pr3_ns256.npy",
    "inpaint": "inpaint_mask_pr3_ns256.npy",
    "gal097": "mask_gal097_ns256.npy",
    "gal090": "mask_gal090_ns256.npy",
    "gal080": "mask_gal080_ns256.npy",
    "gal070": "mask_gal070_ns256.npy",
    "gal060": "mask_gal060_ns256.npy",
}

bundle = {}
available_maps = []
LMAX_SAVE = 96

for name in MAP_NAMES:
    p_alm = os.path.join(CACHE, f"{name}_alm512.npy")
    p_m256 = os.path.join(CACHE, f"{name}_ns256.npy")
    if not os.path.exists(p_alm):
        print(f"SKIP missing map: {name}")
        continue
    alm512 = np.load(p_alm)
    bundle[f"alm96_{name}"] = truncate_alm(alm512, LMAX_SAVE).astype(np.complex128)
    # Also save native-beam N_side=64 ud_graded map (exact pixel-space projection of N_side=2048)
    m256 = np.load(p_m256)
    bundle[f"map64_{name}"] = hp.ud_grade(m256, 64).astype(np.float32)
    available_maps.append(name)
    print(f"Packed map: {name}")

available_masks = []
for mname, fname in MASK_FILES.items():
    p = os.path.join(CACHE, fname)
    if not os.path.exists(p):
        print(f"SKIP missing mask: {mname}")
        continue
    m256 = np.load(p)
    bundle[f"mask64_{mname}"] = hp.ud_grade(m256, 64).astype(np.float32)
    bundle[f"mask32_{mname}"] = hp.ud_grade(m256, 32).astype(np.float32)
    bundle[f"mask16_{mname}"] = hp.ud_grade(m256, 16).astype(np.float32)
    available_masks.append(mname)
    print(f"Packed mask: {mname}")

meta = {
    "maps": available_maps,
    "masks": available_masks,
    "lmax_alm": LMAX_SAVE,
    "units": "uK_CMB",
    "provenance": {
        "PR3_maps": "https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/cmb/",
        "PR3_masks": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/masks/",
        "PR2_gal_masks": "https://irsa.ipac.caltech.edu/data/Planck/release_2/ancillary-data/masks/HFI_Mask_GalPlane-apo0_2048_R2.00.fits",
        "PR4_sevem": "https://pla.esac.esa.int/pla/aio/product-action?MAP.MAP_ID=COM_CMB_IQU-sevem_2048_R4.00.fits",
        "theory_and_QML_Cl": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/",
    },
}
np.savez_compressed(os.path.join(OUT_DIR, "planck_lowl_bundle.npz"), **bundle)
with open(os.path.join(OUT_DIR, "metadata.json"), "w") as f:
    json.dump(meta, f, indent=2)
sz = os.path.getsize(os.path.join(OUT_DIR, "planck_lowl_bundle.npz")) / 1e6
print(f"Wrote {OUT_DIR}/planck_lowl_bundle.npz ({sz:.2f} MB) with {len(available_maps)} maps and {len(available_masks)} masks.")

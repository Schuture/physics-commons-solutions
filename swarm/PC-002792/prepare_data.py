#!/usr/bin/env python3
"""
Package compact, self-contained Planck PR3 & PR4 multi-scale smoothed maps
(N_side = 16, 32, 64, 128; FWHM = 640', 320', 160', 80'), degraded/smoothed
common masks, and Planck theory/observed spectra into submission/PC-002792/data/
for 100% offline reproducibility.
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
OUT_DIR = "submission/PC-002792/data"
os.makedirs(OUT_DIR, exist_ok=True)

shutil.copy("./.tmp/planck_theory_cl.txt", os.path.join(OUT_DIR, "planck_theory_cl.txt"))
shutil.copy("./.tmp/planck_tt_full.txt", os.path.join(OUT_DIR, "planck_tt_full.txt"))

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
SCALES = [(16, 640), (32, 320), (64, 160), (128, 80)]

bundle = {}
available_maps = []

# Pack smoothed+degraded common masks (exact Pranav 2022 Table 2 recipe) AND ud_grade-then-smooth masks for ablation!
for nside, fwhm in SCALES:
    p_mk = os.path.join(CACHE, f"common_mask_pr3_sm{fwhm}_ns{nside}.npy")
    bundle[f"mask_common_sm{fwhm}_ns{nside}"] = np.load(p_mk).astype(np.float32)
    # Also degrade-first then smooth (alternative mask pipeline ablation)
    mk256 = np.load(os.path.join(CACHE, "common_mask_pr3_ns256.npy"))
    mk_deg = hp.ud_grade(mk256, nside)
    mk_deg_sm = hp.smoothing(mk_deg, fwhm=np.radians(fwhm / 60.0), lmax=min(3*nside - 1, 383))
    bundle[f"mask_common_degfirst_sm{fwhm}_ns{nside}"] = mk_deg_sm.astype(np.float32)
    # Also pure ud_grade mask (no smoothing)
    bundle[f"mask_common_ud_ns{nside}"] = mk_deg.astype(np.float32)

# Pack maps at all 4 scales (float32: 16->12KB, 32->48KB, 64->196KB, 128->786KB -> ~1 MB per map!)
for name in MAP_NAMES:
    if not os.path.exists(os.path.join(CACHE, f"{name}_sm320_ns32.npy")):
        print(f"SKIP missing map: {name}")
        continue
    for nside, fwhm in SCALES:
        m = np.load(os.path.join(CACHE, f"{name}_sm{fwhm}_ns{nside}.npy"))
        bundle[f"{name}_sm{fwhm}_ns{nside}"] = m.astype(np.float32)
    available_maps.append(name)
    print(f"Packed multi-scale map: {name}")

meta = {
    "maps": available_maps,
    "scales": [{"nside": ns, "fwhm_arcmin": fw} for ns, fw in SCALES],
    "units": "uK_CMB",
    "provenance": {
        "PR3_maps": "https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/cmb/",
        "PR3_common_mask": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/masks/COM_Mask_CMB-common-Mask-Int_2048_R3.00.fits",
        "PR4_sevem": "https://pla.esac.esa.int/pla/aio/product-action?MAP.MAP_ID=COM_CMB_IQU-sevem_2048_R4.00.fits",
        "theory_and_QML_Cl": "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/",
    },
}
out_npz = os.path.join(OUT_DIR, "planck_multiscale_bundle.npz")
np.savez_compressed(out_npz, **bundle)
with open(os.path.join(OUT_DIR, "metadata.json"), "w") as f:
    json.dump(meta, f, indent=2)
sz = os.path.getsize(out_npz) / 1e6
print(f"Wrote {out_npz} ({sz:.2f} MB) with {len(available_maps)} maps across 4 scales.")

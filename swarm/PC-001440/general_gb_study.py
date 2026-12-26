"""Seven bicrystal definitions and builders for the two raw Fe grains.

Grain 1 becomes the upper half after separation. Grain 2 is the lower half.
G0 through G6 label the small cells. B4 and B5 are the H-loaded large cells.
The selected rigid shifts are in data/search_inputs.json.
"""
from __future__ import annotations

from typing import Dict, Tuple
import numpy as np
from build_bicrystals import generate_bcc_oriented_slab
from validate_stgb import build_stgb_raw_grains


STUDY_GBS = [
    {
        "name": "Sigma5_310_STGB",
        "kind": "STGB",
        "angle_deg": 36.87,
        "surf_top": "(310)",
        "surf_bot": "(310)",
        "mirror": True,
        "g1": ((-1, 3, 0), (0, 0, 1), (3, 1, 0)),
        "g2": ((-1, 3, 0), (0, 0, 1), (3, 1, 0)),
        "small": (1, 2, 1, 1, 2, 1),
        "large": (3, 8, 2, 3, 8, 2),
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma3_112_STGB",
        "kind": "STGB",
        "angle_deg": 70.53,
        "surf_top": "(112)",
        "surf_bot": "(112)",
        "mirror": True,
        "g1": ((1, -1, 0), (1, 1, -1), (1, 1, 2)),
        "g2": ((1, -1, 0), (1, 1, -1), (1, 1, 2)),
        "small": (2, 1, 2, 2, 1, 2),
        "large": (6, 4, 3, 6, 4, 3),
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.25, 0.5), (0.0, 0.25)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma5_210_STGB",
        "kind": "STGB",
        "angle_deg": 53.13,
        "surf_top": "(210)",
        "surf_bot": "(210)",
        "mirror": True,
        "g1": ((-1, 2, 0), (0, 0, 1), (2, 1, 0)),
        "g2": ((-1, 2, 0), (0, 0, 1), (2, 1, 0)),
        "small": (1, 2, 2, 1, 2, 2),
        "large": (4, 6, 3, 4, 6, 3),
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma5_001_Twist",
        "kind": "Twist",
        "angle_deg": 36.87,
        "surf_top": "(100)",
        "surf_bot": "(100)",
        "mirror": False,
        "g1": ((2, 1, 0), (-1, 2, 0), (0, 0, 1)),
        "g2": ((2, -1, 0), (1, 2, 0), (0, 0, 1)),
        "small": (1, 1, 5, 1, 1, 5),
        "large": (4, 4, 6, 4, 4, 6),
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.25, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma5_Asym_100_430",
        "kind": "AsymTilt",
        "angle_deg": 36.87,
        "surf_top": "(100)",
        "surf_bot": "(430)",
        "mirror": False,
        "g1": ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
        "g2": ((-3, 4, 0), (0, 0, 1), (4, 3, 0)),
        "small": (5, 2, 5, 1, 2, 1),
        "large": (10, 6, 6, 2, 6, 1),
        "shift_grid": ((0.0, 0.2, 0.4), (0.0, 0.5), (0.2, 0.6)),
        "merge_d_h": 1.0,
    },
    {
        "name": "Sigma17_410_STGB",
        "kind": "HighSigma_STGB",
        "angle_deg": 28.07,
        "surf_top": "(410)",
        "surf_bot": "(410)",
        "mirror": True,
        "g1": ((-1, 4, 0), (0, 0, 1), (4, 1, 0)),
        "g2": ((-1, 4, 0), (0, 0, 1), (4, 1, 0)),
        "small": (1, 2, 1, 1, 2, 1),
        "large": (2, 6, 2, 2, 6, 2),
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma29_Asym_100_21_20_0",
        "kind": "HighSigma_AsymTilt",
        "angle_deg": 43.60,
        "surf_top": "(100)",
        "surf_bot": "(21,20,0)",
        "mirror": False,
        "g1": ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
        "g2": ((-20, 21, 0), (0, 0, 1), (21, 20, 0)),
        "small": (29, 1, 6, 1, 1, 1),
        "large": (29, 3, 6, 1, 3, 1),
        "shift_grid": ((0.0, 0.5), (0.0, 0.5), (0.3, 0.7)),
        "merge_d_h": 1.0,
        "trimmed_slab_hz": 15.0,
    },
]
def _shift_half_plane(pos: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Shift z by half an interplanar spacing so no atomic plane sits on z=0 / z=Lz."""
    p = pos.copy()
    zs = np.sort(np.unique(np.round(p[:, 2], 5)))
    d_hkl = float(np.median(np.diff(np.append(zs, box[2] + zs[0]))))
    p[:, 2] = np.mod(p[:, 2] + 0.5 * d_hkl, box[2])
    p[:, 2] = np.where(p[:, 2] >= box[2] - 1e-12, 0.0, p[:, 2])
    return p


def build_raw_pair(spec: Dict, a0: float, rep_key: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, bool]:
    """Return (pos1, box1, pos2, box2, is_trimmed_slab)."""
    nx1, ny1, nz1, nx2, ny2, nz2 = spec[rep_key]
    if spec["mirror"]:
        p1, b1, _ = build_stgb_raw_grains(*spec["g1"], a0, nx1, ny1, nz1)
        return p1, b1, p1, b1, False
    p1, b1 = generate_bcc_oriented_slab(*spec["g1"], a0, nx1, ny1, nz1)
    p2, b2 = generate_bcc_oriented_slab(*spec["g2"], a0, nx2, ny2, nz2)
    p1 = _shift_half_plane(p1, b1)
    p2 = _shift_half_plane(p2, b2)
    if "trimmed_slab_hz" in spec:
        hz = spec["trimmed_slab_hz"]
        p1 = p1[p1[:, 2] < hz].copy()
        p2 = p2[p2[:, 2] < hz].copy()
        # Flip p2 so its bottom face is near z=0 and interface face is near z=hz
        p2[:, 2] = hz - p2[:, 2]
        b1 = np.array([b1[0], b1[1], hz])
        b2 = np.array([b2[0], b2[1], hz])
        return p1, b1, p2, b2, True
    return p1, b1, p2, b2, False

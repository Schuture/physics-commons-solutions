"""Reproducible verification of published Symphony-vs-Galacticus curves and 2D Abel projection.

Verifies two primary-paper comparisons directly from vector-extracted PDF curves:
  1. Nadler et al. (2023, arXiv:2209.02675) Group suite at z = 0 (host-by-host matched,
     Yang et al. 2020 Caterpillar-calibrated Galacticus):
       - Fig. 18 (mean cumulative SHMF) & Fig. 10 left: Symphony/Galacticus = 0.803 (1.25x)
         at M_sub/M_host = 2.7e-4.
       - Fig. 19 (mean normalized 3D cumulative radial profile F(x) = N_tilde(< r/R_vir) for
         x in [0.1, 1.0]) & Fig. 10 right: exact, zero-extrapolation 2D Abel projection
             F_2D(< x_p) = (1 - sqrt(1 - x_p^2)) + int_0^{arccos(x_p)} F(x_p / cos(theta)) cos(theta) dtheta
         shows that inner-halo radial depletion ALREADY gives a normalized 2D projection ratio
         of 0.740 (1.35x) inside R_proj < 0.1172 R_vir (matching 50 kpc / R_vir at 10^13 Msun, z=0.5),
         yielding a total 2D projected ratio of 0.803 * 0.740 = 0.594 (1.68x; 1.64-1.73x across
         x_p in [0.10, 0.25]) under Yang et al. (2020) with matched hosts at z = 0.
  2. Gannon et al. (2025, arXiv:2501.17362) Group comparison at z = 0.5 (unmatched hosts,
     Du et al. 2024 idealized-calibrated Galacticus):
       - Fig. 5 ratio panels: <R_vir Symphony/Galacticus = 0.599-0.628 (1.59-1.67x) vs
         <50 kpc projected = 0.444-0.518 (1.93-2.25x), so the inner-to-virial projection factor
         at m/M_h = 1.84e-4 is 0.444 / 0.599 = 0.741 (1.35x) — matching Nadler+2023's 0.740 (1.35x).
       - Fig. 1 3D radial density n_sub(r/r_v) (9 < log10(m_b/Msun) < 10): Symphony/Galacticus
         rises smoothly from 0.384-0.555 (1.80-2.60x) at r/r_v = 0.11-0.28 to 0.866 (1.15x) at r/r_v = 0.943.

Optional PDF re-extraction check (requires PyMuPDF / pymupdf):
  python3 verify_published_curves.py --reextract-pdfs 2209.02675.pdf 2501.17362.pdf

Offline run (NumPy only):
  python3 verify_published_curves.py
"""

from __future__ import annotations

import argparse
import json
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# Vector-extracted from Nadler et al. (2023, arXiv:2209.02675) Fig. 19 (page 37, Group panel)
# Normalized 3D cumulative radial profile F(x) = N_tilde_sub(< r/R_vir,host) for M_sub/M_host > 2.7e-4
NADLER23_FIG19_X = np.array([
    0.095494, 0.099995, 0.104708, 0.109643, 0.114810, 0.120221, 0.125888, 0.131821,
    0.138033, 0.144539, 0.151351, 0.158484, 0.165954, 0.173775, 0.181965, 0.190542,
    0.199522, 0.208925, 0.218772, 0.229083, 0.239880, 0.251185, 0.263024, 0.275420,
    0.288401, 0.301993, 0.316227, 0.331131, 0.346737, 0.363079, 0.380191, 0.398109,
    0.416872, 0.436520, 0.457093, 0.478636, 0.501194, 0.524816, 0.549551, 0.575451,
    0.602573, 0.630972, 0.660710, 0.691850, 0.724457, 0.758601, 0.794354, 0.831792,
    0.870995, 0.912045, 0.955030, 1.000041,
], dtype=float)

NADLER23_FIG19_F_SYM = np.array([
    0.009515, 0.010620, 0.011257, 0.012269, 0.013528, 0.014827, 0.015227, 0.015681,
    0.018162, 0.019606, 0.021651, 0.023247, 0.023691, 0.027815, 0.031428, 0.034174,
    0.037168, 0.042607, 0.046363, 0.051111, 0.059088, 0.063177, 0.069115, 0.077121,
    0.085357, 0.094418, 0.105777, 0.122765, 0.139379, 0.153969, 0.168171, 0.183489,
    0.203010, 0.223414, 0.248474, 0.271865, 0.302112, 0.330933, 0.366617, 0.409550,
    0.443815, 0.481352, 0.521531, 0.569758, 0.610993, 0.649410, 0.703419, 0.764698,
    0.822159, 0.871198, 0.939147, 1.000009,
], dtype=float)

NADLER23_FIG19_F_GAL = np.array([
    0.010308, 0.011613, 0.012959, 0.014324, 0.016123, 0.018179, 0.021146, 0.023523,
    0.025985, 0.029551, 0.033011, 0.037133, 0.040843, 0.045412, 0.051450, 0.056627,
    0.063066, 0.070508, 0.078766, 0.087209, 0.096583, 0.107393, 0.119094, 0.131195,
    0.143306, 0.157653, 0.172601, 0.189982, 0.207347, 0.227020, 0.248149, 0.270131,
    0.294143, 0.319433, 0.346628, 0.373155, 0.402589, 0.435729, 0.466820, 0.501439,
    0.538249, 0.575470, 0.615417, 0.654702, 0.693509, 0.736246, 0.779441, 0.822658,
    0.865731, 0.908558, 0.953788, 1.000009,
], dtype=float)

NADLER23_FIG19_ALL_SUITES = {
    "LMC": {
        "F_sym": np.array([0.010274, 0.0109, 0.0109, 0.0109, 0.011925, 0.011925, 0.014811, 0.017384, 0.019382, 0.023135, 0.024306, 0.027823, 0.029196, 0.030899, 0.03428, 0.037658, 0.041064, 0.045128, 0.052945, 0.063702, 0.072564, 0.086815, 0.094348, 0.104807, 0.117367, 0.125885, 0.140745, 0.157022, 0.173958, 0.19546, 0.211731, 0.233995, 0.251285, 0.274793, 0.29803, 0.327607, 0.360907, 0.389983, 0.425548, 0.458878, 0.494955, 0.530144, 0.561284, 0.601403, 0.648304, 0.694656, 0.739676, 0.793125, 0.84512, 0.904212, 0.948664, 1.000009], dtype=float),
        "F_gal": np.array([0.010829, 0.012452, 0.014415, 0.01581, 0.018406, 0.020906, 0.023077, 0.026474, 0.029948, 0.03426, 0.038162, 0.042641, 0.047439, 0.052277, 0.058316, 0.063972, 0.072545, 0.080967, 0.090533, 0.100199, 0.110744, 0.122797, 0.135322, 0.149761, 0.164483, 0.17917, 0.196837, 0.215153, 0.233039, 0.254094, 0.275683, 0.297309, 0.320732, 0.345012, 0.37338, 0.404281, 0.435883, 0.467861, 0.500048, 0.533914, 0.566507, 0.602597, 0.640568, 0.678641, 0.716317, 0.755949, 0.795421, 0.838485, 0.877802, 0.91668, 0.958732, 1.000009], dtype=float),
    },
    "Milky Way": {
        "F_sym": np.array([0.00954, 0.00954, 0.010793, 0.010793, 0.010793, 0.010793, 0.010793, 0.010793, 0.011309, 0.013885, 0.018234, 0.021816, 0.025622, 0.029824, 0.03422, 0.035748, 0.040712, 0.045854, 0.056355, 0.062303, 0.070285, 0.081498, 0.087725, 0.099625, 0.111468, 0.126976, 0.141472, 0.156002, 0.172273, 0.196074, 0.210514, 0.224277, 0.245473, 0.270374, 0.29157, 0.321448, 0.353235, 0.382152, 0.414196, 0.443271, 0.477312, 0.51931, 0.54606, 0.587299, 0.639837, 0.692306, 0.752615, 0.797779, 0.847689, 0.892217, 0.944723, 1.000009], dtype=float),
        "F_gal": np.array([0.01, 0.011544, 0.013495, 0.015709, 0.017397, 0.019884, 0.02226, 0.02569, 0.028471, 0.031506, 0.035442, 0.041597, 0.046224, 0.051449, 0.057383, 0.062694, 0.069641, 0.077302, 0.087057, 0.096561, 0.107291, 0.118324, 0.129707, 0.142905, 0.158406, 0.175893, 0.1919, 0.207167, 0.224368, 0.244926, 0.267122, 0.291392, 0.314988, 0.341446, 0.368042, 0.397229, 0.426325, 0.45853, 0.489092, 0.523091, 0.558578, 0.596023, 0.634711, 0.670398, 0.708315, 0.746698, 0.784875, 0.826867, 0.870458, 0.913433, 0.957072, 1.000009], dtype=float),
    },
    "Group": {"F_sym": NADLER23_FIG19_F_SYM, "F_gal": NADLER23_FIG19_F_GAL},
    "L-Cluster": {
        "F_sym": np.array([0.009268, 0.009268, 0.010554, 0.011086, 0.012494, 0.01294, 0.013887, 0.014867, 0.015348, 0.019182, 0.022487, 0.024986, 0.030124, 0.033463, 0.035514, 0.039585, 0.045281, 0.051336, 0.056433, 0.063577, 0.069027, 0.077622, 0.084486, 0.092681, 0.104886, 0.116378, 0.13362, 0.147759, 0.159145, 0.177491, 0.192706, 0.210416, 0.232106, 0.258131, 0.276774, 0.301179, 0.325611, 0.360533, 0.389159, 0.423928, 0.458354, 0.487253, 0.530281, 0.575828, 0.624226, 0.670925, 0.713061, 0.766624, 0.826288, 0.883489, 0.934343, 1.000009], dtype=float),
        "F_gal": np.array([0.010603, 0.011889, 0.013611, 0.015473, 0.017362, 0.01936, 0.021734, 0.024245, 0.027368, 0.02988, 0.033354, 0.036304, 0.040713, 0.044743, 0.048964, 0.054047, 0.060506, 0.067536, 0.074157, 0.081139, 0.089607, 0.097903, 0.108206, 0.120044, 0.131749, 0.144231, 0.160053, 0.17572, 0.192136, 0.20954, 0.22973, 0.248781, 0.270565, 0.294239, 0.321346, 0.347927, 0.375672, 0.406985, 0.440985, 0.47768, 0.512948, 0.552642, 0.592424, 0.63493, 0.676271, 0.719355, 0.762557, 0.808118, 0.855416, 0.902942, 0.949054, 1.000009], dtype=float),
    },
    "Cluster": {
        "F_sym": np.array([0.006547, 0.00696, 0.00751, 0.008184, 0.009101, 0.010119, 0.012045, 0.01311, 0.013771, 0.015386, 0.016303, 0.018166, 0.019288, 0.021449, 0.024629, 0.027558, 0.030968, 0.036464, 0.041765, 0.046286, 0.051539, 0.058587, 0.067707, 0.076029, 0.084612, 0.09508, 0.106657, 0.122294, 0.133914, 0.149026, 0.166184, 0.188035, 0.208202, 0.230151, 0.252409, 0.277274, 0.303308, 0.335821, 0.368514, 0.404301, 0.443838, 0.489916, 0.533611, 0.57572, 0.620086, 0.677833, 0.730196, 0.790288, 0.840805, 0.897024, 0.946289, 1.000008], dtype=float),
        "F_gal": np.array([0.009966, 0.01102, 0.01246, 0.01388, 0.015448, 0.017192, 0.01914, 0.021527, 0.024106, 0.026816, 0.030271, 0.033855, 0.038328, 0.042417, 0.047416, 0.053154, 0.058624, 0.065323, 0.072263, 0.079902, 0.088455, 0.097872, 0.107474, 0.118578, 0.129991, 0.14284, 0.157653, 0.173725, 0.190303, 0.209088, 0.228342, 0.249912, 0.272973, 0.296741, 0.320971, 0.348562, 0.379161, 0.412116, 0.446105, 0.481706, 0.518315, 0.556992, 0.596147, 0.637848, 0.677329, 0.719803, 0.76303, 0.809019, 0.854411, 0.902717, 0.951129, 1.000008], dtype=float),
    },
}

# Nadler et al. (2023) Fig. 19 Group 2.5th-97.5th percentile envelopes (y=1e-2 axis clip conservatively zeroed)
NADLER23_FIG19_GROUP_BANDS = {
    "sym_p2p5": np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.01581, 0.02582, 0.02975, 0.03095, 0.03194, 0.04726, 0.05179, 0.06198, 0.0804, 0.08783, 0.09453, 0.11015, 0.125, 0.13813, 0.15103, 0.17364, 0.196, 0.23007, 0.25, 0.30475, 0.33333, 0.38, 0.40548, 0.44909, 0.5, 0.53616, 0.58462, 0.64267, 0.69823, 0.76866, 0.82527, 0.90325, 1.00001], dtype=float),
    "sym_p97p5": np.array([0.02586, 0.02654, 0.02654, 0.02779, 0.0303, 0.03061, 0.03061, 0.03061, 0.0326, 0.0387, 0.04651, 0.04651, 0.04651, 0.05558, 0.06121, 0.06483, 0.07206, 0.07757, 0.07825, 0.07825, 0.09472, 0.1004, 0.11111, 0.11765, 0.125, 0.1391, 0.14637, 0.16435, 0.19483, 0.21659, 0.22838, 0.25519, 0.2824, 0.30074, 0.32871, 0.34303, 0.38313, 0.4218, 0.44789, 0.49971, 0.53603, 0.5615, 0.5948, 0.63311, 0.68164, 0.72806, 0.77187, 0.81606, 0.8828, 0.90818, 0.97291, 1.00001], dtype=float),
    "gal_p2p5": np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.01825, 0.02, 0.02185, 0.02381, 0.025, 0.03508, 0.04277, 0.04762, 0.0558, 0.06556, 0.07317, 0.08376, 0.09524, 0.10049, 0.12139, 0.13636, 0.15217, 0.17073, 0.19512, 0.21313, 0.23835, 0.2683, 0.28948, 0.31718, 0.35325, 0.38097, 0.41439, 0.45182, 0.50002, 0.53595, 0.57916, 0.61581, 0.6667, 0.70779, 0.76091, 0.8068, 0.85721, 0.9246, 1.00001], dtype=float),
    "gal_p97p5": np.array([0.02381, 0.02485, 0.025, 0.02857, 0.03333, 0.03773, 0.04, 0.04545, 0.05064, 0.05531, 0.05971, 0.06666, 0.07143, 0.08107, 0.08695, 0.09292, 0.1, 0.10899, 0.11764, 0.13043, 0.14285, 0.15384, 0.17251, 0.19027, 0.20399, 0.21951, 0.24305, 0.25926, 0.27969, 0.30587, 0.3198, 0.34133, 0.36817, 0.40001, 0.43397, 0.46409, 0.49001, 0.52505, 0.55557, 0.59373, 0.62111, 0.65949, 0.70273, 0.73574, 0.76927, 0.81498, 0.85369, 0.88706, 0.92099, 0.95655, 0.98271, 1.00001], dtype=float),
}

# Nadler et al. (2023) Fig. 18 (page 36, Group panel) mean cumulative SHMF (matches Fig. 10 left)
NADLER23_FIG18_GROUP = [
    # (M_sub/M_host, N_sym_mean, N_gal_mean)
    (1.10e-4, 88.627, 110.390),
    (1.84e-4, 54.709, 68.259),
    (2.70e-4, 38.305, 47.726),
    (5.00e-4, 21.921, 27.117),
    (1.00e-3, 11.837, 14.257),
    (2.00e-3, 6.263, 7.406),
    (5.00e-3, 2.669, 3.029),
    (1.00e-2, 1.388, 1.420),
]

# Nadler et al. (2023) Fig. 10 (page 18, z=0, matched hosts, Yang+2020) all 5 suites at M_sub/M_host=2.7e-4
NADLER23_FIG10_FIVE_SUITES = [
    # (suite, vir_sym_over_gal_2p7e4, norm_rad_0p20, norm_rad_0p30)
    ("LMC", 0.874, 0.566, 0.704),
    ("Milky Way", 0.789, 0.585, 0.719),
    ("Group", 0.803, 0.590, 0.598),
    ("L-Cluster", 0.879, 0.749, 0.805),
    ("Cluster", 0.813, 0.530, 0.664),
]

# Vector-extracted from Gannon et al. (2025, arXiv:2501.17362) Fig. 1 (page 5, 9 < log10(m_b/Msun) < 10, z=0.5)
GANNON25_FIG1_R = np.array([
    0.10644, 0.12016, 0.13564, 0.15311, 0.17284, 0.19511, 0.22024, 0.24862, 0.28065,
    0.31681, 0.35763, 0.40371, 0.45572, 0.51443, 0.58071, 0.65553, 0.73999, 0.83533, 0.94295,
], dtype=float)

GANNON25_FIG1_N_GAL = np.array([
    4.98896e-6, 4.45921e-6, 4.04348e-6, 3.76882e-6, 3.40897e-6, 3.38123e-6, 2.88225e-6,
    2.68946e-6, 2.26864e-6, 1.86154e-6, 1.61847e-6, 1.33756e-6, 1.09529e-6, 8.55310e-7,
    6.77800e-7, 5.22402e-7, 3.94982e-7, 2.72470e-7, 1.92448e-7,
], dtype=float)

GANNON25_FIG1_N_SYM = np.array([
    2.11349e-6, 2.47308e-6, 1.57330e-6, 1.65992e-6, 1.43844e-6, 1.43886e-6, 1.32242e-6,
    1.03329e-6, 1.09089e-6, 9.81572e-7, 8.04706e-7, 7.12335e-7, 5.82187e-7, 4.84682e-7,
    3.82801e-7, 3.04449e-7, 2.52032e-7, 2.00023e-7, 1.66656e-7,
], dtype=float)

# Gannon et al. (2025) Fig. 5 (page 10) Symphony/Galacticus ratio panels (4 lowest resolved bins)
GANNON25_FIG5_RATIOS = [
    # (m/Mh, sym_over_gal_vir, sym_over_gal_50kpc)
    (1.84e-4, 0.599, 0.444),
    (5.12e-4, 0.606, 0.481),
    (1.42e-3, 0.621, 0.518),
    (3.96e-3, 0.628, 0.334),
]


def abel_2d_projected_fraction(xp: float, x_arr: np.ndarray, f_arr: np.ndarray, n_grid: int = 4000) -> float:
    """Exact 2D projected fraction inside R_proj <= xp * R_vir from 3D cumulative F(x) = N(<x)/N(<1).

    Uses integration by parts on F_2D(<xp) = F(xp) + int_{xp}^1 [1 - sqrt(1 - (xp/x)^2)] dF(x),
    yielding the exact, differentiation-free identity (dependent ONLY on x in [xp, 1]):
        F_2D(<xp) = (1 - sqrt(1 - xp^2)) * F(1) + int_0^{arccos(xp)} F(xp / cos(theta)) cos(theta) dtheta.
    """
    th = np.linspace(0.0, float(np.arccos(xp)), n_grid)
    x_eval = np.minimum(xp / np.cos(th), float(x_arr[-1]))
    f_eval = np.interp(np.log10(x_eval), np.log10(x_arr), f_arr)
    f_one = float(np.interp(0.0, np.log10(x_arr), f_arr))
    return float((1.0 - np.sqrt(1.0 - xp * xp)) * f_one + np.trapezoid(f_eval * np.cos(th), th))


def verify_abel_identities() -> dict:
    """Verify abel_2d_projected_fraction against analytic profiles and 3D->2D Monte Carlo."""
    xs = np.geomspace(0.05, 1.0, 4000)
    xp = 0.1172

    # 1. Uniform sphere: F(x) = x^3 -> exact F_2D(<xp) = 1 - (1 - xp^2)^(3/2)
    exact_unif = float(1.0 - (1.0 - xp * xp) ** 1.5)
    num_unif = abel_2d_projected_fraction(xp, xs, xs ** 3)
    err_unif = abs(num_unif - exact_unif)

    # 2. Cuspy isothermal-like profile: F(x) = x^2 (n(r) ~ r^-1)
    #    exact F_2D(<xp) = 1 - sqrt(1 - xp^2) + xp^2 * ln((1 + sqrt(1 - xp^2)) / xp)
    s = float(np.sqrt(1.0 - xp * xp))
    exact_x2 = float(1.0 - s + (xp * xp) * np.log((1.0 + s) / xp))
    num_x2 = abel_2d_projected_fraction(xp, xs, xs ** 2)
    err_x2 = abs(num_x2 - exact_x2)

    # 3. Direct 3D->2D Monte Carlo check on Nadler+23 Fig. 19 profiles (N=400,000 isotropic draws)
    rng = np.random.default_rng(7012)
    u_r = rng.random(400000)
    sin_th = np.sqrt(1.0 - rng.uniform(-1.0, 1.0, 400000) ** 2)
    x_s_ext = np.concatenate([[0.0], NADLER23_FIG19_X])
    f_s_ext = np.concatenate([[0.0], np.clip(NADLER23_FIG19_F_SYM, 0.0, 1.0)])
    f_g_ext = np.concatenate([[0.0], np.clip(NADLER23_FIG19_F_GAL, 0.0, 1.0)])
    r_sym_mc = np.interp(u_r, f_s_ext, x_s_ext)
    r_gal_mc = np.interp(u_r, f_g_ext, x_s_ext)
    mc_sym = float(np.mean(r_sym_mc * sin_th <= xp))
    mc_gal = float(np.mean(r_gal_mc * sin_th <= xp))
    ab_sym = abel_2d_projected_fraction(xp, NADLER23_FIG19_X, NADLER23_FIG19_F_SYM)
    ab_gal = abel_2d_projected_fraction(xp, NADLER23_FIG19_X, NADLER23_FIG19_F_GAL)

    assert err_unif < 1e-6, f"Uniform sphere Abel err too large: {err_unif}"
    assert err_x2 < 1e-6, f"x^2 profile Abel err too large: {err_x2}"
    assert abs(mc_sym - ab_sym) < 2e-3 and abs(mc_gal - ab_gal) < 2e-3, "MC vs Abel mismatch"
    return {
        "uniform_sphere_abs_err": err_unif,
        "cuspy_x2_abs_err": err_x2,
        "mc_400k_sym_at_0p1172": round(mc_sym, 5),
        "abel_sym_at_0p1172": round(ab_sym, 5),
        "mc_400k_gal_at_0p1172": round(mc_gal, 5),
        "abel_gal_at_0p1172": round(ab_gal, 5),
    }


def optional_reextract_pdfs(nadler_pdf: str, gannon_pdf: str) -> dict:
    """Directly re-extract curves from the arXiv PDFs via PyMuPDF and verify exact agreement."""
    import pymupdf

    def _pts(d):
        pts = []
        for it in d["items"]:
            if it[0] == "l":
                if not pts:
                    pts.append((it[1].x, it[1].y))
                pts.append((it[2].x, it[2].y))
        return pts

    d_nad = pymupdf.open(nadler_pdf)
    dr19 = d_nad[36].get_drawings()
    fig19_panels = [
        ("LMC", (85.846, 75.712, 297.954, 188.954), 32, 33),
        ("Milky Way", (343.149, 75.712, 555.258, 188.954), 74, 75),
        ("Group", (85.845, 230.066, 297.954, 343.308), 116, 117),
        ("L-Cluster", (343.149, 230.066, 555.258, 343.308), 158, 159),
        ("Cluster", (85.845, 384.420, 297.954, 497.662), 200, 201),
    ]
    max_nad19_diff = 0.0
    for sname, (x0_p, yt_p, x1_p, yb_p), isym, igal in fig19_panels:
        def _ex19(idx):
            pts = _pts(dr19[idx])
            xs = np.array([10.0 ** (-1.0 + (px - x0_p) / (x1_p - x0_p)) for px, py in pts])
            fs = np.array([10.0 ** (0.0 - 2.0 * (py - yt_p) / (yb_p - yt_p)) for px, py in pts])
            m = (xs >= 0.095) & (xs <= 1.005)
            o = np.argsort(xs[m])
            return xs[m][o], fs[m][o]
        _, fs19 = _ex19(isym)
        _, fg19 = _ex19(igal)
        ref = NADLER23_FIG19_ALL_SUITES[sname]
        max_nad19_diff = max(
            max_nad19_diff,
            float(np.max(np.abs(fs19 - ref["F_sym"]))),
            float(np.max(np.abs(fg19 - ref["F_gal"]))),
        )

    d_gan = pymupdf.open(gannon_pdf)
    dr1 = d_gan[4].get_drawings()
    x0_1, x1_1, ym4_1, ym7_1 = 121.32, 545.51, 83.78, 339.12
    def _ex1(idx):
        pts = _pts(dr1[idx])
        return np.array([10.0 ** (-4.0 - 3.0 * (py - ym4_1) / (ym7_1 - ym4_1)) for px, py in pts])
    ng1 = _ex1(45)
    ns1 = _ex1(47)
    max_gan1_rel = float(max(np.max(np.abs(ng1 - GANNON25_FIG1_N_GAL) / GANNON25_FIG1_N_GAL),
                             np.max(np.abs(ns1 - GANNON25_FIG1_N_SYM) / GANNON25_FIG1_N_SYM)))

    # Verify Gannon Fig 5 blue ratio curves (page 10)
    dr5 = d_gan[9].get_drawings()
    pts_ll = _pts(dr5[296])
    pts_lr = _pts(dr5[365])
    y0_5, y1_5 = 221.43, 359.82
    rat_ll = [2.0 * (y1_5 - py) / (y1_5 - y0_5) for _, py in pts_ll[:4]]
    rat_lr = [2.0 * (y1_5 - py) / (y1_5 - y0_5) for _, py in pts_lr[:4]]
    max_gan5_diff = float(max(
        max(abs(a - b[1]) for a, b in zip(rat_ll, GANNON25_FIG5_RATIOS)),
        max(abs(a - b[2]) for a, b in zip(rat_lr, GANNON25_FIG5_RATIOS)),
    ))

    # Also verify Nadler Fig 10 all 5 suites (page 18)
    dr10 = d_nad[17].get_drawings()
    lmaj10 = [109.244, 171.821, 234.399, 296.976]
    slope10 = (lmaj10[-1] - lmaj10[0]) / 3.0
    x0_10r, x1_10r, y0_10, y1_10 = 339.529, 552.292, 77.709, 223.942
    max_nad10_diff = 0.0
    for (sname, v_ref, r20_ref, r30_ref), (il, ir) in zip(
        NADLER23_FIG10_FIVE_SUITES, [(47, 77), (48, 78), (49, 79), (50, 80), (51, 81)]
    ):
        pl = _pts(dr10[il])
        ml = np.array([10.0 ** (-4.0 + (px - lmaj10[0]) / slope10) for px, py in pl])
        rl = np.array([2.0 * (y1_10 - py) / (y1_10 - y0_10) for px, py in pl])
        ol = np.argsort(ml)
        v_ex = float(np.interp(np.log10(2.7e-4), np.log10(ml[ol]), rl[ol]))
        pr = _pts(dr10[ir])
        rr = np.array([10.0 ** (-1.0 + (px - x0_10r) / (x1_10r - x0_10r)) for px, py in pr])
        yr = np.array([2.0 * (y1_10 - py) / (y1_10 - y0_10) for px, py in pr])
        m = (rr >= 0.095) & (rr <= 1.005)
        or_ = np.argsort(rr[m])
        r20_ex = float(np.interp(np.log10(0.20), np.log10(rr[m][or_]), yr[m][or_]))
        r30_ex = float(np.interp(np.log10(0.30), np.log10(rr[m][or_]), yr[m][or_]))
        max_nad10_diff = max(max_nad10_diff, abs(v_ex - v_ref), abs(r20_ex - r20_ref), abs(r30_ex - r30_ref))

    assert max_nad19_diff < 1e-5, f"Nadler Fig 19 mismatch: {max_nad19_diff}"
    assert max_nad10_diff < 1e-3, f"Nadler Fig 10 5-suite mismatch: {max_nad10_diff}"
    assert max_gan1_rel < 1e-4, f"Gannon Fig 1 mismatch: {max_gan1_rel}"
    assert max_gan5_diff < 1e-3, f"Gannon Fig 5 mismatch: {max_gan5_diff}"
    return {
        "nadler23_fig19_max_abs_diff": max_nad19_diff,
        "nadler23_fig10_5suite_max_abs_diff": max_nad10_diff,
        "gannon25_fig1_max_rel_diff": max_gan1_rel,
        "gannon25_fig5_max_abs_diff": max_gan5_diff,
    }


def project_gannon_fig1_3d_to_2d() -> dict:
    """Internal 3D->2D Abel consistency check of Gannon+2025 Fig. 1 against Fig. 5 & Tables 2-3."""
    r_n = GANNON25_FIG1_R
    ng, ns = GANNON25_FIG1_N_GAL, GANNON25_FIG1_N_SYM
    m_lo, m_hi, m_piv, alpha_b = 1e9, 1e10, 1e8, -0.94
    j_bin = ((m_hi / m_piv) ** alpha_b - (m_lo / m_piv) ** alpha_b) / alpha_b

    def _proj(n_arr: np.ndarray, rv_kpc: float, core_mode: str) -> dict:
        xg = np.geomspace(1e-4, 1.0, 4000)
        s_in, c_in = np.polyfit(np.log(r_n[:5]), np.log(n_arr[:5]), 1)
        s_out, c_out = np.polyfit(np.log(r_n[-3:]), np.log(n_arr[-3:]), 1)
        ngrid = np.where(
            xg < r_n[0],
            0.0 if core_mode == "zero" else (n_arr[0] if core_mode == "flat" else np.exp(c_in + s_in * np.log(xg))),
            np.where(xg <= r_n[-1], np.exp(np.interp(np.log(xg), np.log(r_n), np.log(n_arr))), np.exp(c_out + s_out * np.log(xg))),
        )
        rk = xg * rv_kpc
        w50 = np.where(rk <= 50.0, 1.0, 1.0 - np.sqrt(np.maximum(1.0 - (50.0 / rk) ** 2, 0.0)))
        n_vir = float(np.trapezoid(4.0 * np.pi * (rk ** 2) * ngrid, rk))
        n_50 = float(np.trapezoid(4.0 * np.pi * (rk ** 2) * ngrid * w50, rk))
        fs50 = (n_50 / (np.pi * 50.0 ** 2)) / j_bin * 1e3
        return {"N_vir": round(n_vir, 1), "N_50": round(n_50, 2), "fs_Sigma_50_e3": round(fs50, 2)}

    rv_p18, rv_chin = 426.68, 382.13
    rows = []
    for cm in ("zero", "flat", "powerlaw"):
        g = _proj(ng, rv_p18, cm)
        s_same = _proj(ns, rv_p18, cm)
        s_ch = _proj(ns, rv_chin, cm)
        rows.append({
            "inner_core_lt0p106rv": cm,
            "gal_Rv426p7": g,
            "sym_matched_Rv426p7": {
                **s_same,
                "sym_over_gal_vir": round(s_same["N_vir"] / g["N_vir"], 3),
                "sym_over_gal_50kpc": round(s_same["N_50"] / g["N_50"], 3),
                "p50_over_vir_ratio": round((s_same["N_50"] / g["N_50"]) / (s_same["N_vir"] / g["N_vir"]), 3),
            },
            "sym_actual_z0p5_Rv382p1": {
                **s_ch,
                "sym_over_gal_vir": round(s_ch["N_vir"] / g["N_vir"], 3),
                "sym_over_gal_50kpc": round(s_ch["N_50"] / g["N_50"], 3),
            },
        })
    return {
        "Rvir_P18_13p0_kpc": rv_p18,
        "Rvir_Chin_12p86_kpc": rv_chin,
        "note": (
            "Integrating Gannon+2025 Fig. 1 3D n_sub(r/r_v) at matched R_vir=426.7 kpc reproduces "
            "Fig. 5 (<R_vir Sym/Gal=0.600-0.602; <50 kpc=0.481-0.498) and Tables 2-3 (10.0-13.0 vs "
            "4.9-6.5 x10^-3 kpc^-2); integrating Symphony over its actual smaller z=0.5 virial radius "
            "(R_vir=382.1 kpc at 10^12.86 Msun) lowers fixed-mass <R_vir Sym/Gal to 0.431-0.433 "
            "(~40% / 2.3x), quantitatively explaining the Sec. IV A text vs Fig. 5 ratio-panel contrast."
        ),
        "core_models": rows,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reextract-pdfs", nargs=2, metavar=("NADLER_PDF", "GANNON_PDF"))
    args = ap.parse_args()

    checks = verify_abel_identities()
    pdf_check = optional_reextract_pdfs(*args.reextract_pdfs) if args.reextract_pdfs else None

    # Nadler+2023 Group virial ratio at conservative convergence limit M_sub/M_host = 2.7e-4
    vir_row = [r for r in NADLER23_FIG18_GROUP if abs(r[0] - 2.7e-4) < 1e-6][0]
    vir_rat_nadler = vir_row[1] / vir_row[2]  # 0.8026 (Gal/Sym = 1.246x)

    # 3D inner-halo ratios in Nadler+2023 Fig. 19 / Fig. 10 right
    rad_3d = []
    for r_val in (0.10, 0.15, 0.20, 0.25, 0.30, 0.50, 1.00):
        fs = float(np.interp(np.log10(r_val), np.log10(NADLER23_FIG19_X), NADLER23_FIG19_F_SYM))
        fg = float(np.interp(np.log10(r_val), np.log10(NADLER23_FIG19_X), NADLER23_FIG19_F_GAL))
        norm_r = fs / fg
        tot_r = vir_rat_nadler * norm_r
        rad_3d.append({
            "r_over_Rvir": r_val,
            "F_sym": round(fs, 4),
            "F_gal": round(fg, 4),
            "norm_3d_sym_over_gal": round(norm_r, 3),
            "unnorm_3d_sym_over_gal": round(tot_r, 3),
            "unnorm_3d_gal_over_sym": round(1.0 / tot_r, 2),
        })

    # Exact zero-extrapolation 2D Abel projections of Nadler+2023 Fig. 19 (Yang+2020, matched, z=0)
    proj_2d = []
    for xp in (0.10, 0.1172, 0.125, 0.15, 0.20, 0.25):
        p_sym = abel_2d_projected_fraction(xp, NADLER23_FIG19_X, NADLER23_FIG19_F_SYM)
        p_gal = abel_2d_projected_fraction(xp, NADLER23_FIG19_X, NADLER23_FIG19_F_GAL)
        norm_2d = p_sym / p_gal
        tot_2d = vir_rat_nadler * norm_2d
        proj_2d.append({
            "Rproj_over_Rvir": xp,
            "F2D_sym": round(p_sym, 4),
            "F2D_gal": round(p_gal, 4),
            "norm_2d_sym_over_gal": round(norm_2d, 3),
            "norm_2d_gal_over_sym": round(1.0 / norm_2d, 2),
            "total_2d_sym_over_gal": round(tot_2d, 3),
            "total_2d_gal_over_sym": round(1.0 / tot_2d, 2),
        })

    # Compare against Gannon+2025 Fig. 5 inner-to-virial projection ratio and Fig. 1 3D gradient
    g5_depletion = [
        {
            "m_over_Mh": m,
            "vir_sym_over_gal": rv,
            "p50_sym_over_gal": rp,
            "p50_over_vir_ratio": round(rp / rv, 3),
            "vir_shift_vs_nadler_z0": round(vir_rat_nadler / rv, 3),
        }
        for m, rv, rp in GANNON25_FIG5_RATIOS
    ]

    g1_ratios = [
        {
            "r_over_rv": round(float(r), 3),
            "n_gal_kpc3": float(ng),
            "n_sym_kpc3": float(ns),
            "sym_over_gal": round(float(ns / ng), 3),
            "gal_over_sym": round(float(ng / ns), 2),
        }
        for r, ng, ns in zip(GANNON25_FIG1_R, GANNON25_FIG1_N_GAL, GANNON25_FIG1_N_SYM)
    ]

    five_suites = []
    for sname, v, r20, r30 in NADLER23_FIG10_FIVE_SUITES:
        ref = NADLER23_FIG19_ALL_SUITES[sname]
        p_s = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, ref["F_sym"])
        p_g = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, ref["F_gal"])
        norm_2d = p_s / p_g
        tot_2d = v * norm_2d
        five_suites.append({
            "suite": sname,
            "vir_sym_over_gal_2p7e4": v,
            "vir_gal_over_sym_2p7e4": round(1.0 / v, 2),
            "norm_3d_0p20": r20,
            "norm_3d_0p30": r30,
            "unnorm_3d_0p20_sym_over_gal": round(v * r20, 3),
            "unnorm_3d_0p20_gal_over_sym": round(1.0 / (v * r20), 2),
            "abel_2d_norm_0p1172": round(norm_2d, 3),
            "abel_2d_norm_gal_over_sym": round(1.0 / norm_2d, 2),
            "abel_2d_total_sym_over_gal": round(tot_2d, 3),
            "abel_2d_total_gal_over_sym": round(1.0 / tot_2d, 2),
        })
    fig1_proj = project_gannon_fig1_3d_to_2d()

    # Conservative 49-host uncertainty bound on Group Abel 2D (<0.1172 R_vir) from Fig. 19 2.5th-97.5th bands
    f2d_s_m = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, NADLER23_FIG19_F_SYM)
    f2d_s_lo = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, NADLER23_FIG19_GROUP_BANDS["sym_p2p5"])
    f2d_s_hi = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, NADLER23_FIG19_GROUP_BANDS["sym_p97p5"])
    f2d_g_m = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, NADLER23_FIG19_F_GAL)
    f2d_g_lo = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, NADLER23_FIG19_GROUP_BANDS["gal_p2p5"])
    f2d_g_hi = abel_2d_projected_fraction(0.1172, NADLER23_FIG19_X, NADLER23_FIG19_GROUP_BANDS["gal_p97p5"])
    sig_s_ub = (f2d_s_hi - f2d_s_lo) / (2.0 * 1.96)
    sig_g_ub = (f2d_g_hi - f2d_g_lo) / (2.0 * 1.96)
    se_s_49, se_g_49 = sig_s_ub / 7.0, sig_g_ub / 7.0
    r_n = f2d_s_m / f2d_g_m
    se_r_n = r_n * float(np.hypot(se_s_49 / f2d_s_m, se_g_49 / f2d_g_m))
    group_abel_se_bound = {
        "Rproj_over_Rvir": 0.1172,
        "sym_F2D_mean": round(f2d_s_m, 4),
        "sym_F2D_95pct_envelope_ub": [round(f2d_s_lo, 4), round(f2d_s_hi, 4)],
        "sym_sigma_host_ub": round(sig_s_ub, 4),
        "gal_F2D_mean": round(f2d_g_m, 4),
        "gal_F2D_95pct_envelope_ub": [round(f2d_g_lo, 4), round(f2d_g_hi, 4)],
        "gal_sigma_host_ub": round(sig_g_ub, 4),
        "norm_2d_ratio": round(r_n, 3),
        "norm_2d_49host_se_ub": round(se_r_n, 3),
        "norm_2d_gal_over_sym": round(1.0 / r_n, 2),
        "norm_2d_gal_over_sym_se_ub": round(se_r_n / (r_n ** 2), 2),
        "z_below_unity_ub": round((1.0 - r_n) / se_r_n, 1),
        "note": (
            "Conservative upper bound on 49-host SE: evaluates positive linear Abel functional on "
            "Fig. 19's 2.5th-97.5th percentile envelopes (zeroing y=1e-2 axis clips), assumes 100% "
            "radial correlation across radii, and neglects host-matching covariance."
        ),
    }

    p117 = [r for r in proj_2d if abs(r["Rproj_over_Rvir"] - 0.1172) < 1e-6][0]
    g0 = g5_depletion[0]
    g2d_min = min(r["total_2d_gal_over_sym"] for r in proj_2d)
    g2d_max = max(r["total_2d_gal_over_sym"] for r in proj_2d)
    out = {
        "abel_verification": checks,
        "pdf_reextraction_check": pdf_check,
        "nadler2023_five_suites_fig10_z0_yang20": five_suites,
        "nadler2023_group_z0_yang20": {
            "source": "Nadler et al. (2023, arXiv:2209.02675) Fig. 10, Fig. 18, Fig. 19 (Group, z=0, matched hosts, Yang+2020)",
            "virial_sym_over_gal_at_2p7e4": round(vir_rat_nadler, 4),
            "virial_gal_over_sym_at_2p7e4": round(1.0 / vir_rat_nadler, 3),
            "radial_3d_cumulative": rad_3d,
            "abel_2d_projected": proj_2d,
            "abel_2d_49host_se_bound": group_abel_se_bound,
        },
        "gannon2025_group_z0p5_du24": {
            "source": "Gannon et al. (2025, arXiv:2501.17362) Fig. 1 & Fig. 5 (z=0.5, unmatched hosts, Du+2024)",
            "fig5_aperture_decomposition": g5_depletion,
            "fig1_3d_radial_density_ratios": g1_ratios,
            "fig1_inner_0p11_to_0p28_sym_over_gal_range": [
                round(float(np.min(GANNON25_FIG1_N_SYM[:9] / GANNON25_FIG1_N_GAL[:9])), 3),
                round(float(np.max(GANNON25_FIG1_N_SYM[:9] / GANNON25_FIG1_N_GAL[:9])), 3),
            ],
            "fig1_outer_0p943_sym_over_gal": round(float(GANNON25_FIG1_N_SYM[-1] / GANNON25_FIG1_N_GAL[-1]), 3),
            "fig1_3d_to_2d_abel_consistency": fig1_proj,
        },
        "summary": (
            f"Exact zero-extrapolation 2D Abel projection of Nadler et al. (2023) Fig. 19 (Group, z=0, "
            f"host-matched, Yang+2020 calibration) shows that inner-halo radial depletion ALREADY "
            f"reduces Symphony/Galacticus by a factor {p117['norm_2d_sym_over_gal']:.3f} "
            f"({p117['norm_2d_gal_over_sym']:.2f}x) inside R_proj < 0.1172 R_vir "
            f"(matching 50 kpc/R_vir at 10^13 Msun, z=0.5), giving total 2D Sym/Gal = "
            f"{p117['total_2d_sym_over_gal']:.3f} ({p117['total_2d_gal_over_sym']:.2f}x; "
            f"{g2d_min:.2f}-{g2d_max:.2f}x across 0.10-0.25 R_vir) before any switch to Du et al. (2024). "
            f"This matches Gannon et al. (2025) Fig. 5's <50 kpc / <R_vir depletion ratio "
            f"({g0['p50_sym_over_gal']:.3f}/{g0['vir_sym_over_gal']:.3f} = {g0['p50_over_vir_ratio']:.3f} "
            f"at m/M_h=1.84e-4). Only the residual ~{g0['vir_shift_vs_nadler_z0']:.2f}x virial-volume shift "
            f"({vir_rat_nadler:.3f} at z=0 -> 0.599-0.628 at z=0.5) remains confounded across the untested "
            f"Yang+2020->Du+2024 switch, redshift evolution, host matching/cosmology, and higher-order "
            f"substructure updates."
        ),
    }

    out_path = os.path.join(SCRIPT_DIR, "published_curves_check.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote", out_path)
    print("Abel checks:", json.dumps(checks))
    if pdf_check:
        print("PDF re-extraction checks:", json.dumps(pdf_check))
    print("Nadler+23 2D (<0.1172 R_vir, Yang+20, z=0):", json.dumps(p117))
    print("Gannon+25 Fig. 5 lowest bin:", json.dumps(g0))


if __name__ == "__main__":
    main()

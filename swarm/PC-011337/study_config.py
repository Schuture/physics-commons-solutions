"""Point labels, batch sizes, and independent random streams in the octet study."""
import numpy as np

# Tuple entries are name, sqrt(s) [GeV], x_B, Q^2 [GeV^2], upper cut on x_g.
FACILITIES = [
    ("EIC_140_x3e-4_Q4",     140.0,  3e-4,   4.0, 0.010),
    ("EIC_140_x1e-3_Q10",    140.0,  1e-3,  10.0, 0.010),
    ("EIC_140_x2e-3_Q25",    140.0,  2e-3,  25.0, 0.020),
    ("HERA_318_x3e-4_Q10",   318.0,  3e-4,  10.0, 0.010),
    ("HERA_318_x3e-3_Q100",  318.0,  3e-3, 100.0, 0.020),
    ("LHeC_1300_x1e-4_Q25",  1300.0, 1e-4,  25.0, 0.010),
    ("LHeC_1300_x1e-4_Q100", 1300.0, 1e-4, 100.0, 0.010),
    ("FCCeh_3464_x1e-5_Q100",3464.0, 1e-5, 100.0, 0.005),
]


CENTRAL = "EIC_140_x1e-3_Q10"
BENCHMARK = "EIC_89_x3e-3_Q18"
CONFIGS = FACILITIES + [(BENCHMARK, 89., 3.e-3, 18., .010)]
TARGETS = ("p", "au10", "au05")
OBS = ("hard_qq", "hard_EQ2", "had_all", "had_EQ2", "had_EQ2_pt05",
       "had_EQ2_from_lt", "had_EQ2_from_ge", "had_EQ", "had_chg",
       "had_meson", "had_pt05", "had_ptw")
FINE = ("hard_qq", "hard_EQ2", "had_all", "had_EQ2")
# Fixed design. Unrelated seeds across kinematics and across tunes.
DESIGN = {tag: (i, tag, "monash", 30 if tag == CENTRAL else (12 if tag == BENCHMARK else 6),
                10000 if tag == CENTRAL else 5000)
          for i, (tag, *_) in enumerate(CONFIGS)}
DESIGN.update({f"central_{tune}": (i, CENTRAL, tune, 8, 10000)
               for i, tune in enumerate(("hard", "soft"), start=10)})


def edges(tag):
    if tag == BENCHMARK:
        return np.array([0.20, 0.35, 0.60, 1.00])
    return np.array([0.10, 0.25, 0.50, 1.00])


def seeds(site_id, ib, it):
    seed = 7000000 + 10000 * site_id + ib * 10 + it
    return seed + 900000000, seed

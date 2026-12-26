"""Check the equivalence to Díaz et al., arXiv:2503.01765v1, §4.2.3.

Only the reported lattice occupancy and the three trial energies are inputs
from Part II. We evaluate at 300 K. No fracture simulation is fitted or run.
"""

import json
from math import exp, isclose, log, pi
from pathlib import Path

from scipy.optimize import minimize_scalar

from mf_solver import R_GAS, Eb_buf_exact, tau_tail_exact

T = 300.0
RT = R_GAS * T / 1000  # kJ/mol
NL, NT, C_ENV = 8.46e28, 1e24, 2.66e22
L, DL = 1e-3, 1.27e-8
PAPER_THETA = 9.22e-7
TRIALS = (30, 35, 40)
OUT = Path(__file__).resolve().parent / "data" / "eq49_comparison.json"


def storage_per_density(energy, theta):
    """(D_L / D_eff - 1) / (N_T / N_L) from Eq. (49)."""
    K = exp(energy / RT)
    return K / (1 + (K - 1) * theta) ** 2


def compare(theta):
    # Optimise Eq. (49) directly, independently of the algebraic root.
    peak = minimize_scalar(
        lambda e: -storage_per_density(e, theta),
        bounds=(0, 100),
        method="bounded",
        options={"xatol": 1e-10},
    )
    energy = RT * log((1 - theta) / theta)
    analytic_peak = 1 / (4 * theta * (1 - theta))
    assert peak.success and abs(peak.x - energy) < 1e-5
    assert isclose(-peak.fun, analytic_peak, rel_tol=1e-12)
    assert isclose(energy, Eb_buf_exact(T, NL, NL * theta) / 1000, rel_tol=1e-14)
    trials = []
    for e in (*TRIALS, energy):
        K = exp(e / RT)
        theta_t = K * theta / (1 + (K - 1) * theta)
        relative = storage_per_density(e, theta) / analytic_peak
        assert isclose(relative, 4 * theta_t * (1 - theta_t), rel_tol=1e-13)
        trials.append(
            {"Eb_kJ_mol": e, "theta_T": theta_t, "fraction_of_max_excess_retardation": relative}
        )
    return {
        "theta_L": theta,
        "K_star": (1 - theta) / theta,
        "Eb_formula_kJ_mol": energy,
        "Eb_numerical_kJ_mol": peak.x,
        "trials_then_stationary_point": trials,
    }


def calculate():
    paper = compare(PAPER_THETA)
    slab = compare(C_ENV / NL)
    e = slab["Eb_formula_kJ_mol"]
    # The mixed-boundary slab has tau = 4L^2 / (pi^2 D_eff) in the
    # uniform, linearised equilibrium problem. Check the solver's formula.
    bare = 4 * L**2 / (pi**2 * DL)
    ratios = []
    for trial in (*TRIALS, e, 43):
        retardation = 1 + (NT / NL) * storage_per_density(trial, C_ENV / NL)
        tau = float(tau_tail_exact(L, DL, NT, C_ENV, NL, trial * 1000, T))
        assert isclose(retardation, tau / bare, rel_tol=1e-12)
        ratios.append({"Eb_kJ_mol": trial, "D_L_over_D_eff": retardation, "tau_tail_seconds": tau})
    slab.update(
        {
            "N_L": NL,
            "N_T": NT,
            "C_env": C_ENV,
            "L_m": L,
            "D_L": DL,
            "tau_bare_seconds": bare,
            "linearised_slab": ratios,
        }
    )
    return {
        "source": "https://arxiv.org/html/2503.01765v1#S4.SS2.SSS3",
        "R_J_per_mol_K": R_GAS,
        "T_K": T,
        "Part_II_precharge": paper,
        "slab_steady_state": slab,
        "difference_kJ_mol": e - paper["Eb_formula_kJ_mol"],
    }


if __name__ == "__main__":
    results = calculate()
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    for label in ("Part_II_precharge", "slab_steady_state"):
        case = results[label]
        print(
            f"{label}: theta_L={case['theta_L']:.8g}, "
            f"formula={case['Eb_formula_kJ_mol']:.6f}, "
            f"numerical={case['Eb_numerical_kJ_mol']:.6f} kJ/mol"
        )

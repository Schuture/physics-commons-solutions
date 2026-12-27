"""2.5-fold steady flux inversions for the cases in solution.md.

Use kelvin and SI units in the solver. The root variable and the CSV heat
columns are in kJ/mol. All isothermal runs retain the same bulk, kinetic
law, thickness and gas pressures as the non-isothermal run.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Callable

from scipy.optimize import brentq

from soret_robin_solver import (
    BulkParams, SurfaceParams, get_htm_bulk_ensemble, get_htm_surface_ensemble,
    solve_slr_exact, solve_steady_state,
)

THICKNESS_M = 1.0e-3
THERMAL_MODEL = "anl75_55"
TARGET = 2.5
Q_LO, Q_HI = -300.0, 400.0  # kJ/mol
NO_ROOT = "no_root_in_range"
PRESSURES_PA = (100.0, 10_000.0, 100_000.0)
# Each ordered pair is (cold, hot) in degrees Celsius. The last is a
# sensitivity case outside the 270-400 C heated-side interval in Tijssen.
PAIRS_C = ((210, 270), (270, 330), (330, 390), (340, 400), (400, 460))
REFS = ("Tc", "Tmean", "Th")


@dataclass(frozen=True)
class Case:
    label: str
    bulk_id: str
    bulk: BulkParams
    surface: SurfaceParams | None
    tag: str
    p: float

    def run(self, T0: float, Td: float, q_kJ: float) -> tuple[float, float]:
        """Return flux (mol of atoms m^-2 s^-1) and W at the loaded side."""
        if self.tag == "SLR":
            j = solve_slr_exact(T0, Td, self.p, 0.0, q_kJ * 1e3,
                                self.surface, self.surface)
            return j, float("inf")
        state = solve_steady_state(THICKNESS_M, T0, Td, self.p, 0.0,
                                   self.bulk, q_kJ * 1e3, self.surface,
                                   self.surface, thermal_model=THERMAL_MODEL)
        return state["J"], state["W0"]


def make_cases() -> list[Case]:
    """Standard DLR and oxidised grids, then the original Houben sensitivities."""
    bulk_sets = get_htm_bulk_ensemble()
    raw = get_htm_surface_ensemble()
    oxidised = raw["perujo_oxidised"].scaled_to_D()
    cases = []
    for name, source in bulk_sets.items():
        suffix = "" if source.isotope_source == "D" else " [D-scaled]"
        cases.append(Case(name + suffix, name, source.scaled_to_D(), None, "DLR", 1.0e4))
    for name, source in bulk_sets.items():
        bulk = source.scaled_to_D()
        # Re-match k_d for *each* S(T), preserving the scaled Perujo k_r(T).
        ox = oxidised.matched_to_bulk(bulk, keep="kr")
        for p in PRESSURES_PA:
            label = f"{name.split('_')[0]}+perujo_ox@{p:.0e}Pa"
            cases.append(Case(label, name, bulk, ox, "Ox", p))

    name = "houben_2019"
    h = bulk_sets[name].scaled_to_D()
    clean = raw["perujo_clean"].scaled_to_D().matched_to_bulk(h, keep="kr")
    unscaled = raw["perujo_oxidised"].matched_to_bulk(h, keep="kr")
    ox = oxidised.matched_to_bulk(h, keep="kr")
    twice = replace(ox, kd0=2.0 * ox.kd0, kr0=2.0 * ox.kr0)
    cases.extend([
        Case("houben+perujo_clean@1e2Pa", name, h, clean, "Clean", 100.0),
        Case("houben+perujo_ox_T_unsc@1e4Pa", name, h, unscaled, "Ox_unsc", 1.0e4),
        Case("houben+perujo_ox_2xrate@1e4Pa", name, h, twice, "Ox_2x", 1.0e4),
        Case("SLR_limit(perujo_ox_matched)", name, h, ox, "SLR", 1.0),
    ])
    return cases


def find_heat(ratio: Callable[[float], float], target: float = TARGET) -> float | None:
    """Invert a monotone ratio on [Q_LO, Q_HI]. See solution.md §3.4.

    A failed solve raises. None means that the target is outside the interval
    spanned by the endpoint ratios. No extrapolation in Q* is performed.
    """
    lo, hi = ratio(Q_LO), ratio(Q_HI)
    if target < min(lo, hi) or target > max(lo, hi):
        return None
    return float(brentq(lambda q: ratio(q) - target, Q_LO, Q_HI,
                        xtol=1e-10, rtol=1e-13))


def make_inversions() -> tuple[list[dict], list[dict]]:
    """Wide comparison table and one audit row per attempted inversion."""
    wide, audit = [], []
    cases = make_cases()
    for tc, th in PAIRS_C:
        cold, hot = tc + 273.15, th + 273.15
        temps = (cold, 0.5 * (cold + hot), hot)
        for case in cases:
            iso = {ref: case.run(T, T, 0.0)[0] for ref, T in zip(REFS, temps)}
            keys = dict(Tc_C=tc, Th_C=th, model=case.label, regime_tag=case.tag,
                        p1_Pa=f"{case.p:.0e}", bulk=case.bulk_id, p2_Pa=0)
            row = {**keys}
            roots = {}
            for loading, T0, Td in (("HC", hot, cold), ("CH", cold, hot)):
                j0, w0 = case.run(T0, Td, 0.0)
                if loading == "HC":
                    row["W0_HC_Q0"] = f"{w0:.9g}"
                for ref in REFS:
                    ji = iso[ref]
                    def ratio(q: float) -> float:
                        return case.run(T0, Td, q)[0] / ji

                    low, high = ratio(Q_LO), ratio(Q_HI)
                    base = j0 / ji
                    if not (low < base < high if loading == "HC" else high < base < low):
                        raise ArithmeticError(f"Unexpected endpoint order for {keys}, {loading}, {ref}")
                    q = find_heat(ratio)
                    value = NO_ROOT if q is None else f"{q:.8f}"
                    row[f"{loading}_Q0_vs_{ref}"] = f"{base:.9f}"
                    roots[f"Q25_{loading}_{ref}_kJ"] = value
                    # Reinsert the reported root, including CSV rounding.
                    err = None if q is None else abs(ratio(float(value)) - TARGET)
                    if err is not None and err > 1e-8:
                        raise ArithmeticError(f"Root residual {err} for {keys}, {loading}, {ref}")
                    cap = None if case.surface is None else case.surface.kd(T0) * case.p / ji
                    audit.append({
                        **keys, "loading": loading, "ref": ref,
                        "J_iso_mol_m2_s": f"{ji:.12e}",
                        "J_Q0_mol_m2_s": f"{j0:.12e}",
                        "ratio_Q0": row[f"{loading}_Q0_vs_{ref}"],
                        "Q_lo_kJmol": Q_LO, "ratio_lo": f"{low:.12g}",
                        "Q_hi_kJmol": Q_HI, "ratio_hi": f"{high:.12g}",
                        "entry_rate_over_J_iso": "n/a" if cap is None else f"{cap:.12g}",
                        "Q25_kJmol": value,
                        "abs_ratio_error": "n/a" if err is None else f"{err:.4e}",
                    })
            wide.append({**row, **roots})
    return wide, audit


def summarize_inversions(rows: list[dict], audit: list[dict]) -> dict:
    """Extrema are over the listed cases, excluding and counting missing roots."""
    def span(group: list[dict], field: str) -> list[float] | None:
        values = [float(r[field]) for r in group if r[field] != NO_ROOT]
        return [min(values), max(values)] if values else None

    def stats(group: list[dict]) -> dict:
        out = {"n_cases": len(group)}
        for ref in REFS:
            column = f"Q25_HC_{ref}_kJ"
            out[f"HC_Q0_vs_{ref}_range"] = span(group, f"HC_Q0_vs_{ref}")
            out[column + "_range"] = span(group, column)
            out[column + "_no_root"] = sum(r[column] == NO_ROOT for r in group)
        return out

    dlr, ox = {}, {}
    for tc, th in PAIRS_C:
        pair = [r for r in rows if r["Tc_C"] == tc and r["Th_C"] == th]
        dlr[f"Tc_{tc}C"] = stats([r for r in pair if r["regime_tag"] == "DLR"])
        group = [r for r in pair if r["regime_tag"] == "Ox"]
        ox[f"{tc}/{th}C"] = stats(group)
        if (tc, th) == (270, 330):
            ox["270/330C"]["by_bulk"] = {
                b: stats([r for r in group if r["bulk"] == b]) for b in get_htm_bulk_ensemble()
            }
            ox["270/330C"]["by_pressure_Pa"] = {
                str(int(p)): stats([r for r in group if float(r["p1_Pa"]) == p])
                for p in PRESSURES_PA
            }

    errors = [float(r["abs_ratio_error"]) for r in audit if r["Q25_kJmol"] != NO_ROOT]
    return {
        "dlr_ensemble_2p5x": dlr, "oxidised_ensemble_2p5x": ox,
        "inversion_checks": {
            "n_attempts": len(audit), "n_roots": len(errors),
            "n_without_root_in_range": len(audit) - len(errors),
            "max_abs_ratio_error_at_printed_Q25": max(errors),
        },
    }

"""Replay tests for the table reader and the independent kinetic calculation."""
from prescribe import Pattern, certify, fields, np, Path, json
import targets as t

root = Path(__file__).resolve().parents[1]


def check(value, bound):
    v = float(np.max(np.abs(value)))
    if not v <= bound:
        raise ArithmeticError((v, bound))
    return v


def example():
    source = root/"example.json"
    tab = Pattern(source)
    data = tab.draw(128, 87431)
    edges = np.linspace(-1, 1, 5)
    a = fields(tab, data, edges, .4, 24, 64, 1.5, 43.)
    b = fields(tab, data, a["edges"], .4, 48, 192, 1.5, 52.)
    # Evaluate only on the smaller common central grid, to tolerate different tails.
    center = len(a["x"])//2
    grid = np.arange(-center//2, center//2+1)
    values = a["q"][:, :, center+grid]-b["q"][:, :, len(b["x"])//2+2*grid]
    ref1, residual1 = tab.predict(a["edges"], .4, 6, 20)
    ref2, residual2 = tab.predict(b["edges"], .4, 12, 40)
    return dict(admissibility=certify(source),
                max_mass_error=check([a["relative_mass"], b["relative_mass"]], 1e-7),
                coarse_fine_q=check(values, 1e-8),
                coarse_fine_intensity=check(a["readout"][..., -1]-b["readout"][..., -1], .001),
                coarse_fine_spectra=check(a["readout"][..., :-1]-b["readout"][..., :-1], .001),
                coarse_fine_targets=check(ref1-ref2, .0001),
                iteration=check([residual1, residual2], 1.1e-11),
                edges=a["edges"].tolist(),
                coarse_readout=a["readout"].tolist(),
                refined_readout=b["readout"].tolist(), refined_prediction=ref2.tolist())


class Paper(Pattern):
    """Replace the table's spatial interpolant by the paper's closed-form primitive."""
    def __init__(self):
        self.center = t.ZC
        self.radius = np.full(3, t.RADIUS)
        self.mass = t.MASS
        self.M = t.M
        self.knots = np.array([-t.OUTER, t.OUTER])
        self.pop = {1: None, -1: None}
        self.bins = np.array([[u.real, u.imag, .2, .29] for u in t.ZC])

    def R(self, name, X, stream):
        return t.rho(X, stream, name)


def paper():
    p = Paper()
    raw = p.draw(512, 8181)
    z, zet, y = t.draw(512, 8181)
    edges = np.linspace(-2, 2, 17)
    v, r = p.predict(edges, .5, 12, 44)
    with np.load(root/"results"/"predictions.npz") as f:
        ids = np.searchsorted(f["edges"], edges)
        target = np.diff(f["cdf"][-1, :, :3, :, :4][:, :, ids], axis=2)*4
    return dict(poles=check(raw["z"]-z, 1e-12),
                phases=check(raw["zeta"]-zet, 1e-12),
                physical_log_coords=check(raw["log_coordinates"]-np.stack(
                    [y[1][0], y[-1][0]]), 1e-9),
                max_kinetic_difference=check(v-target, .0001), iteration=check(r, 1.1e-11))


if __name__ == "__main__":
    print(json.dumps(dict(paper=paper(), example=example()), indent=2))


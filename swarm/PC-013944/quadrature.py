"""Move the angular nodes between the original rays without changing the field.

A root with a small radial velocity can receive a large weight, and nodes
on a mismatch zero can contribute disproportionately at low temperature.
Contrast shifted sampling with nested refinement, which keeps all old rays.
"""
from review_points import contour, load, save
from density_scan import stats
from reduced_kernel import Kernel


def evaluate(row, cfg, label):
    fs = contour(row["hartree"], **cfg)
    k = Kernel(fs)
    sample = dict(tag=label, pair_grid=cfg, **stats(fs, k))
    sample["cap180"] = k.solve()
    sample["target"] = k.solve(cap=None)
    print(row["n"], row["ne"], label, sample["rho_pair"], sample["largest_orbit_share"],
          sample["cap180"]["mu_Z"], sample["target"]["mu_Z"], flush=True)
    return sample


def main():
    tests = []
    for r in load("results_local_mesh.json"):
        n = r["n"]
        if r["tag"] != "as_sampled":
            continue
        if n in (12, 16, 20) and r["ne"] != load(f"local_{n}.json")["high"]["ne"]:
            continue
        cfg = r["pair_grid"]
        dense = dict(cfg, n_th=cfg["n_th"]*2, n_r=cfg["n_r"]*2-1)
        new = [evaluate(r, dict(cfg, theta_shift=.5), "half_step"),
               evaluate(r, dict(cfg, n_r=dense["n_r"]), "radial_only"),
               evaluate(r, dict(dense, theta_shift=.5), "denser_half_step")]
        tests.append(dict(n=n, D0=r["D0"], ne=r["ne"], hartree=r["hartree"], samples=new))
    save("results_quadrature.json", tests)


if __name__ == "__main__":
    main()

"""Continuous-wave Kane–Mele band inversions in Sec. 3.3.

Each grid uses the same NP spectrum for both comparisons. Store the *complex*
spin-summed fields so all phase shifts can be checked without reintegration.
See run_pc008436.py --inversion for the standalone calculation.
"""
import numpy as np

from hhg_solver import (
    AU_ENERGY_EV, AU_TIME_FS, HaldaneParams, haldane_gap_and_chern,
    harmonic_coeffs_cw, make_cw_vector_potential, mv_per_cm_to_au,
    simulate_2d_kanemele, simulate_cw_steady_state,
    wavelength_um_to_omega_au, wrap_pi,
)

N_MAX = 12
# Keys are RK4 steps per cycle, values are points per reciprocal direction.
GRIDS = {
    200: (96, 120, 144),
    280: (54, 96, 120, 144, 168, 192, 240, 288, 336),
    560: (192, 240, 288, 336),
    1120: (288, 336),
}
REFERENCE = (336, 1120)  # (nk, steps per cycle)
DIRECT_GRIDS = ((54, 280), (96, 280), (144, 200))
STEPS = 280
WARMUP = 22
FHS_NK = 66  # Both K and K' included.
T_HOP = 0.08
A0 = 5.16
LAMBDA_SO = 0.06 * T_HOP
CRIT = 3.0 * np.sqrt(3.0) * LAMBDA_SO
# (staggered potential, intrinsic spin-orbit hopping), in atomic units.
POINTS = {
    "NP": (1.2 * CRIT, LAMBDA_SO),
    "TP": (0.8 * CRIT, LAMBDA_SO),
    "TP2": (1.2 * CRIT, 0.10 * T_HOP),
}
TARGETS = ("TP", "TP2")
WAVELENGTH_UM = 6.7
E0_MV_CM = 7.18
E0 = mv_per_cm_to_au(E0_MV_CM)
OMEGA = wavelength_um_to_omega_au(WAVELENGTH_UM)
PERIOD = 2.0 * np.pi / OMEGA
T1, T2 = PERIOD, 0.25 * PERIOD


def topology():
    """The equilibrium calculation is independent of the driven currents."""
    result = {}
    for name, (lv, so) in POINTS.items():
        m = 3.0 * np.sqrt(3.0) * so
        gap = 2.0 * min(abs(lv - m), abs(lv + m))
        info = {
            "lam_v": lv, "lam_so": so, "valley_masses_up_au": [lv - m, lv + m],
            "K_gap_au": gap, "K_gap_eV": gap * AU_ENERGY_EV,
        }
        for spin, sign in (("up", 1), ("dn", -1)):
            p = HaldaneParams(T_HOP, T_HOP, lv, 0.0, sign * so, np.pi / 2, A0)
            info[spin] = haldane_gap_and_chern(p, nk=FHS_NK)
        info["z2"] = info["up"]["chern_int"] % 2
        result[name] = info
    return result


def direct_fields(nk, spc=STEPS, nw=WARMUP):
    """Original two-spin RK4 calculation, with a common last-cycle time origin."""
    drive = make_cw_vector_potential(E0, OMEGA, eps=0.0, pol_angle=np.pi/2)
    fields = {}
    for name, (lv, so) in POINTS.items():
        print(f"  {name}  nk={nk}  spc={spc}  warmup={nw}", flush=True)
        tc, (_, jy) = simulate_cw_steady_state(
            lambda tg: simulate_2d_kanemele(
                T_HOP, T_HOP, lv, 0.0, so, A0, drive, tg, nk=nk, T1=T1, T2=T2
            ), OMEGA, steps_per_cycle=spc, n_warmup=nw,
        )
        fields[name] = harmonic_coeffs_cw(tc, jy, OMEGA, max_n=21)[2][:N_MAX]
    return fields


def record(fields, nk, spc=STEPS, nw=WARMUP):
    """Store E_y(n) as [real, imaginary] in order n = 1,...,N_MAX."""
    spectra = {}
    for name in POINTS:
        f = np.asarray(fields[name][:N_MAX])
        if f.shape != (N_MAX,) or not np.all(np.isfinite(f)) or np.any(np.abs(f) == 0):
            raise ValueError(f"Missing or zero harmonic at {name}, nk={nk}, spc={spc}")
        spectra[name] = np.column_stack([f.real, f.imag]).tolist()
    return {"nk": nk, "steps_per_cycle": spc, "warmup_cycles": nw, "E_y": spectra}


def field(entry, name):
    r, i = np.array(entry["E_y"][name]).T
    return r + 1j*i


def shifts(entry, target):
    return wrap_pi(np.angle(field(entry, target) * field(entry, "NP").conj()))


def compare(old, new):
    """Maximum circular change over the twelve reported orders, separately for each cut."""
    return {
        key: float(np.max(np.abs(wrap_pi(shifts(new, key) - shifts(old, key)))))
        for key in TARGETS
    }


def table(entry, target):
    """Keep the field names of the posted results_data.json for both cuts."""
    amp_np, amp_end = np.abs(field(entry, "NP")), np.abs(field(entry, target))
    key = "dphi_TP_minus_NP" if target == "TP" else "dphi"
    result = []
    for i, dp in enumerate(shifts(entry, target)):
        n = i + 1
        result.append({
            "n": n, "amp_NP": float(amp_np[i]), "amp_" + target: float(amp_end[i]),
            key: float(dp), "dist_from_n_pi": float(abs(wrap_pi(dp - n*np.pi))),
            "dist_from_np1_pi": float(abs(wrap_pi(dp - (n+1)*np.pi))),
        })
    return result


def periodic_run(nk, spc):
    """Same RK4 discretization, periodic initial states instead of warm-up."""
    from periodic_check import periodic_fields
    print(f"  NP, TP, TP2  nk={nk}  spc={spc}  periodic solve", flush=True)
    drive = make_cw_vector_potential(E0, OMEGA, eps=0.0, pol_angle=np.pi/2)
    fields = periodic_fields(T_HOP, A0, POINTS, drive, OMEGA, T1, T2, nk, spc, N_MAX)
    return record(fields, nk, spc=spc, nw=None)


def updated_fields(study):
    """Fields for exp3_kanemele_qian, replacing both old inversion tables."""
    ep = study["endpoints"]
    ref = reference(study)
    return {
        "NP_info": ep["NP"]["up"], "NP_dn_info": ep["NP"]["dn"],
        "TP_info": ep["TP"]["up"], "TP_dn_info": ep["TP"]["dn"],
        "TP2_fixed_lv_info": ep["TP2"]["up"], "TP2_fixed_lv_dn_info": ep["TP2"]["dn"],
        "true_inversion_settings": study["parameters"],
        "true_inversion_NP_to_TP_cw": table(ref, "TP"),
        "true_inversion_fixed_lam_v": table(ref, "TP2"),
    }


def reference(study):
    p = study["parameters"]
    return next(r for r in study["periodic_runs"]
                if (r["nk"], r["steps_per_cycle"]) == (p["nk_table"], p["steps_per_cycle"]))


def change(a, b):
    """Compare phases circularly and the complex fields in relative norm."""
    return {
        "from": [a["nk"], a["steps_per_cycle"]],
        "to": [b["nk"], b["steps_per_cycle"]],
        "max_change_rad": compare(a, b),
        "max_relative_field_change": max(
            float(np.max(np.abs(field(a, k)/field(b, k) - 1))) for k in POINTS
        ),
    }


def assemble(periodic, direct, ref=REFERENCE):
    """Compute diagnostics from stored complex spectra, without reintegration."""
    by_size = {(r["nk"], r["steps_per_cycle"]): r for r in periodic}
    if len(by_size) != len(periodic) or ref not in by_size:
        raise ValueError("Duplicate calculation or missing reference")
    k_tests, time_tests = [], []
    for spc in sorted({m for n, m in by_size}):
        nk_list = sorted(n for n, m in by_size if m == spc)
        k_tests.extend(change(by_size[n, spc], by_size[n2, spc])
                       for n, n2 in zip(nk_list, nk_list[1:]))
    for nk in sorted({n for n, m in by_size}):
        steps = sorted(m for n, m in by_size if n == nk)
        time_tests.extend(change(by_size[nk, s], by_size[nk, s2])
                          for s, s2 in zip(steps, steps[1:]))
    warmup_tests = [change(r, by_size[r["nk"], r["steps_per_cycle"]]) for r in direct]
    return {
        "description": "Sec. 3.3. E_y[name][n-1] = [Re, Im] for orders 1..12, spin sum, atomic units.",
        "convention": "Fourier kernel exp(+in omega t), E_n = -in omega J_n. Shifts are target minus NP, wrapped to [-pi,pi).",
        "discretizations": "Pairs [nk, RK4 steps per cycle]. Null warmup_cycles denotes the periodic solve.",
        "diagnostics": "Max circular shift change per cut over orders 1..12 and max |E_old/E_new - 1| over all 36 complex fields.",
        "parameters": {
            "t": T_HOP, "t_a": T_HOP, "a0": A0, "gamma": 0.0, "lam_R": 0.0,
            "wavelength_um": WAVELENGTH_UM, "omega_au": OMEGA, "T_fs": PERIOD * AU_TIME_FS,
            "E0_MV_cm": E0_MV_CM, "E0_au": E0, "drive": "linear y", "detection": "y",
            "T1_over_T": T1/PERIOD, "T2_over_T": T2/PERIOD,
            "nk_table": ref[0], "steps_per_cycle": ref[1], "max_n": N_MAX,
            "method": "periodic RK4", "nk_FHS": FHS_NK,
        },
        "endpoints": topology(),
        "grid_comparisons": k_tests, "time_comparisons": time_tests,
        "warmup_vs_periodic": warmup_tests,
        "periodic_runs": periodic, "direct_runs": direct,
    }


def print_tables(study):
    print("All changes are maximum circular differences over n=1..12.")
    print("spc   nk   TP10    TP12  TP2_10  TP2_12    vs previous nk: TP / TP2")
    prev = None
    for r in sorted(study["periodic_runs"], key=lambda x: (x["steps_per_cycle"], x["nk"])):
        s = r["steps_per_cycle"]
        vals = [shifts(r, key)[n-1] for key in TARGETS for n in (10, 12)]
        diff = "-"
        if prev is not None and prev["steps_per_cycle"] == s:
            diff = " / ".join(f"{v:.6g}" for v in compare(prev, r).values())
        print(f"{s:4d} {r['nk']:3d} " + " ".join(f"{v:+7.4f}" for v in vals) + "    " + diff)
        prev = r
    for key in ("time_comparisons", "warmup_vs_periodic"):
        print(key, "[nk, spc]")
        for item in study[key]:
            print(item["from"], "->", item["to"], item["max_change_rad"])
    # Separate the two endpoint contributions to the large change in a shift.
    original = [r for r in study["periodic_runs"] if r["steps_per_cycle"] == 280]
    if len(original) >= 2:
        original.sort(key=lambda r: r["nk"])
        low, high = original[0], original[-1]
        print(f"Absolute endpoint phase changes, nk={low['nk']} -> {high['nk']}, 280 steps")
        for key in POINTS:
            diff = np.abs(np.angle(field(low, key) / field(high, key)))
            print(key, f"orders 10, 12: {diff[9]:.6f}, {diff[11]:.6f} rad")
    print_case(reference(study))


def print_case(r):
    """Both cuts at one resolution. No simulation and no file access."""
    state = "periodic" if r["warmup_cycles"] is None else f"{r['warmup_cycles']} warm-up cycles"
    print(f"Sec. 3.3  nk={r['nk']}, spc={r['steps_per_cycle']}, {state}")
    print("| n | TP | d(n) | d(n+1) | TP2 | d(n) | d(n+1) |")
    for a, b in zip(*(table(r, key) for key in TARGETS)):
        print(f"| {a['n']} | {a['dphi_TP_minus_NP']:+.3f} | {a['dist_from_n_pi']:.3f} "
              f"| {a['dist_from_np1_pi']:.3f} | {b['dphi']:+.3f} | {b['dist_from_n_pi']:.3f} "
              f"| {b['dist_from_np1_pi']:.3f} |")
    print("Smallest amplitude by endpoint", {k: float(min(abs(field(r, k)))) for k in POINTS})


def run():
    periodic = [periodic_run(nk, spc) for spc, sizes in GRIDS.items() for nk in sizes]
    direct = [record(direct_fields(nk, spc), nk, spc) for nk, spc in DIRECT_GRIDS]
    return assemble(periodic, direct)

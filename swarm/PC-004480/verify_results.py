"""Quick consistency checks and derived values for PC-004480.

Run with Python 3.10+ and either the supplied data or a full rerun directory.
This file uses only the standard library. It does not sample the diagrams again.
The discriminant certificate below is for the central truncated polynomial only.
"""
import argparse
from fractions import Fraction as F
import json
from math import exp, hypot, isclose, log, sqrt
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ValueError(label)


def close(actual, expected, label):
    check(isclose(actual, expected, rel_tol=2e-10, abs_tol=1e-13),
          f"{label}: {actual!r} versus {expected!r}")


def load(directory, name):
    def nonfinite(token):
        raise ValueError(f"Non-standard JSON number {token} in {name}")
    with (directory / name).open() as f:
        return json.load(f, parse_constant=nonfinite)


def projected_point(d, ell, n=4096):
    """Check Eq. (14) of Moore and Read in its untransformed integral form.

    The positive input constants below are arbitrary test values in the flow,
    not fits to microscopic couplings. The grid is for Simpson quadrature.
    """
    w0, delta = 0.5, d-6
    check(n > 0 and n % 2 == 0, "even Simpson grid")

    def Delta(s):
        return log(1+2*w0**2*(1-exp(-delta*s))/delta)/2

    def w(s):
        return w0*exp(-delta*s/2-Delta(s))

    def quartic(initial, A, B):
        def homogeneous(s):
            return exp((4-d)*s + (4/3-B)*Delta(s))
        def integrand(s):
            return w(s)**4/homogeneous(s)
        step = ell / n
        total = integrand(0) + integrand(ell)
        total += sum((4 if i % 2 else 2)*integrand(i*step) for i in range(1,n))
        return homogeneous(ell)*(initial+A*step*total/3)

    y = quartic(0.25, 2, 1)
    u = quartic(0.1, 0.3, 1.4)
    q = 1/(2*w(ell))
    r0 = exp(-2*ell + 10*Delta(ell)/3)
    h02 = 2*y*q**3*exp(-(d+2)*ell/2 - Delta(ell)/3)
    return r0, w(ell)-3*u*q, 3*y*q, h02, y/w(ell)**4


def matching():
    """Check powers directly by composing the one-loop scaling factors.

    Use d/dl log(w) = -(D-6)/2 - w^2. The homogeneous part of dY/dl
    for Y=y/w^4 then has rates (4-D)+2(D-6) and (4/3-B)+4 times w^2.
    """
    print("D      w1       w2      w2/w1    H_AT^2   (powers of |r0|)")
    numerical = []
    for d in map(F, ("6.5", "7", "7.5", "8", "8.5")):
        ew = (d - 6)/2                       # w ~ exp(-ew*l)
        ey = min(4*ew, d - 4)                # y, apart from log at D=8
        check(4*ew - (d - 4) == d - 8, "quartic crossover")
        w1, w2 = ew/2, (ey - ew)/2           # Q ~ 1/w and l* ~ -log(|r0|)/2
        h2 = ((d + 2)/2 + ey - 3*ew)/2       # h_*^2 ~ y/w^3
        check(w1 == (d - 6)/4, "power of w1")
        if d < 8:
            check(w2 == 3*w1 and h2 == d/2 - 1, "matching below 8")
        else:
            check(w2 == (d - 2)/4 and h2 == 3, "matching at or above 8")
        log_note = "  (also a logarithm in w2, w2/w1 and H_AT^2)" if d == 8 else ""
        print(f"{float(d):<5g}  {str(w1):7s}  {str(w2):6s}  {str(w2-w1):7s}  {h2}{log_note}")
        # Check the powers against the integral without imposing y proportional to w^4.
        # At D=8 a finite-interval power fit would be biased by the logarithm.
        for n in ((1024, 2048, 4096) if d in (7, 8) else (4096,)):
            p, q = (projected_point(float(d), ell, n) for ell in (40, 60))
            if d < 8:
                check(abs(q[4]*(8-d)/2-1) < 1e-7, "induced quartic amplitude")
            if d == 8:
                growth = (q[4]-p[4])/20
                check(abs(growth-2) < 2e-7, "linear growth of y/w^4 at eight")
                numerical.append(f"D=8 n={n:4d}  slope of y/w^4 against l = {growth:.10f}")
            else:
                slopes = [log(q[i]/p[i])/log(q[0]/p[0]) for i in (1, 2, 3)]
                for slope, predicted in zip(slopes, (w1, w2, h2)):
                    check(abs(slope-predicted) < 1e-7, f"matching slope at D={d}")
                if d == 7:
                    numerical.append(f"D=7 n={n:4d}  log slopes (w1, w2, H_AT^2) = "
                                     + ", ".join(f"{s:.10f}" for s in slopes))
    print("Quadrature with A=2 and l=40,60")
    for line in numerical:
        print(line)


def grid_pair(mc, graph, key, index=None):
    """Reconstruct a pair of estimates from node-level samples and weights."""
    values = []
    for n in (12, 24):
        run = mc[f"{graph}_r{n}"]
        offset = 0 if index is None else run["ln_smax"][index]
        mean_key, se_key = ("dg", "se") if index is None else ("d"+"CDM"[index], "s"+"CDM"[index])
        rows = run["profile"]
        val = offset + sum(r["w"] * r[mean_key] for r in rows)
        se = sqrt(sum((r["w"] * r[se_key])**2 for r in rows))
        close(val, run[key], key+" node sum")
        close(se, run[key+"_se"], key+" standard error")
        values.append((val, se))
    return values


def pair_average(pair, output, name):
    (a, sa), (b, sb) = pair
    val = (a*sb**2 + b*sa**2)/(sa**2 + sb**2)
    se = sa*sb/hypot(sa, sb)
    close(val, output[name], name+" combined")
    close(se, output[name+"_se"], name+" combined standard error")
    print(f"{name:5s} {val:+.6f} +/- {se:.6f}   pair difference {abs(a-b)/hypot(sa,sb):.2f} SE")
    return val, se


def double_poles(ex):
    # For one-loop residue R and lambda/u = 1 + L*u/epsilon + ...,
    # finiteness of the log derivative gives 2*R2 = R^2 + L*R.
    residues = (F(1,30), F(-1,6), F(-1,4), F(2,15))
    a, p, g, _ = residues
    L = 4*a + p + 2*g
    targets = [(r*r + L*r)/2 for r in residues]
    assigned = [F(-1,900)+F(1,900)-F(1,120), F(1,60)+F(1,24),
                F(1,240)+F(3,32), F(1,45)-F(1,60)+F(1,900)-F(1,24)+F(1,120)]
    check(assigned == targets, "double-pole assignments")
    for k, value in zip(("a2", "p2", "g2", "t2"), targets):
        check(value == F(ex["algebra"]["poles_1e2"][k]), k)
    print("Double poles", *(str(x) for x in targets))


def coefficients(ex, inputs):
    """Express the series via the critical coupling shift and scaling identities."""
    bc, bd, bm, g3b, k23 = inputs
    x = ex["G2a"]["(60, 60, 160)"]
    a = x["mSp_pole"] - 1/450 + bc
    p = x["Pi_pole"] + 1/90 + bd
    g = ex["G3a"]["(28, 28, 140)"]["g3a_pole"] + 1/60 + g3b + k23
    t = x["dS_pole"] + x["Sp_dt_pole"] + bm - bc - 1/120 - 11/1800
    b = -4*a - p - 2*g
    shift = -3375*b/256
    eta = -shift/30 - 225*a/32
    etab = shift/10 - 225*(2*a+p)/32
    nu = 5/256 + shift/30 + 225*t/128
    theta = eta - etab
    return {"a1": a, "p1": p, "g1": g, "t1": t, "b3": b,
            "lc2": shift, "om2": -225*b/32, "eta2": eta, "etab2": etab,
            "nu2": nu, "th2": theta, "gam2": 2*nu - eta/2 + 1/256,
            "df2": -(eta + theta)/2, "inv_etab_plus_3eta": etab + 3*eta,
            "inv_nu_plus_eta_minus_half": nu + eta}


def check_truncation(combined):
    """Exact arithmetic certificate using the stored decimal b3 at central values.

    beta/lambda = b3*lambda^2 + (4/15)*lambda - eps/2.
    Since b3 < 0, the discriminant is strictly decreasing in eps. A negative
    discriminant excludes nonzero real roots of just this truncation.
    """
    b = F(str(combined["series"]["b3"][0]))
    check(b < 0, "central cubic coefficient")
    threshold = -F(4, 15)**2 / (2*b)
    close(float(threshold), combined["beta_eps_max"], "discriminant threshold")
    for e in (F(1), F(1, 2)):
        disc = F(4, 15)**2 + 2*b*e
        check(disc < 0, "discriminant at the two tabulated dimensions")
        print(f"epsilon={e}: discriminant {disc} = {float(disc):.8f}")
        if e == 1:
            close(float(disc), combined["beta_disc_D7"], "D=7 discriminant")
    print(f"Central truncation threshold {float(threshold):.8f}")


def check_series(ex, mc, aux):
    check(mc["smoke"] is False, "expected a full run")
    double_poles(ex)
    samples = [pair_average(grid_pair(mc, "G2b", key, i), mc["G2b_combined"], key)
               for i, key in enumerate(("Bc", "Bd", "Bm"))]
    samples.append(pair_average(grid_pair(mc, "G3b", "G3b"), mc, "G3b"))
    k_runs = [(p["K23"], p["K23_se"]) for p in mc["K23_runs"] if p["alpha"] == 0.5]
    samples.append(pair_average(k_runs, mc, "K23"))
    alt = aux["K23_Dir035"]
    print("K23 Dir(0.35) difference %.2f SE" %
          (abs(alt["value"]-mc["K23"])/hypot(alt["se"],mc["K23_se"])))
    tree = aux["K23_tree"]
    check(tree["reference"] == 1/8 and len(set(tree["masks"])) == 6, "tree normalization")
    print("K23 six tree masks %.8f +/- %.8f, difference %.2f SE from 1/8" %
          (tree["value"], tree["se"], abs(tree["value"]-1/8)/tree["se"]))
    inputs = [v for v, _ in samples]
    comb = mc["combined"]
    result = coefficients(ex, inputs)
    # All coefficients are affine. Evaluating their shifts with each input
    # separately reproduces propagation with diagonal sampling covariance.
    shifts = [coefficients(ex, [x+(j == i)*s for j,(x,s) in enumerate(samples)]) for i in range(5)]
    for k, v in result.items():
        err = hypot(*(h[k]-v for h in shifts))
        stored = comb["poles"][k] if k in comb["poles"] else comb["series"][k]
        close(v, stored[0], k)
        close(err, stored[1], k+" sampling error")
    check_truncation(comb)
    print("Table 3.4   one loop     two loops +/- SE      Pade[1/1] (separate series)")
    for d in (7, 7.5):
        e = 8-d
        for key, c0, c1 in [("nu2", .5, 1/16), ("eta2", 0, -1/16),
                            ("etab2", 0, 3/16), ("th2", 2, -1/4), ("gam2", 1, 5/32),
                            ("df2", 4, -11/32), ("om2", 0, -1), ("lc2", 0, 15/8),
                            ("inv_etab_plus_3eta", 0, 0), ("inv_nu_plus_eta_minus_half", 0, 0)]:
            c2, se = comb["series"][key]
            first = c0+c1*e
            second = first+c2*e**2
            text = f"{key:12s} D={d:<4} {first:.6f}   {second:.6f} +/- {se*e**2:.6f}"
            if d == 7 and key in ("nu2", "eta2", "etab2", "th2", "om2"):
                pade = c0+c1/(1-c2/c1)
                text += f"   {pade:.6f}"
                if key == "om2":
                    close(pade, comb["pade11_omega_D7"][0], "Pade omega")
                    close(se/(1-c2/c1)**2, comb["pade11_omega_D7"][1], "Pade omega SE")
            print(text)
            if key == "th2":
                print(f"  X3={d-second:.6f}, Xd={second:.6f}, SE={se*e**2:.6f}")


def check_flows(rg, bethe):
    close(rg["U_D7"][0], 1/sqrt(24), "BR axis")
    check(abs(rg["br1_D7_rays"][0]["r"]-1/sqrt(24)) < 2e-7, "BR axis bisection")
    for run in rg["mcp_1loop"]:
        delta = run["eps6"]
        z = (delta + 2)/26
        close(run["lM"], -log(z)/delta, "one-loop matching time")
        thermal = z**(2/delta) * (1 + 2*(1-z)/delta)**(5/3)
        close(run["r0_M"]/thermal, 1, "one-loop thermal distance")
    for run in rg["mlayer_Tcross"]:
        for m, value in run["values"].items():
            close(value / float(m)**(1/4 - 2/run["eps"]), 1, "scale comparison")
    for z, data in bethe.items():
        for row in data["rows"]:
            close(row["lamLA_sk"], (1-4*row["m2"]+3*row["m4"])/row["T"]**2, "LA proxy")
            for i, c in enumerate(row["chain"][:2], 1):
                close(c["zGLA"]/c["zGR"], row[f"GLA_over_GR_L{i}"], "chain ratio")
        row = min(data["rows"], key=lambda x: x["T"])
        check1 = row["w1_sk"]*row["T"]**2 / (16*row["p1_0"]/15)
        print(f"z={z} at T={row['T']}: w1/proxy={check1:.4f}, w2/w1={row['w2_sk']/row['w1_sk']:.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent)
    path = parser.parse_args().data
    matching()
    check_series(load(path, "results_exact.json"), load(path, "results_2loop.json"),
                 load(path, "results_2loop_checks.json"))
    check_flows(load(path, "results_rg_flow.json"), load(path, "results_bethe_finiteT.json"))
    print("All consistency checks passed.")


if __name__ == "__main__":
    main()

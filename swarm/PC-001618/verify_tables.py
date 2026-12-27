#!/usr/bin/env python3
"""Rebuild the numerical tables from the saved JSON, using only Python 3.

The default also verifies the contact coordinates and velocities by rational
bounds and checks the relative margins and the numerical comparisons.
--print writes the Markdown tables instead. No PDE solver runs here.
"""
from argparse import ArgumentParser
from fractions import Fraction
from math import factorial
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def table(headers, rows):
    def line(cells):
        if len(cells) != len(headers):
            raise ValueError(cells)
        return '| ' + ' | '.join(map(str, cells)) + ' |'
    separator = '|---' + '|---:'*(len(headers)-1) + '|'
    return '\n'.join([line(headers), separator, *(line(row) for row in rows)])


def build(data):
    rows = []
    for label, c in data['sign_checks'].items():
        star = c['contact']
        sample = c['samples'][0]
        assert sample['s'] == 0.001 and c['M'] == 10
        rows.append([f"`{label}`", f"{star['t']:.8f}", f"{star['m']:.8f}",
                     f"{star['psi']:.6f}", f"{star['v1']+0.0:.6f}",
                     f"{sample['Wminus_left']:.6f}", f"{sample['Wplus_right']:.6f}"])
    yield 'speeds', table(['Profile', '$t^*$', '$m^*$', r'$\Psi^*$', '$v_1^*$',
                           '$W_-(L)$', '$W_+(R)$'], rows)

    rows = []
    for r in data['beta1_wave']:
        a = r['L2']
        rows.append([f"`{r['label']}`", r['K'], r['N'], f"{a['tstar']:.5f}",
                     f"{a['tstar']/r['K']**0.25:.4f}", f"{a['1.80']:.5f}", f"{a['2.40']:.5f}"])
    yield 'scalar', table(['Profile', '$K$', '$N$', '$Q(t^*)$', '$Q(t^*)/K^{1/4}$',
                           '$Q(1.80)$', '$Q(2.40)$'], rows)

    rows = []
    for r in data['pl_14var']:
        a, b = r['snaps']['tstar'], r['snaps']['2.40']
        mode = f"`{r['mode']}`" + (' rotated' if r['unpol'] else '')
        rows.append([mode, f"{r['K']}, {r['ky']}", r['N'],
                     *(f"{a[k]:.4f}" for k in ['dU','db1','dd1','dXz','drho']),
                     f"{b['dU']:.4f}", f"{r['max_c']:.2e}"])
    yield 'system', table(['Mode', '$K,k_y$', '$N$', '$U_*$', r'$\beta_{1*}$',
                           r'$\delta_{1*}$', '$X_{z*}$', '$R_*$', '$U(2.40)$',
                           r'$c_{\max}$'], rows)

    rows = []
    for r in data['review']['dd1']:
        rows.append([r['K'],r['N'], f"{r['t_posted']:.8f}", f"{r['drho_posted']:.4f}",
                     f"{r['drho_aligned']:.7f}", f"{r['drho_new']:.7f}"])
    yield 'comparison', table(['$K$', '$N$', 'Posted sample time', 'Posted $R$',
                               'Timing change only', 'Revised $R_*$'], rows)

    rows = []
    for r in data['refinement']:
        rows.append([r['N'], f"{r['dt']:.10f}", f"{r['drho']:.9f}",
                     f"{max(r['residuals'].values()):.2e}"])
    yield 'refinement', table(['$N$', r'$\Delta t$', '$R_*$', '$c(t^*)$'], rows)


def pi_bounds():
    """atan(1/2) + atan(1/3) = pi/4 by the tangent addition formula."""
    lo, hi = 0, 0
    for n in (2, 3):
        x = Fraction(1, n)
        # 24 terms end on a negative term. The next term bounds the tail.
        lower = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(24))
        lo += 4*lower
        hi += 4*(lower+x**49/49)
    return lo, hi


def cosine_bounds(lo, hi):
    """Rational Taylor sum at a nearby center, then |cos'| <= 1."""
    assert lo <= hi
    x = Fraction(round(10**12*(lo+hi)/2), 10**12)
    value = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(13))
    # Degree 25 Taylor polynomial (the odd coefficient is zero).
    error = abs(x)**26/factorial(26)+max(abs(lo-x), abs(hi-x))
    return value-error, value+error


def check_six_places(observed, lo, hi):
    printed = Fraction(f"{observed:.6f}")
    tol = Fraction(1, 2*10**6)
    if not printed-tol < lo <= hi < printed+tol:
        raise AssertionError(f"No six-place enclosure for {observed:.6f}")


def check_contacts(data):
    """Rational enclosures for the two t*, m* pairs in Section 8.3.

    The search centers come from the saved floats. All tests below use exact
    fractions. The monotonicity and single-maximum proof is in Section 8.3.
    Divide the angles by pi during the contact search, so the sum at
    contact is one. The subsequent angle comparisons use radians.
    """
    pi0, pi1 = pi_bounds()
    radius = Fraction(3, 2)
    half = Fraction(1, 2)
    profiles = {'sym_pol': (Fraction(3, 5), Fraction(3, 5)),
                'asym_pol': (half, Fraction(4, 5))}

    def weight(dist):
        return 1 - (dist/radius)**2

    def angle(amplitude, low_distance, high_distance):
        # Each bump decreases with distance while inside its support.
        assert 0 <= low_distance <= high_distance <= radius
        return (pi0*amplitude*weight(high_distance)**5,
                pi1*amplitude*weight(low_distance)**5)

    def f(dist):
        return dist*weight(dist)**4

    def derivative_bounds(m, d0, d1, A, B):
        # Enclose A f(d-m) - B f(d+m) uniformly in d, with the
        # two factors of f bounded separately by monotonicity.
        x0, x1, y0, y1 = d0-m, d1-m, d0+m, d1+m
        assert 0 < x0 <= x1 < radius and 0 < y0 <= y1 < radius
        return (A*x0*weight(x1)**4 - B*y1*weight(y0)**4,
                A*x1*weight(x0)**4 - B*y0*weight(y1)**4)

    def peak_bounds(d, A, B):
        lo, hi = -d, d
        for _ in range(56):
            m = (lo+hi)/2
            if A*f(d-m) > B*f(d+m):
                lo = m
            else:
                hi = m
        # The first pulse increases in m and the second decreases.
        return (A*weight(d-lo)**5 + B*weight(d+hi)**5,
                A*weight(d-hi)**5 + B*weight(d+lo)**5)

    for name, (A, B) in profiles.items():
        entry = data['sign_checks'][name]
        c = entry['contact']
        t = Fraction(f"{c['t']:.12f}")
        m = Fraction(f"{c['m']:.12f}")
        et, em = Fraction(1, 10**12), Fraction(1, 10**10)
        for center, err, key in [(t, et, 't'), (m, em, 'm')]:
            printed = Fraction(f"{c[key]:.8f}")
            assert abs(center-printed) + err < Fraction(1, 2*10**8)
        d = Fraction(9, 5)-t
        d0, d1 = d-et, d+et
        assert 0 < d0 < d1 < radius/3
        assert peak_bounds(d0, A, B)[0] > 1 > peak_bounds(d1, A, B)[1]
        assert derivative_bounds(m-em, d0, d1, A, B)[0] > 0
        assert derivative_bounds(m+em, d0, d1, A, B)[1] < 0

        # At contact Psi = theta_+ - pi/2, v_1 = cos(theta_+).
        p0, p1 = angle(A, d0-m-em, d1-m+em)
        check_six_places(c['psi'], p0-pi1/2, p1-pi0/2)
        v0, v1 = cosine_bounds(p0, p1)
        check_six_places(c['v1'], v0, v1)

        # In (6.6), a = theta_+' at the maximum, so the coefficient
        # A in that equation equals a sin(theta_+). Here the loop
        # variable A denotes the amplitude of theta_+ divided by pi.
        x0, x1 = d0-m-em, d1-m+em
        slope_lo = 10*pi0*A*x0*weight(x1)**4/radius**2
        slope_hi = 10*pi1*A*x1*weight(x0)**4/radius**2
        cos0, cos1 = cosine_bounds(p0-pi1/2, p1-pi0/2)
        assert 0 < slope_lo <= slope_hi and 0 < cos0 <= cos1
        scale0, scale1 = slope_lo*cos0, slope_hi*cos1
        check_six_places(c['a'], slope_lo, slope_hi)
        check_six_places(c['A'], scale0, scale1)

        # W_-(L) = -cos(theta_-(L)), W_+(R) = cos(theta_+(R)).
        # On both sides the angle increases as s grows from 0 over the
        # tested range, since both positive distances shrink by (M-1)s.
        for sample in entry['samples']:
            shift = (entry['M']-1)*Fraction(str(sample['s']))
            x0, x1 = d0-m-em-shift, d1-m+em-shift
            y0, y1 = d0+m-em-shift, d1+m+em-shift
            assert 0 < x0 < x1 < radius and 0 < y0 < y1 < radius
            plus0, plus1 = cosine_bounds(*angle(A, x0, x1))
            check_six_places(sample['Wplus_right'], plus0, plus1)
            w0, w1 = cosine_bounds(*angle(B, y0, y1))
            check_six_places(sample['Wminus_left'], -w1, -w0)
            # Test the relative signs with the actual margin A(M-2)s.
            h = (entry['M']-2)*Fraction(str(sample['s']))
            left = sample['Wminus_left'] - c['v1']
            right = sample['Wplus_right'] - c['v1']
            margin = c['A']*float(h)
            check_six_places(left, -w1-v1, -w0-v0)
            check_six_places(right, plus0-v1, plus1-v0)
            check_six_places(margin, scale0*h, scale1*h)
            assert -w1-v1 > scale1*h > 0 and plus1-v0 < -scale1*h
            if sample['s'] == 0.001:
                print(f"{name} relative speeds {left:.6f}, {right:.6f}, "
                      f"required margin {margin:.6f}")
                if name == 'asym_pol':
                    claim = json.loads((HERE / 'result.json').read_text())
                    for text in ((HERE / 'solution.md').read_text(),
                                 (HERE / 'README.md').read_text(),
                                 claim['verification']):
                        for value in (c['v1'], sample['Wminus_left'],
                                      sample['Wplus_right'], left, right, margin):
                            assert f"{value:.6f}" in text
            assert B*weight(y1)**5 > half and sample['Wminus_left'] > 0
            if name == 'sym_pol':
                assert A*weight(x1)**5 > half and sample['Wplus_right'] < 0
            else:
                assert A*weight(x0)**5 < half and sample['Wplus_right'] > 0
        print(f"Verified {name} contacts, angles, speeds and signs by rational bounds")


def check_comparisons(data, solution):
    """Recover the changes in Section 8.4 from the raw snapshots."""
    original = sorted(data['posted_dd1'], key=lambda row: row['K'])
    runs = [r for r in data['pl_14var'] if r['mode'] == 'dd1']
    freqs = sorted({r['K'] for r in runs})
    finest = [max((r for r in runs if r['K'] == k), key=lambda r: r['N'])
              for k in freqs]
    assert [(r['K'], r['N']) for r in original] == [(r['K'], r['N']) for r in finest]
    for a, b in zip(original, finest):
        assert a['dt'] == b['dt']
        assert a['snaps']['tstar']['t'] == b['snaps']['tstar']['t']
    posted = [r['snaps']['posted']['drho'] for r in original]
    aligned = [r['snaps']['tstar']['drho'] for r in original]
    revised = [r['snaps']['tstar']['drho'] for r in finest]
    factor = round(posted[-1], 4)/round(posted[0], 4)
    new = revised[-1]/revised[0]
    quarter = (freqs[-1]/freqs[0])**0.25
    last = revised[-1]/revised[-2]
    timing = max(abs(a-b) for a,b in zip(posted, aligned))
    further = max(abs(a-b) for a,b in zip(aligned, revised))
    a, b, c = data['refinement']
    assert a['K'] == b['K'] == c['K'] == freqs[-1] and a['t'] == b['t'] == c['t']
    assert a['dt'] == b['dt'] == 2*c['dt'] and 2*a['N'] == b['N'] == c['N']
    space = abs(a['drho']-b['drho'])
    time = abs(b['drho']-c['drho'])
    assert space < 1e-10
    print(f"dd1 K={freqs} at contact: " + ', '.join(f"{x:.6f}" for x in revised))
    print(f"Factors: posted data {factor:.4f}, aligned and revised {new:.4f}, "
          f"quarter power {quarter:.4f}, last doubling {last:.4f}")
    print(f"Max |changes|: snapshot timing {timing:.8g}, other {further:.8g}")
    print(f"Finest K: spatial difference {space:.3g}, time-step difference {time:.8g}")

    def scientific(x):
        mantissa, exponent = f"{x:.2e}".split("e")
        return mantissa + r"\times10^{" + str(int(exponent)) + "}"

    readme = (HERE / 'README.md').read_text()
    claim = json.loads((HERE / 'result.json').read_text())['verification']
    for value in (factor, new, quarter):
        assert all(f"{value:.4f}" in text for text in [solution, readme, claim])
    for value in revised:
        assert f"{value:.6f}" in claim
    assert f"{last:.4f}" in solution
    for value in (timing, further, time):
        assert scientific(value) in solution.replace(" ", "")


def check_half_steps(data, solution):
    """Match the four half steps to the main grids and check the ratio."""
    extra = json.loads((HERE / "ratio_refinement.json").read_text())
    rows = extra["rows"]
    full = data["review"]["dd1"]
    assert len(rows) == len(full)
    for r, usual in zip(rows, full):
        K, N = usual["K"], usual["N"]
        ref = next(z for z in data["pl_14var"]
                   if z["mode"] == "dd1" and (z["K"], z["N"]) == (K, N))
        assert (r["K"], r["N"]) == (K, N)
        assert r["t_contact"] == ref["snaps"]["tstar"]["t"]
        assert r["main_dt"] == ref["dt"] == 2*r["half_dt"]
        assert r["main"] == ref["snaps"]["tstar"]["drho"]
        assert r["difference"] == r["half"] - r["main"]
        assert f"{r['half']:.6f}" in solution
    assert rows[-1]["half"] == data["refinement"][-1]["drho"]
    ratio = rows[-1]["half"]/rows[0]["half"]
    assert extra["half_factor"] == ratio
    assert extra["main_factor"] == data["review"]["factor_new"]
    assert extra["half_last_doubling"] == rows[-1]["half"]/rows[-2]["half"]
    assert f"{ratio:.5f}" in solution
    assert f"{ratio:.5f}" in (HERE / "README.md").read_text()
    claim = json.loads((HERE / "result.json").read_text())["verification"]
    assert f"{ratio:.5f}" in claim
    print(f"Verified four fixed-grid half steps, endpoint factor {ratio:.5f}")


def check_docs_alignment():
    """Check alignment across the main documentation and claim files in the folder."""
    required_files = ("solution.md", "linearized_bound.md", "README.md", "result.json")
    for name in required_files:
        path = HERE / name
        assert path.is_file() and path.stat().st_size > 0, f"Missing or empty {name}"
        text = path.read_text()
        assert "1608.01826" in text, f"Missing Tricomi citation 1608.01826 in {name}"
        assert "Tricomi" in text, f"Missing Tricomi description in {name}"
    print(f"Verified cross-document alignment and Tricomi citation across {len(required_files)} files")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that all numerical assertions are checked.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--print', action='store_true', dest='show')
    args = parser.parse_args()
    data = json.loads((HERE/'verification_data.json').read_text())
    solution = (HERE/'solution.md').read_text()
    if not args.show:
        check_contacts(data)
        check_comparisons(data, solution)
        check_half_steps(data, solution)
        check_docs_alignment()
    for name, content in build(data):
        if args.show:
            print(content+'\n')
        elif solution.count(content) != 1:
            raise SystemExit(f"A numerical table differs from the data ({name})")
        else:
            print(f"Verified {name} ({len(content.splitlines())-2} rows)")


if __name__ == '__main__':
    main()

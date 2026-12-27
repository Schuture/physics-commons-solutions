#!/usr/bin/env python3
"""Quick independent arithmetic checks of the saved Table 4 calculations.

Uses the standard library only. It does not solve the relaxation problem.
To regenerate the input data run defect_scaling.py, check_defect_crossover.py\nand defect_modes.py.
"""
from pathlib import Path
import json
import math
import statistics

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def read(path):
    def reject(x):
        raise ValueError("non-finite JSON value " + x)
    return json.loads(path.read_text(), parse_constant=reject)


def require(ok, what):
    if not ok:
        raise ValueError(what)


def close(x, y, label, atol=1e-12, rtol=0.):
    require(math.isclose(x, y, abs_tol=atol, rel_tol=rtol), f"{label}: {x} vs {y}")


def check_run(run):
    require(run["ok"], "failed minimization")
    require(math.isfinite(run["E"]) and run["E"] > 0, "unresolved energy")
    require(0 <= run["grad_over_Va"] <= 2e-9, "residual force")


def difference(sample):
    v, i = sample["vacancy"], sample["interstitial"]
    for run in [v, i]:
        check_run(run)
    delta = v["E"] - i["E"]
    close(sample["delta"], delta, "difference", atol=1e-16)
    close(sample["ratio"], v["E"]/i["E"], "ratio")
    return delta


def root(row, stage):
    values = {s['t']: difference(s) for s in row['samples']}
    a, b = row[stage + '_interval']
    da, db = values[a], values[b]
    require(a < b and da < 0 < db, "bracket")
    close(b-a, .005 if stage == "coarse" else .0005, "spacing", 2e-12)
    if stage == "fine":
        close((a+b)/2, row['coarse'], "center of the fine interval")
    # Independent weighted average from the two magnitudes.
    crossing = (a*abs(db) + b*abs(da)) / (abs(da) + abs(db))
    close(crossing, row[stage], f"{stage} crossing")
    return crossing


def fit(roots, sizes):
    """Closed-form straight line, independent of the array least-squares fit."""
    x, y = [1/(M*M) for M in sizes], [roots[M] for M in sizes]
    xm, ym = statistics.mean(x), statistics.mean(y)
    slope = math.fsum((a-xm)*(b-ym) for a,b in zip(x,y))/math.fsum((a-xm)**2 for a in x)
    return ym - slope*xm, slope


def scaling(results, metadata):
    sizes = [16,24,32,48]
    for key, field in [('fixed','fixed_spacing'), ('matched','density_matched')]:
        seq = results[key]
        by_size = {r['M']: r for r in seq['crossings']}
        require(sorted(by_size) == [8,10,16,24,32,48,64], "cell sizes")
        coarse = {m: root(row,'coarse') for m,row in by_size.items()}
        fine = {m: root(row,'fine') for m,row in by_size.items()}
        for typ, y, subset in [('linear',fine,sizes), ('drop16',fine,sizes[1:]),
                               ('coarse',coarse,sizes)]:
            intercept, slope = fit(y,subset)
            recorded = seq['fits'][typ]
            require(recorded['M'] == subset, "fit subset")
            close(intercept, recorded['intercept'], "intercept")
            close(slope, recorded['coefficients'][1], "slope", atol=1e-10)
            err = max(abs(y[m] - intercept - slope/m**2) for m in subset)
            close(err, recorded['max_abs_residual'], "fit residual")
        # Orthogonality of residuals to each fitted polynomial basis function.
        quad = seq['fits']['quadratic']
        a,b,c = quad['coefficients']
        close(quad['intercept'],a,"quadratic intercept")
        for j in range(3):
            close(math.fsum((fine[m]-a-b/m**2-c/m**4)*(256/m**2)**j
                            for m in sizes),0.,"quadratic normal equation")
        a,b = fit(fine,sizes)
        pred = a + b/64**2
        close(pred,seq['prediction_M64'],"prediction")
        close(fine[64]-pred,seq['error_M64'],"prediction error")
        require(abs(fine[64]-pred) < 1.2e-5,"M=64 diagnostic")
        close(metadata['refined_fit_intercepts'][field],round(a,6),"metadata intercept")
        close(metadata['held_out_M64'][field],round(fine[64],6),"metadata M=64")
        close(metadata['d_over_a_estimate'], round(a,3), "reported estimate")
        print(f"{key:7s}  refined fit {a:.8f} {b:+.6f}/M^2    "
              f"M=64 observed {fine[64]:.8f}, predicted {pred:.8f}")


def ratios(rows, metadata):
    by_case = {(r['M'],r['t']):r for r in rows}
    expected = metadata['matched_density_ratios']
    for m in [16,24,32,48]:
        vals = []
        for t in expected['d_over_a']:
            r = by_case[m,t]
            starts = r['interstitial_starts']
            require(set(starts) == {'bridge','split','triangle'}, "seeds")
            for run in [r['vacancy'],*starts.values()]:
                check_run(run)
            low = min(y['E'] for y in starts.values())
            close(starts[r['lowest_start']]['E'],low,"interstitial selection",atol=0)
            value = r['vacancy']['E']/low
            close(value,r['ratio'],"relaxed ratio")
            close(r['frozen_pocket_estimate'],math.exp(-.3*math.pi/(2*t)),
                  "discarded estimate")
            vals.append(round(value,4))
        if m == expected['M']:
            require(vals == expected['E_vac_over_E_int'], "metadata ratios")
        print(f"M={m:<2d}      ratios {vals}")
    require(min(by_case[16,.10]['interstitial_starts']['triangle']
                ['low_eigenvalues_over_Va']) < -2.9, "triangle-start stability check")
    return by_case


def check_numbers(cols, numbers, label):
    require(len(cols) == len(numbers), label + ' column count')
    for col, number in zip(cols, numbers):
        value = float(col)
        mant, _, exp = col.lower().partition('e')
        units = 10**(int(exp or '0') - len(mant.partition('.')[2]))
        close(value, number, label, atol=0.50001*units)

def verify_table(scaling_data, legacy, ratio_data):
    """Check each printed number in the three panels of Table 4."""
    source = (ROOT / 'solution.md').read_text()
    section = source.split('**Table 4.', 1)[1].split('## 5.', 1)[0]
    tables = []
    for block in section.split('\n\n'):
        if block.startswith('| '):
            tables.append([[v.strip(' *`') for v in line.split('|')[1:-1]]
                           for line in block.splitlines()[2:]])
    require(len(tables) == 3, 'Table 4 panel count')
    a, b, c = tables

    require([float(row[0]) for row in a] == [.15,.20,.22,.24,.25,.27,.30,.50],
            'Table 4A samples')
    for row in a:
        r = legacy[float(row[0])]
        check_numbers(row[1:-1], [r[k] for k in ('vac_M8','int_M8','vac_M10',
                                                 'int_M10','v_minus_i_M10')], '4A')
        require(row[-1] == ('Vacancy' if r['v_minus_i_M10'] < 0 else 'Interstitial'),
                'lower energy for M=10')

    sizes = [8,10,16,24,32,48,64]
    require(len(b) == len(sizes)+1, '4B row count')
    for row, m in zip(b, sizes):
        require(m == int(row[0].split()[0]), '4B size')
        expected = [next(r[stage] for r in scaling_data[key]['crossings']
                         if r['M'] == m) for stage in ('coarse','fine')
                    for key in ('fixed','matched')]
        check_numbers(row[1:], expected, '4B roots')
    check_numbers(b[-1][1:], [scaling_data[k]['fits'][stage]['intercept']
                              for stage in ('coarse','linear')
                              for k in ('fixed','matched')], '4B fit')

    require([float(row[0]) for row in c] == [.15,.10,.07,.05], 'Table 4C samples')
    for row in c:
        t = float(row[0])
        r = ratio_data[48,t]
        expected = [ratio_data[m,t]['ratio'] for m in (16,24,32,48)]
        expected.extend([r['vacancy']['E'], r['interstitial_starts'][r['lowest_start']]['E']])
        check_numbers(row[1:], expected, '4C')


def modes(rows, ratios):
    keys = {(m,t,q,matched) for m in (16,48) for q in (-1,1)
            for t in (.227,.15,.10,.07,.05)
            for matched in ((False,True) if t==.227 else (True,))}
    for row in rows:
        m,t,q,d = (row[k] for k in ('M','t','charge','matched'))
        keys.remove((m,t,q,d))
        check_run(row['relaxed'])
        require(0 <= row['residual_lowest'] < 5e-6*row['lowest'],
                'nontranslation mode or eigenpair residual')
        if t != .227:
            r = ratios[m,t]
            seed = r['lowest_start'] if q==1 else 'vacancy'
            require(row['start']==seed, 'Hessian start')
            ref = r['interstitial_starts'][seed] if q==1 else r['vacancy']
            close(row['relaxed']['E'],ref['E'],'mode energy',atol=0.,rtol=1e-9)
    require(not keys, 'missing stability check')
    print(f"Local curvature and eigenpair residual checks agree for {len(rows)} runs.")


def main():
    meta = read(ROOT / 'result.json')['classical_defects']
    scaling_data = read(DATA / 'defect_scaling.json')
    scaling(scaling_data,meta)
    by_case = ratios(read(DATA / 'defect_ratios.json'),meta)
    diagnostics = read(DATA / 'defect_checks.json')
    dense = diagnostics['dense']['cases']
    for r in dense:
        close(r['dense'],r['bond'],"dense check",atol=1e-12)
    for r in diagnostics['cutoff']:
        close(difference(r['standard']),difference(r['extended']),"cutoff",1e-12)
    for r in diagnostics['starts']:
        for k,b in [('vacancy','perturbed_vacancy'), ('triangle','perturbed_bridge')]:
            check_run(r[k])
            check_run(r[b])
            close(r[k]['E'],r[b]['E'],"initial condition",1e-12)
    close(diagnostics['small_t_extended']['ratio'],by_case[16,.05]['ratio'],
          "weak-interaction cutoff",1e-10)
    deriv = diagnostics['derivatives']['differences']
    for k in ('gradient_relative_error','hessian_relative_error'):
        require(min(s[k] for s in deriv) < 1e-8, k)
    legacy = read(DATA / 'defect_crossover_and_c_rpa.json')['defect_crossover']
    original = {r['d_over_a']:r for r in legacy}
    for kind,q,k in [('vacancy',-1,'vac_M10'),('interstitial',1,'int_M10')]:
        ref = next(r['bond'] for r in dense if r['charge']==q and not r['matched'])
        close(ref,original[.24][k],"original M=10 t=0.24",1e-8)
        close(diagnostics['fixed_10_t015'][kind]['E'],original[.15][k],
              "original M=10 t=0.15",1e-8)
    verify_table(scaling_data, original, by_case)
    stability = DATA / 'defect_modes.json'
    if stability.exists():
        modes(read(stability), by_case)
    else:
        print("Optional local curvature checks skipped. Run defect_modes.py to generate them.")
    print("Table 4 arithmetic, metadata, original baseline and diagnostics agree.")


if __name__ == '__main__':
    main()

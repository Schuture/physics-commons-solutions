#!/usr/bin/env python3
"""Check the printed Markdown rows against the regenerated CSV tables."""
from collections import Counter, defaultdict
from csv import DictReader
from pathlib import Path

HERE = Path(__file__).resolve().parent


def table(name):
    with (HERE / 'data' / 'tables' / (name+'.csv')).open() as f:
        return list(DictReader(f))


def row(*fields):
    return '| ' + ' | '.join(map(str, fields)) + ' |'


def expected():
    for model, temperature, span in [('mW', 200, 'S3–S6'), ('ML-mW', 206, 'S4–S8')]:
        for size in (12, 20, 30, 40, 80):
            seeds = {r['phase']: r for r in table('seed_recall')
                     if r['model']==model and r['n']==str(size) and r['state']=='held'}
            ordered = [seeds[p] for p in ('I0','Ic','Ih','I0_on_Ic')]
            hits = [r['Q_hits']+' · '+r['phase_hits'] for r in ordered]
            yield row(model, size, ordered[0]['sites'], *hits)

        for phase, label in [('I0','Ice 0'), ('I0_on_Ic','Ice 0 on Ic')]:
            pair = {r['state']: r for r in table('seed_20_40')
                    if r['model']==model and r['phase']==phase}
            held, free = pair['held'], pair['free']
            yield row(model, label, held['joint_hits']+'/'+held['sites'],
                      held['joint_seed_component_max']+' → '+free['joint_seed_component_max'],
                      free['kept']+'/'+free['bonds'], free['joint_hits']+'/'+free['sites'])

        archive = [r for r in table('snapshots') if r['model']==model]
        keys = ('n','n_inQ_ge1','c0_ge1','c0_ge2','c0_ge4','c0_ge6')
        counts = [sum(int(r[k]) for r in archive) for k in keys]
        yield row(f'{model}, {temperature} K', span, *counts)

    for r in table('corrected_surface'):
        mixed = f"{float(r['iso5_E']):.3f}"
        if float(r['iso5_design_se'] or 0)>0:
            mixed += f" ± {float(r['iso5_design_se']):.3f}"
        yield row(r['model'], r['stage'], r['sampled']+'/'+r['eligible'], r['roots'],
                  r['valid_frames'], mixed, f"{float(r['ring_E']):.3f}")

    groups = defaultdict(dict)
    for r in table('shooting'):
        groups[r['series']][r['inQ_positive']] = r
    for series, label in [('comm16_mw','mW 200 K, 16 shots/start'),
                          ('comm16_mlmw','ML-mW 206 K, 16 shots/start'),
                          ('comm20_mlmw_s8','ML-mW 206 K, S8, 32 shots/start')]:
        a, b = groups[series]['0'], groups[series]['1']
        cells = [f"{r['toB']}/{r['decided']} ({r['starts']}, {r['undec']})" for r in (a,b)]
        yield row(label, a['A']+', '+a['B'], *cells)


if __name__ == '__main__':
    lines = (HERE / 'solution.md').read_text().splitlines()
    published = Counter(line for line in lines if line.startswith(('| mW', '| ML-mW')))
    calculated = Counter(expected())
    if calculated != published:
        raise SystemExit(f'Missing rows {calculated-published}\nExtra rows {published-calculated}')
    print(f'All {sum(published.values())} numerical table rows in solution.md match the CSVs.')

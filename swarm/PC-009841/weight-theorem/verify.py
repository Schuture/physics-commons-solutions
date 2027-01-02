"""Verify the local-weight article against its sibling repaired-theorem package."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ARTICLE = Path(__file__).resolve().parent
DEFAULT_MATERIALS = ARTICLE.parent / 'repaired-theorem'


def run(file, log, skip_time=False):
    output = subprocess.check_output([sys.executable, '-B', file], text=True)
    expected = log.read_text()
    if skip_time:
        output, expected = (a.split('elapsed ')[0] for a in (output, expected))
    if output.splitlines() != expected.splitlines():
        raise ValueError(f'{file.name} differs from {log.name}')
    print(f'{file.name} matches {log.name} | {output.strip().splitlines()[-1]}', flush=True)
    return output


def clean(tex):
    return re.sub(r'\s+', '', re.sub(r'\\(?:tag|label)\{[^}]+\}', '', tex)).replace(r'\qquad',r'\quad')


def displays(tex):
    out = {}
    for block in re.finditer(r'\\begin\{(equation|align)\}(.*?)\\end\{\1\}', tex, re.S):
        body = block[2]
        for label in re.findall(r'\\label\{([^}]+)\}', body):
            out[label] = clean(body)
    return out


def table(tex, marker, first, last):
    return clean(tex.split(marker,1)[1].split(first,1)[1].split(last,1)[0])


def article_checks(tex, md, present):
    anchors = re.findall(r'<a id="(\w+)"></a>', md)
    links = re.findall(r'\]\(#(\w+)\)', md)
    if len(anchors) != len(set(anchors)) or not set(links) <= set(anchors):
        raise ValueError('Markdown navigation error')

    def tags(s):
        return re.findall(r'\\tag\{([^{}]+)\}', s)

    if len(present) != 124 or len(set(tags(tex))) != 124 or tags(tex) != tags(md):
        raise ValueError('Numbering differs')
    entries = re.findall(r'\\theentry\{([^}]+)\}', tex)
    if (set(entries) != {f'{i:02}' for i in range(1,51)} | {'X1','X2'}
            or len(entries) != 52 or entries != re.findall(r'\\record\{([^}]+)\}',tex)
            or entries != re.findall(r'<a id="step([^"]+)"></a>',md)):
        raise ValueError('Ledger and proofs differ')
    earlier = set()
    for key, step in zip(entries, tex.split(r'\theentry{')[1:]):
        dependencies = set(re.findall(r'\\jump\{([^}]+)\}', step))
        if not dependencies <= earlier:
            raise ValueError(f'Forward dependency at {key}')
        if key == '16' and '11' not in dependencies:
            raise ValueError('Entry 16 requires entry 11')
        earlier.add(key)
    if (tex.count(r'\hyperref[step50]{N.4}') != 2
            or md.count('[N.4](#step50)') != 2):
        raise ValueError('N.4 must link to the joint deduction in entry 50')
    print('All 124 tags agree across editions. 52 entries in order. Links passed.', flush=True)


def source_checks(paper, tex, present):
    """Compare with the manuscript only when its TeX sources are available."""
    sources = list(paper.glob('*.tex'))
    if not sources:
        print(f'Skipping paper source comparison (no TeX sources in {paper}).', flush=True)
        return
    original = {}
    for path in sources:
        original.update(displays(path.read_text()))
    restated = {'eq:state', 'eq:w2joint', 'eq:evaluator'}
    if not present.keys() <= original.keys() or not restated <= present.keys():
        raise ValueError('Unexpected source labels')
    changes = [k for k in present if k not in restated and present[k] != original[k]]
    if changes:
        raise ValueError(f'Displays differ from source {changes}')
    for file, marker, first, last in [
        ('sm_info.tex','starting at zero of',r'\begin{pmatrix}',r'\end{pmatrix}'),
        ('sm_transfer.tex','Stage & Status & Choices and dependencies',r'\midrule',r'\bottomrule'),
        ('sm_transfer.tex','Result & Domain and constants & Cost or error',r'\midrule',r'\bottomrule'),
        ('sm_spin.tex','Quantity & Leaves & Max.',r'\\',r'\bottomrule')]:
        rows = table(tex,marker,first,last)
        if not rows or rows != table((paper/file).read_text(),marker,first,last):
            raise ValueError(f'Table differs from {file}')
    print('121 numbered displays match sources after normalizing labels and spacing.')
    print('Restated (1), (N4), (N5). F1 matrix and Tables S4, S5 and S6 passed.', flush=True)


def quick(hardening, verification, study, paper, work):
    article = ARTICLE / 'weight_theorem.tex'
    tex = article.read_text()
    present = displays(tex)
    article_checks(tex, (ARTICLE / 'weight_theorem.md').read_text(), present)
    source_checks(paper, tex, present)

    # Entry 03 reproduces the F1 table. The checker expects a historical filename.
    (work / 'verification').mkdir()
    (work / 'paper').mkdir()
    checker = work / 'verification/check_signs.py'
    shutil.copyfile(verification / checker.name, checker)
    shutil.copyfile(article, work / 'paper/app_info.tex')
    run(checker, verification / 'signs.txt')
    tiling = run(verification / 'check_w8.py', verification / 'w8.txt')
    run(verification / 'check_cells.py', verification / 'cells.txt')
    for name in ('budgets','algebra','approach'):
        run(study / (name+'.py'), study / 'outputs' / (name+'.txt'))
    for folder in ('w5','w1'):
        base = hardening / folder / 'study/code'
        run(base / 'identities.py', base / ('logs' if folder=='w1' else '') / 'identities.txt',
            skip_time=folder=='w1')
    print('Quick checks passed. Stored intervals only. Use --mpfr to recompute bounds.', flush=True)
    return tiling


def replay(verification, study, work, tiling):
    # The driver checks each segment, including all four consecutive parts of group 2.
    # Its PASS counts measure boxes. Only group 3 has two distinct bounds per box.
    groups = re.findall(r'Group (\d+)\s+(\d+) leaves, max depth \d+, (\d+) panels', tiling)
    expected = {int(g): (int(n), int(p)) for g, n, p in groups}
    actual = {}
    command = [sys.executable, '-B', verification / 'replay_mpfr.py', study, '--jobs', '4']
    with subprocess.Popen(command, cwd=work, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            print(line, end='', flush=True)
            if line.startswith('MPFR '):
                group = int(line.split()[-1])
            match = re.fullmatch(r'PASS (\d+) bounds, (\d+) panels', line.strip())
            if match:
                n, p = actual.get(group, (0, 0))
                actual[group] = n + int(match[1]), p + int(match[2])
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, command)
    if actual != expected or set(actual) != {0, 1, 2, 3}:
        raise ValueError(f'Replayed groups {actual} differ from the checked tiling {expected}')
    boxes = sum(n for n, p in actual.values())
    panels = sum(p for n, p in actual.values())
    comparisons = boxes + actual[3][0]
    if (boxes, panels, comparisons) != (33803, 5686959, 33935):
        raise ValueError('Incomplete W8 replay')
    print(f'W8 replay passed: {boxes} boxes, {panels} panels, {comparisons} bound comparisons '
          f'(both partials on {actual[3][0]} corner boxes).', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--materials', type=Path, metavar='DIR', default=DEFAULT_MATERIALS,
                        help='repaired-theorem directory or its materials parent')
    parser.add_argument('--paper', type=Path, metavar='DIR',
                        help='optional manuscript TeX directory (default: repaired-theorem/paper)')
    parser.add_argument('--mpfr', action='store_true', help='recompute every W8 bound')
    parser.add_argument('--lean', action='store_true', help='check the seven Lean files and Finite.lean')
    args = parser.parse_args()
    materials = args.materials.resolve()
    if (materials / 'repaired-theorem').is_dir():
        materials = materials / 'repaired-theorem'
    hardening = materials / '2027-01-01-hardening'
    verification = hardening / 'integration/verification'
    study = hardening / 'w3/study/code'
    legacy = materials / '2026-12-31-repair/repair/lean/Finite.lean'
    paper = args.paper.resolve() if args.paper else materials / 'paper'
    if not verification.is_dir():
        parser.error(f'missing required verification directory: {verification}')
    os.environ.update(PYTHONDONTWRITEBYTECODE='1', MKL_NUM_THREADS='1',
                      OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    with tempfile.TemporaryDirectory(prefix='weight-theorem-') as tmp:
        work = Path(tmp).resolve()
        tiling = quick(hardening, verification, study, paper, work)
        if args.mpfr:
            replay(verification, study, work, tiling)
        if args.lean:
            # Source the supplied driver so Finite.lean uses the same Mathlib.
            subprocess.run(['bash', '-ec', '''
                source "$0"
                echo 'Checking Finite'
                lean -j1 "$1"
                echo 'Finite.lean passed.'
            ''', verification / 'check_lean.sh', legacy], check=True)


if __name__ == '__main__':
    main()

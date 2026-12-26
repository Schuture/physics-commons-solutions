#!/usr/bin/env python3
"""Optional single-threaded replays of blocks from critical square shards.

Default: first block per file. With --dropped: blocks with missing samples.
Pass a compiled nd_su2 executable. The check does not change the archive.
"""
import argparse
import math
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent


def header(path):
    with path.open() as f:
        fields = f.readline().split()[1:]
    return dict(zip(fields[::2], fields[1::2]))


def counts(path):
    with path.open() as f:
        for line in f:
            if line.startswith('BLK_CNT '):
                return list(map(int, line.split()[1:]))
    raise ValueError(f'Block counts missing from {path.name}')


def read_block(path, b):
    values = {}
    with path.open() as f:
        for line in f:
            fields = line.split(maxsplit=3)
            if fields[0] in ('RQ', 'LRQ') and int(fields[2]) == b:
                values[(fields[0], fields[1])] = [float(x) for x in fields[3].split()]
    return values


def ranges(path):
    """The original solver assigns sample s to floor(s * B / N)."""
    h = header(path)
    n, B = int(h['n_samples']), int(h['n_blocks'])
    accepted = counts(path)
    if len(accepted) != B or sum(accepted) + int(h['n_fail']) != n:
        raise ValueError(f'Count mismatch in {path.name}')
    for b, ok in enumerate(accepted):
        start = (b*n + B - 1) // B
        stop = ((b+1)*n + B - 1) // B
        yield b, start, stop - start, ok


def replay(exe, shard, tmp, b, start, n, accepted):
    h = header(shard)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    cmd = [exe, 'run', h['L'], h['pbc_x'], h['W'], h['Ec'], str(n), '1', h['seed'],
           tmp, '16', h['tau']]
    if start:
        cmd.append(str(start))
    subprocess.run(cmd, env=env, check=True, stdout=subprocess.DEVNULL)
    if int(header(tmp).get('sample_start', '0')) != start:
        raise ValueError('Recompile nd_su2.cpp with the sample_start argument')
    expected, actual = read_block(shard, b), read_block(tmp, 0)
    if counts(tmp) != [accepted] or actual.keys() != expected.keys() or len(expected) != 24:
        raise ValueError(f'Block mismatch for {shard.name} at {b}')
    largest = 0.
    entries = 0
    for key, values in expected.items():
        if len(actual[key]) != len(values) or len(values) != 28:
            raise ValueError(f'Moment grid length mismatch in {shard.name} for {key}')
        for a, ref in zip(actual[key], values):
            if not math.isclose(a, ref, rel_tol=1e-7):
                raise ArithmeticError(f'{shard.name} {key}: replay {a} archive {ref}')
            largest = max(largest, abs(a-ref)/abs(ref) if ref else 0.)
            entries += 1
    return entries, largest


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('executable', type=Path)
    ap.add_argument('--only', nargs='+', help='optional subset by shard filename')
    ap.add_argument('--dropped', action='store_true', help='replay all blocks with missing samples')
    args = ap.parse_args()
    files = list((ROOT / 'data').glob('*/sq_L*.dat'))
    if args.only:
        files = [f for f in files if f.name in args.only]
        if len(files) != len(args.only):
            raise ValueError('Expected distinct matching shard filenames')
    files.sort(key=lambda f: (int(header(f)['L']), f.name))
    attempts = accepted = entries = blocks = 0
    if args.dropped:
        print('shard,block,start,attempts,accepted,RQ_LRQ_entries,max_relative_difference',
              flush=True)
    else:
        print('shard,attempts_block0,accepted_block0,RQ_LRQ_entries,max_relative_difference',
              flush=True)
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR', ROOT)) as d:
        for path in files:
            for b, start, n, ok in ranges(path):
                if (args.dropped and ok == n) or (not args.dropped and b != 0):
                    continue
                count, worst = replay(args.executable.resolve(), path, Path(d)/'block.dat',
                                      b, start, n, ok)
                desc = f'{path.name},{b},{start}' if args.dropped else path.name
                print(f'{desc},{n},{ok},{count},{worst:.6g}', flush=True)
                attempts += n
                accepted += ok
                entries += count
                blocks += 1
    if not blocks:
        raise ValueError('No matching blocks')
    noun = 'block' if blocks == 1 else 'blocks'
    print(f'PASS: {blocks} {noun}, {attempts} attempts, {accepted} accepted, '
          f'{entries} RQ/LRQ entries checked')


if __name__ == '__main__':
    main()

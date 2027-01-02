"""Save or extract the small set of physical Haar draws used on the grids."""
from pathlib import Path
from functools import lru_cache
import argparse
import numpy as np

from common import haar


def key(m, rep):
    return f"m{m}_rep{rep}"


@lru_cache(2)
def load(path):
    with np.load(path, allow_pickle=False) as f:
        return {name: f[name] for name in f.files}


def save(path):
    from bench import cases, random
    choices = set((m, i) for name in ("closed", "info", "reference18")
                  for m, a, v, i in cases(name))
    assert len(choices) == 46
    archive = {key(m, i): haar(m, random(0, m, i)) for m, i in sorted(choices)}
    path.parent.mkdir(exist_ok=True, parents=True)
    np.savez(path, **archive)
    print("Wrote", len(archive), "unitaries to", path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=Path(__file__).resolve().parents[1]/"data"/"frames.npz")
    p.add_argument("--generate", action="store_true", help="replace the archive from the grid seeds")
    p.add_argument("--m", type=int, default=6)
    p.add_argument("--rep", type=int, default=0)
    p.add_argument("--out", type=Path, help="write one .npy matrix")
    args = p.parse_args()
    if args.generate:
        save(args.archive)
    if args.out:
        name = key(args.m, args.rep)
        np.save(args.out, load(args.archive)[name], allow_pickle=False)
        print("Wrote", name, "to", args.out)
    if not (args.generate or args.out):
        print(*load(args.archive))

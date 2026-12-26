#!/usr/bin/env python3
"""Shortcuts for the archived sweeps and review runs. All use the same case definitions.

python3 fast_sweep.py partA       # L=1 um discretization series
python3 fast_sweep.py partB       # thin cases and thick baselines
python3 fast_sweep.py partC       # cost series
python3 fast_sweep.py revision    # stride and z tests
python3 fast_sweep.py all         # full rerun including archive (long)
python3 fast_sweep.py summarize   # extract represented .tmp/pc1566 runs

Per-case outputs live in .tmp/pc1566/data, separate from the published data.
"""
import sys
import run_sweep as runner

if __name__ == "__main__":
    stage, *options = sys.argv[1:] or ["revision"]
    if stage == "summarize":
        names = [name for name in runner.GROUPS["all"] if (runner.WORK / (name + "_meta.json")).exists()]
        if not names:
            raise SystemExit("No raw runs under .tmp/pc1566")
        runner.main(["extract", *names, *options])
    elif stage in runner.GROUPS:
        runner.main(["run", stage, *options])
    else:
        runner.main([stage, *options])

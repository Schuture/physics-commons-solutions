"""Convenience entry point for the three coverages of the trimmed Σ29 cell."""
import argparse
from prepare_cells import POTS
from run_plan import starts_for
from search import POOLS, Engine, run_pool, coverage


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pots',nargs='+',default=POTS)
    ap.add_argument('--starts',type=int)
    args = ap.parse_args()
    POOLS.mkdir(exist_ok=True)
    for pot in args.pots:
        engine = Engine(pot)
        for n in reversed(coverage('G6')):
            for branch,m in [('G',n),('L',n//2),('U',n-n//2)]:
                run_pool(engine,'G6',pot,branch,m,args.starts or starts_for("G6",pot,n))
        engine.close()

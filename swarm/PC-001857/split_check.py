#!/usr/bin/env python3
"""Repeat the N=400 first-event ranking under five fixed grouped splits."""
import argparse
from copy import copy
from pathlib import Path

from extract_and_eval import Glass, EVENT, FEATURES, manifest, evaluate, aggregate
import numpy as np
import pandas as pd


def resplit(glass, seed):
    # Only the training and test masks are used by evaluate(). Always start
    # with all configurations, before conditioning on the event outcomes.
    g = copy(glass)
    order = np.random.default_rng(seed).permutation(g.ids)
    g.train = np.isin(g.ids, order[:int(.7*len(order))])
    g.test = ~g.train
    if seed == 101 and not np.array_equal(g.train, glass.train):
        raise ValueError("primary split mismatch")
    return g


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=Path("data"))
    p.add_argument("--out",type=Path,default=Path("."))
    p.add_argument("--cache",type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.cache:
        args.cache.mkdir(parents=True,exist_ok=True)
    glasses=[Glass(args.data,k,row,args.cache) for k,row in manifest().items() if row["N"]=="400"]
    results=[]
    for seed in range(101,106):
        gs=[resplit(g,seed) for g in glasses]
        n_train=sum(int((g.train & g.valid[EVENT]).sum()) for g in gs)
        n_test=sum(int((g.test & g.valid[EVENT]).sum()) for g in gs)
        for group in FEATURES:
            rows,boot=evaluate(gs,gs,EVENT,group)
            for summary in aggregate(rows,boot,"400"):
                results.append(dict(seed=seed,n_train=n_train,n_test=n_test,
                                    **{k:summary[k] for k in ("target","fset","comparison","n_pairs",
                                                               "above_half","auc","auc_cfg","p5")}))
        print("Scored split",seed,n_train,n_test,flush=True)
    table=pd.DataFrame(results)
    print(table[table.comparison=="transfer"].pivot(index="seed",columns="fset",values="auc"))
    table.to_csv(args.out/"split_check.csv",index=False)


if __name__=="__main__":
    main()

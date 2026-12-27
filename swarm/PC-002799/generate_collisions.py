#!/usr/bin/env python3
"""
Generate WallGoCollision 1.1.1 collision tensors for the Z_2 xSM:
  - QCD top-only (top out of equilibrium; gluon and light quarks in equilibrium)
    from matrix_elements/matrixElements.qcd.json (WallGo SingletStandardModel_Z2).
  - QCD+EW (TopL, TopR, W out of equilibrium; light quarks and gluons in equilibrium)
    from matrix_elements/matrixElements.ew.json (WallGo StandardModel).

Usage:
  python3 generate_collisions.py --mode qcd --N 5 7 11 15 --out-root .tmp/collisions
  python3 generate_collisions.py --mode ew --N 5 --out-root .tmp/collisions
"""
import argparse
import math
import os
import pathlib
import time
import WallGoCollision

ME_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "matrix_elements")


def generate_qcd(N, out_dir, gs=math.sqrt(1.48409), calls=50000, max_tries=10, seed=0):
    t0 = time.time()
    md = WallGoCollision.ModelDefinition()
    p = WallGoCollision.ModelParameters()
    p.addOrModifyParameter("gs", gs)
    p.addOrModifyParameter("mq2", gs ** 2 / 6.0)
    p.addOrModifyParameter("mg2", 2.0 * gs ** 2)
    md.defineParameters(p)

    for name, idx, typ, ineq in [
        ("top", 0, WallGoCollision.EParticleType.eFermion, False),
        ("gluon", 1, WallGoCollision.EParticleType.eBoson, True),
        ("light quark", 2, WallGoCollision.EParticleType.eFermion, True),
    ]:
        pt = WallGoCollision.ParticleDescription()
        pt.name = name
        pt.index = idx
        pt.type = typ
        pt.bInEquilibrium = ineq
        pt.bUltrarelativistic = True
        md.defineParticleSpecies(pt)

    model = WallGoCollision.PhysicsModel(md)
    model.loadMatrixElements(os.path.join(ME_DIR, "matrixElements.qcd.json"), False)
    ct = model.createCollisionTensor(int(N))
    opts = WallGoCollision.IntegrationOptions()
    opts.calls = int(calls)
    opts.maxTries = int(max_tries)
    opts.maxIntegrationMomentum = 20
    opts.absoluteErrorGoal = 1e-5
    opts.relativeErrorGoal = 1e-1
    ct.setIntegrationOptions(opts)
    WallGoCollision.setSeed(int(seed))
    res = ct.computeIntegralsAll()
    pathlib.Path(out_dir).mkdir(parents=True, exist_ok=True)
    res.writeToIndividualHDF5(str(out_dir))
    print(f"Generated QCD N={N} in {out_dir} ({time.time() - t0:.1f}s)", flush=True)


def generate_ew(N, out_dir, gs=math.sqrt(1.48409), gw=0.65036, yt=0.9370, calls=50000, max_tries=10, seed=0):
    t0 = time.time()
    md = WallGoCollision.ModelDefinition()
    p = WallGoCollision.ModelParameters()
    p.addOrModifyParameter("gs", gs)
    p.addOrModifyParameter("gw", gw)
    p.addOrModifyParameter("yt", yt)
    p.addOrModifyParameter("mq2", gs ** 2 / 6.0)
    p.addOrModifyParameter("mg2", 2.0 * gs ** 2)
    p.addOrModifyParameter("mw2", 3.0 * gw ** 2 / 5.0)
    p.addOrModifyParameter("ml2", 3.0 * gw ** 2 / 32.0)
    md.defineParameters(p)

    for name, idx, typ, ineq in [
        ("TopL", 0, WallGoCollision.EParticleType.eFermion, False),
        ("TopR", 1, WallGoCollision.EParticleType.eFermion, False),
        ("lightQuark", 2, WallGoCollision.EParticleType.eFermion, True),
        ("Gluon", 3, WallGoCollision.EParticleType.eBoson, True),
        ("W", 4, WallGoCollision.EParticleType.eBoson, False),
    ]:
        pt = WallGoCollision.ParticleDescription()
        pt.name = name
        pt.index = idx
        pt.type = typ
        pt.bInEquilibrium = ineq
        pt.bUltrarelativistic = True
        md.defineParticleSpecies(pt)

    model = WallGoCollision.PhysicsModel(md)
    model.loadMatrixElements(os.path.join(ME_DIR, "matrixElements.ew.json"), False)
    ct = model.createCollisionTensor(int(N))
    opts = WallGoCollision.IntegrationOptions()
    opts.calls = int(calls)
    opts.maxTries = int(max_tries)
    opts.maxIntegrationMomentum = 20
    opts.absoluteErrorGoal = 1e-5
    opts.relativeErrorGoal = 1e-1
    ct.setIntegrationOptions(opts)
    WallGoCollision.setSeed(int(seed))
    res = ct.computeIntegralsAll()
    pathlib.Path(out_dir).mkdir(parents=True, exist_ok=True)
    res.writeToIndividualHDF5(str(out_dir))
    print(f"Generated QCDEW N={N} in {out_dir} ({time.time() - t0:.1f}s)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["qcd", "ew"], default="qcd")
    ap.add_argument("--N", type=int, nargs="+", default=[5, 7, 11])
    ap.add_argument("--out-root", default=".tmp/collisions")
    ap.add_argument("--calls", type=int, default=50000)
    ap.add_argument("--gs", type=float, default=math.sqrt(1.48409))
    ap.add_argument("--gw", type=float, default=0.65036)
    args = ap.parse_args()
    for n in args.N:
        if args.mode == "qcd":
            generate_qcd(n, os.path.join(args.out_root, f"qcd_N{n}"), gs=args.gs, calls=args.calls)
        else:
            generate_ew(n, os.path.join(args.out_root, f"ew_N{n}"), gs=args.gs, gw=args.gw, calls=args.calls)


if __name__ == "__main__":
    main()

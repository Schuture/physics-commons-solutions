"""
Build and cache WallGoCollision 2->2 collision tensors (QCD and EW) in HDF5 format.
Requires NO Mathematica (uses WallGo's shipped matrixElements.{qcd,ew}.json).

Supports explicit IR-screening & thermal-mass variations to quantify the dominant
uncertainty flagged in WallGo (arXiv:2510.27691 Table 3):
  - asymptotic: mg2 = gs^2,     mq2 = gs^2/3   (2510.27691 Eq. 2.2)
  - debye:      mg2 = 2 gs^2,   mq2 = gs^2/6   (WallGo exampleCollisionDefs.py)
  - branchina:  mg2 = gs^2,     mq2 = gs^2/6   (2607.14867 Eq. 2.28)
  - ir_soft:    mg2 = 0.25 gs^2, mq2 = gs^2/6  (soft magnetic-like screening probe)
  - ir_hard:    mg2 = 4.0 gs^2,  mq2 = gs^2/3  (strong screening probe)
"""

from __future__ import annotations

import argparse
import pathlib
import sys
import time

import WallGoCollision

ME_QCD = pathlib.Path(
    ".tmp/src/WallGo/Models/SingletStandardModel_Z2/MatrixElements/matrixElements.qcd.json"
)
ME_EW = pathlib.Path(
    ".tmp/src/WallGo/Models/StandardModel/MatrixElements/matrixElements.ew.json"
)

GS_DEFAULT = 1.2279920495357861
GW_DEFAULT = 2.0 * 80.379 / 246.0
YT_DEFAULT = (2.0**(-0.5)) * GW_DEFAULT * 173.0 / 80.379

QCD_PRESETS = {
    "asymptotic": lambda gs: (gs**2, gs**2 / 3.0),
    "debye":      lambda gs: (2.0 * gs**2, gs**2 / 6.0),
    "branchina":  lambda gs: (gs**2, gs**2 / 6.0),
    "ir_soft":    lambda gs: (0.25 * gs**2, gs**2 / 6.0),
    "ir_mag":     lambda gs: ((gs**2 / (4.0 * 3.141592653589793)) * gs**2, gs**2 / 6.0),
    "ir_hard":    lambda gs: (4.0 * gs**2, gs**2 / 3.0),
    "ir_half":    lambda gs: (0.5 * gs**2, gs**2 / 3.0),
}

EW_PRESETS = {
    "asymptotic": lambda gs, gw: (gs**2, gs**2 / 3.0, (11.0 / 12.0) * gw**2, (3.0 / 32.0) * gw**2),
    "debye":      lambda gs, gw: (2.0 * gs**2, gs**2 / 6.0, (3.0 / 5.0) * gw**2, (3.0 / 32.0) * gw**2),
    "branchina":  lambda gs, gw: (gs**2, gs**2 / 6.0, (11.0 / 12.0) * gw**2, (3.0 / 32.0) * gw**2),
    "ir_soft_w":  lambda gs, gw: (gs**2, gs**2 / 3.0, 0.25 * gw**2, (3.0 / 32.0) * gw**2),
}


def build_qcd(preset: str, N: int, out_dir: pathlib.Path, calls: int, tries: int, seed: int, include_gluon: bool = False, pmax: float = 20.0) -> float:
    out_dir.mkdir(parents=True, exist_ok=True)
    mg2, mq2 = QCD_PRESETS[preset](GS_DEFAULT)
    params = WallGoCollision.ModelParameters()
    params.addOrModifyParameter("gs", GS_DEFAULT)
    params.addOrModifyParameter("mg2", mg2)
    params.addOrModifyParameter("mq2", mq2)

    md = WallGoCollision.ModelDefinition()
    md.defineParameters(params)
    specs = [
        ("Top", 0, WallGoCollision.EParticleType.eFermion, False),
        ("Gluon", 1, WallGoCollision.EParticleType.eBoson, not include_gluon),
        ("Light", 2, WallGoCollision.EParticleType.eFermion, True),
    ]
    for name, idx, ptype, ineq in specs:
        p = WallGoCollision.ParticleDescription()
        p.name = name
        p.index = idx
        p.type = ptype
        p.bInEquilibrium = ineq
        p.bUltrarelativistic = True
        md.defineParticleSpecies(p)

    model = WallGoCollision.PhysicsModel(md)
    assert model.loadMatrixElements(str(ME_QCD)), f"Failed loading {ME_QCD}"
    ct = model.createCollisionTensor(N)
    opts = WallGoCollision.IntegrationOptions()
    opts.calls = calls
    opts.maxTries = tries
    opts.maxIntegrationMomentum = pmax
    opts.absoluteErrorGoal = 1e-8
    opts.relativeErrorGoal = 1e-1
    ct.setIntegrationOptions(opts)
    WallGoCollision.setSeed(seed)

    t0 = time.time()
    res = ct.computeIntegralsAll()
    dt = time.time() - t0
    res.writeToIndividualHDF5(str(out_dir))
    print(f"[QCD {preset:10s} N={N:2d} g_ooE={include_gluon} calls={calls} tries={tries} pmax={pmax}] -> {out_dir} in {dt:.2f}s", flush=True)
    return dt


def build_ew(preset: str, N: int, out_dir: pathlib.Path, calls: int, tries: int, seed: int, pmax: float = 20.0) -> float:
    out_dir.mkdir(parents=True, exist_ok=True)
    mg2, mq2, mw2, ml2 = EW_PRESETS[preset](GS_DEFAULT, GW_DEFAULT)
    params = WallGoCollision.ModelParameters()
    params.addOrModifyParameter("gs", GS_DEFAULT)
    params.addOrModifyParameter("gw", GW_DEFAULT)
    params.addOrModifyParameter("yt", YT_DEFAULT)
    params.addOrModifyParameter("mg2", mg2)
    params.addOrModifyParameter("mq2", mq2)
    params.addOrModifyParameter("mw2", mw2)
    params.addOrModifyParameter("ml2", ml2)
    params.addOrModifyParameter("ms2", 0.5)  # placeholder if referenced

    md = WallGoCollision.ModelDefinition()
    md.defineParameters(params)
    specs = [
        ("TopL", 0, WallGoCollision.EParticleType.eFermion, False),
        ("TopR", 1, WallGoCollision.EParticleType.eFermion, False),
        ("LightQuark", 2, WallGoCollision.EParticleType.eFermion, True),
        ("Gluon", 3, WallGoCollision.EParticleType.eBoson, True),
        ("W", 4, WallGoCollision.EParticleType.eBoson, False),
    ]
    for name, idx, ptype, ineq in specs:
        p = WallGoCollision.ParticleDescription()
        p.name = name
        p.index = idx
        p.type = ptype
        p.bInEquilibrium = ineq
        p.bUltrarelativistic = True
        md.defineParticleSpecies(p)

    model = WallGoCollision.PhysicsModel(md)
    assert model.loadMatrixElements(str(ME_EW)), f"Failed loading {ME_EW}"
    ct = model.createCollisionTensor(N)
    opts = WallGoCollision.IntegrationOptions()
    opts.calls = calls
    opts.maxTries = tries
    opts.maxIntegrationMomentum = pmax
    opts.absoluteErrorGoal = 1e-8
    opts.relativeErrorGoal = 1e-1
    ct.setIntegrationOptions(opts)
    WallGoCollision.setSeed(seed)

    t0 = time.time()
    res = ct.computeIntegralsAll()
    dt = time.time() - t0
    res.writeToIndividualHDF5(str(out_dir))
    print(f"[EW  {preset:10s} N={N:2d} calls={calls} tries={tries} pmax={pmax}] -> {out_dir} in {dt:.2f}s", flush=True)
    return dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["qcd", "ew"], default="qcd")
    ap.add_argument("--preset", required=True)
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--calls", type=int, default=10000)
    ap.add_argument("--tries", type=int, default=10)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--pmax", type=float, default=20.0)
    ap.add_argument("--include-gluon", action="store_true")
    args = ap.parse_args()
    out_dir = pathlib.Path(args.out)
    if args.mode == "qcd":
        build_qcd(args.preset, args.N, out_dir, args.calls, args.tries, args.seed, args.include_gluon, args.pmax)
    else:
        build_ew(args.preset, args.N, out_dir, args.calls, args.tries, args.seed, args.pmax)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Cycle-resolved isothermal re-integration of cd_sim.cpp with SciPy LSODA.

The only C++ dependency is the existing reaction network via review_rhs.cpp.
Each rectangular segment is a separate solve in local time. Use one CPU.
"""
import os
for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[env] = "1"

import argparse
import csv
import ctypes as C
from dataclasses import dataclass
from pathlib import Path
import sys
import warnings

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
STATES = DATA / "states"
KAVG = 4.2e-8
WIDTH = 1e-6
BASE_GRID = (24, 24, 8, 12)  # I,V,He in mixed, V in mixed. Eight pure He bins.
BINDINGS = {"noHe": (0., 2.30), "dft": (8.8, 2.30), "xol": (8.8, -1.)}
AUX = ["tail_NI","tail_MI","tail_NV","tail_MV","tail_NHV","tail_HeHV","tail_VHV",
       "S_I","S_V","S_He","R_IV","Inj_I","Inj_V","Inj_He","TM"]
DELAYS = (0., 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.5)

@dataclass(frozen=True)
class Case:
    kind: str
    T: int = 573
    f: float = 1.
    duration: int = 200
    rtol: float = 1e-7
    atol: float = 0.1
    grid: tuple = BASE_GRID
    prefix: str = ""
    options: str = ""

    @property
    def name(self):
        return f"{self.prefix}{self.kind}_T{self.T}_f{self.f:g}"

    @property
    def params(self):
        he, eb = BINDINGS[self.kind]
        ni,nv,nh,nm = self.grid
        return (f"T0={self.T} he_appm_dpa={he} Eb_He1V1={eb} "
                f"N_I={ni} N_V={nv} N_He={nh} N_VH={nm} {self.options}").strip()

    @property
    def columns(self):
        ni,nv,nh,nm = self.grid
        return ([f"I{i+1}" for i in range(ni)] + [f"V{i+1}" for i in range(nv)] +
                [f"He{i+1}" for i in range(8)] +
                [f"He{i+1}V{j+1}" for i in range(nh) for j in range(nm)] + AUX)

def library():
    api = C.CDLL(str(ROOT / "review_rhs.so"))
    api.make_model.argtypes = [C.c_char_p]
    api.make_model.restype = C.c_void_p
    api.model_size.argtypes = [C.c_void_p]
    api.model_size.restype = C.c_int
    api.free_model.argtypes = [C.c_void_p]
    api.free_model.restype = None
    for func in (api.rhs, api.jac):
        func.argtypes = [C.c_void_p, C.c_double, C.c_void_p, C.c_void_p]
        func.restype = None
    return api

class Model:
    def __init__(self, case):
        self.case = case
        self.api = library()
        self.model = self.api.make_model(case.params.encode())
        self.n = self.api.model_size(self.model)
        assert self.n == len(case.columns)
        import numpy as np
        self.dy = np.empty(self.n)
        self.J = np.empty((self.n, self.n))

    def close(self):
        self.api.free_model(self.model)
        self.model = None

    def rhs(self, y, t, K):
        self.api.rhs(self.model, K, y.ctypes.data, self.dy.ctypes.data)
        return self.dy

    def jac(self, y, t, K):
        self.api.jac(self.model, K, y.ctypes.data, self.J.ctypes.data)
        return self.J

    def segment(self, y, K, times):
        import numpy as np
        from scipy.integrate import odeint, ODEintWarning
        with warnings.catch_warnings():
            warnings.simplefilter("error", ODEintWarning)
            states, info = odeint(self.rhs, y, times, args=(K,), Dfun=self.jac,
                                  tcrit=[times[-1]], mxstep=50000, full_output=True,
                                  rtol=self.case.rtol, atol=self.case.atol)
        if info["message"] != "Integration successful." or not np.all(np.isfinite(states)):
            raise RuntimeError((self.case, info["message"]))
        if states.min() < -10*self.case.atol:
            raise ValueError(f"{self.case.name}: negative density {states.min()}")
        return states, info["nst"]

def run(case, reuse=False):
    import numpy as np
    STATES.mkdir(exist_ok=True)
    path = STATES / (case.name + ".csv")
    model = Model(case)
    period = 1.0 / case.f
    off = period - WIDTH
    nshots = round(case.duration * case.f)
    assert off > 0 and abs(nshots * period - case.duration) < 1e-10
    checkpoints = {1, nshots}
    if case.f == 1.:
        checkpoints.update({10, 100, 199, 200, 999})
        if case.T == 573 and case.prefix == "" and case.kind in ("dft", "xol"):
            checkpoints.update({25, 26, 89, 90, 212, 213, 301, 302})
    meta = ["T0","kind","f","rtol","atol","pulsed","cycle","delay_s","t_end",
            "dpa","n_steps","n_exact","n_macro","min_y"]
    print("Integrating", case.name, nshots, "shots", flush=True)
    try:
        part = path.with_suffix(".part")
        tmp = path.with_suffix(".tmp")
        history = []
        if reuse and part.is_file():
            with part.open() as saved:
                for row in csv.reader(saved):
                    if len(row) == len(meta)+model.n and row[5] == '1':
                        assert row[:5] == list(map(str,[case.T, case.kind, case.f, case.rtol, case.atol]))
                        history.append(row)
            while history and not np.isclose(float(history[-1][7]),off,rtol=1e-13,atol=0):
                history.pop()
        with tmp.open("w", newline="") as handle:
            w = csv.writer(handle, lineterminator="\n")
            w.writerow(meta + case.columns)
            def save(y, p, i, delay, t, steps, low):
                dose = KAVG * i * period
                w.writerow([case.T,case.kind,case.f,case.rtol,case.atol,p,i,delay,t,dose,
                            steps, i if p else 0,0,low] + [format(v, ".17g") for v in y])

            # A continuous reference for each sampled whole-shot dose.
            # Independent integrations prevent any dependence on the output schedule.
            zero = np.zeros(model.n)
            for i in sorted(k for k in checkpoints if k <= nshots):
                t = i * period
                yc, ns = model.segment(zero, KAVG, [0., t])
                save(yc[-1], 0, i, "", t, ns[-1], yc.min())
            y = zero
            steps = 0
            low = 0.
            start = 1
            if history:
                w.writerows(history)
                last = history[-1]
                start = int(last[6])+1
                steps = int(last[10])
                low = float(last[13])
                y = np.array(last[len(meta):], dtype=float)
                print("Continuing at cycle", start, flush=True)
            handle.flush()
            tmp.replace(part)
            for i in range(start, nshots+1):
                on, ns = model.segment(y, KAVG * period / WIDTH, [0., WIDTH])
                steps += ns[-1]
                low = min(low, on.min())
                # Delay zero is the trailing edge, after the entire shot dose.
                delays = [0., off]
                if i == 200 and case.f == 1. and case.T == 573:
                    delays = [d for d in DELAYS if d < off] + [off]
                after, ns = model.segment(on[-1], 0., delays)
                low = min(low, after.min())
                if i in checkpoints or i % 20 == 0:
                    for d, state, m in zip(delays, after, [0, *ns]):
                        t = i*period if d == off else (i-1)*period + WIDTH + d
                        save(state, 1, i, d, t, steps+m, low)
                    handle.flush()
                y = after[-1]
                steps += ns[-1]
                if i % 20 == 0:
                    print(case.name, i, "of", nshots, "steps", steps, flush=True)
        # Only the named checkpoints are published. Intermediate snapshots
        # allow restart without changing the state (17 significant digits).
        with part.open() as inp, tmp.open("w", newline="") as output:
            writer = csv.writer(output, lineterminator="\n")
            reader = csv.reader(inp)
            writer.writerow(next(reader))
            for row in reader:
                if int(row[6]) in checkpoints and int(row[6]) <= nshots:
                    writer.writerow(row[:len(meta)] +
                                    [format(float(x), ".15g") for x in row[len(meta):]])
        tmp.replace(path)
        part.unlink()
    finally:
        model.close()

CORE = [Case("noHe",duration=1000), Case("dft",duration=1000), Case("xol",duration=1000)]
OTHER_T = [Case("dft",T=773,rtol=1e-6,atol=1.), Case("dft",T=373,rtol=1e-6,atol=1.)]
FREQ = [Case("dft",f=f,rtol=1e-5,atol=10.) for f in (0.1,0.5,2,5)]
CHECKS = [Case("noHe",prefix="loose_",rtol=1e-5,atol=10.),
          Case("dft",prefix="loose_",duration=1000,rtol=1e-5,atol=10.),
          Case("xol",prefix="loose_",duration=1000,rtol=1e-5,atol=10.)]
GRIDS = [Case("noHe",prefix="larger_",grid=(32,32,8,16),rtol=1e-5,atol=10.),
         Case("dft",prefix="larger_",duration=1000,grid=(32,32,8,16),rtol=1e-5,atol=10.),
         Case("xol",prefix="larger_",duration=1000,grid=(32,32,8,16),rtol=1e-5,atol=10.),
         Case("dft",prefix="he12_",grid=(32,32,12,16),rtol=1e-5,atol=10.),
         Case("xol",prefix="he12_",grid=(32,32,12,16),rtol=1e-5,atol=10.)]
ABLATIONS = ([Case(k,prefix="noVcl_",rtol=1e-6,atol=1.,options="f_V_cl=0") for k in BINDINGS] +
             [Case(k,prefix="immobV24_",rtol=1e-6,atol=1.,options="mobile_V24=0") for k in BINDINGS])
EB_SCAN_VALS = (1.10, 1.25, 1.35, 1.45, 1.55, 1.65, 1.80, 2.00, 5.00)
BINDING_SCAN = [Case("dft",prefix=f"eb{int(round(eb*100))}_",rtol=1e-6,atol=1.,
                     options=f"Eb_He1V1={eb:g}") for eb in EB_SCAN_VALS]
GROUPS = {"core": CORE, "temperatures": OTHER_T, "frequency": FREQ,
          "checks": CHECKS, "grids": GRIDS, "ablations": ABLATIONS,
          "binding_scan": BINDING_SCAN}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("groups", nargs="*", default=["core"])
    parser.add_argument("--reuse", action="store_true", help="skip previously completed cases")
    args = parser.parse_args()
    by_name = {case.name: case for group in GROUPS.values() for case in group}
    for group in args.groups:
        if group in GROUPS:
            cases = GROUPS[group]
        elif group in by_name:
            cases = [by_name[group]]
        else:
            sys.exit("Unknown case or group " + group)
        for case in cases:
            if not args.reuse or not (STATES / (case.name+".csv")).exists():
                run(case, reuse=args.reuse)

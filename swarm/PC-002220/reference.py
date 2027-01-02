#!/usr/bin/env python3
"""Independent coordinate checks on bulk, seed, and replay examples.

No engine code. Rebuild rings by deleting each center, the Ice-I test via
the Legendre addition theorem, and Q12 using SciPy spherical harmonics.
Run after analyze_ice0.py. Requires NumPy, SciPy >= 1.15.
"""
import argparse
from collections import deque
from itertools import combinations
import io
import os
import zipfile

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.special import sph_harm_y

import analyze_ice0 as A


def largest(mask, near):
    """All distance edges; ties go to the component with lowest site ID."""
    allowed = set(np.flatnonzero(mask).tolist())
    result = set()
    for first in np.flatnonzero(mask).tolist():
        if first not in allowed:
            continue
        found, todo = set(), [first]
        allowed.remove(first)
        while todo:
            u = todo.pop()
            found.add(u)
            remaining = near[u] & allowed
            allowed -= remaining
            todo.extend(remaining)
        if len(found) > len(result):
            result = found
    return result


def ring_lengths(i, shell, graph):
    lengths = []
    for a, start in enumerate(shell[:-1]):
        targets = set(shell[a+1:])
        # Distances under six suffice for the two exact signatures and iso5.
        dist = {i: -1, start: 0}
        q = deque([start])
        while q and targets:
            u = q.popleft()
            if dist[u] >= 5:
                continue
            for v in graph[u]:
                if v not in dist:
                    dist[v] = dist[u]+1
                    targets.discard(v)
                    q.append(v)
        lengths.extend(dist.get(v, 97)+2 for v in shell[a+1:])
    return sorted(lengths)


def _raw_features(raw):
    f = io.BytesIO(raw)
    N, *side = [float(x) for x in f.readline().split()]
    pos = np.loadtxt(f)
    N = int(N)
    A.check(pos.shape == (N, 3), "invalid coordinate file")
    side = np.asarray(side)
    dr = pos[None,:,:]-pos[:,None,:]
    dr -= side*np.rint(dr/side)
    dx, dy, dz = dr.transpose(2,0,1)
    r = np.sqrt(dx*dx+dy*dy+dz*dz)
    np.fill_diagonal(r, np.inf)
    idx = np.argsort(r, axis=1, kind="stable")[:, :16]
    row = np.arange(N)[:,None]
    radius = r[row,idx]
    u = dr[row,idx] / radius[:,:,None]
    near = [set(np.flatnonzero(a<3.5).tolist()) for a in r]
    shell = [js[ds<3.5].tolist() for js,ds in zip(idx[:,:4],radius[:,:4])]
    graph = [set(a) for a in shell]
    for i in range(N):
        for j in shell[i]:
            graph[j].add(i)
    v = u[:,:4,:]
    tetra = 1 - .375*sum(((v[:,a]*v[:,b]).sum(axis=1)+1/3)**2
                         for a,b in combinations(range(4), 2))
    ring, mixed = np.zeros((2,N),dtype=bool)
    for i in range(N):
        if len(shell[i])==4 and tetra[i]>=0:
            lengths = ring_lengths(i,shell[i],graph)
            ring[i] = lengths in ([5,5,5,5,6,6], [5,5,5,6,6,7])
            mixed[i] = not ring[i] and 5 in lengths
    use = radius<6.2
    theta = np.arccos(np.clip(u[:,:,2],-1,1))
    phi = np.arctan2(u[:,:,1], u[:,:,0])
    y = sph_harm_y(12,np.arange(-12,13),theta[:,:,None],phi[:,:,None])
    q = (y*use[:,:,None]).sum(axis=1)/np.maximum(1,use.sum(axis=1))[:,None]
    vec = q+(q[idx]*use[:,:,None]).sum(axis=1)
    vec /= np.maximum(np.linalg.norm(vec,axis=1,keepdims=True),1.e-20)
    dot = (vec[:,None,:].conj()*vec[idx]).real.sum(axis=2)
    return N, idx, radius, u, near, tetra, ring, mixed, use, dot


def recompute(raw, n, support=0):
    N, idx, radius, u, near, tetra, ring, mixed, use, dot = _raw_features(raw)

    # P3 form of normalized sum_m q_3m(i) q_3m(j)*.
    def kernel(d):
        return (d*(5*d*d-3)/2).sum(axis=(-1,-2))
    v = u[:,:4,:]
    norms = np.sqrt(np.maximum(0,kernel(v @ v.swapaxes(1,2))))
    norms[radius[:,3]>=3.5] = 0
    pair = kernel(v[:,None,:,:] @ v[idx[:,:4]].swapaxes(-1,-2))
    den = norms[:,None]*norms[idx[:,:4]]
    cor = np.divide(pair, den, out=np.full_like(pair,np.inf), where=den>1e-12)
    stag = np.sum(cor<=-.80,axis=1)
    ecl = np.sum((cor>=-.35)&(cor<=.25),axis=1)
    ic, ih = (stag==4), (stag==3)&(ecl==1)
    core = largest(ic|ih,near)
    shell_I = set().union(*(near[i] for i in core)) - core
    outside = set(range(N)) - core - shell_I

    orient = (np.sum(dot>.75,axis=1)>=13) & use.all(axis=1)
    joint = orient & ring
    qmax = largest(orient, near)
    check = {}
    for k,mask in {"N":np.ones(N,bool), "iso5":mixed, "ring":ring,
                   "qt08":ring & (tetra>=.8), "q12":joint}.items():
        flags = set(np.flatnonzero(mask).tolist())
        check[k]=len(flags)
        check[k+"_core"]=len(flags & core)
        check[k+"_shell"]=len(flags & shell_I)
        check[k+"_outside"]=len(flags & outside)
    check["Qmax"] = len(qmax)
    check["c0"] = len(largest(joint,near))
    if n:
        seed = set(range(n))
        for name,mask in [("hit_Q",orient),("hit_Ic",ic),("hit_Ih",ih),
                          ("hit_ring",ring),("hit_I0Q",joint)]:
            check[name] = int(mask[:n].sum())
        check["hit_Imax"] = len(core & seed)
        check["hit_Qmax"] = len(qmax & seed)
        for name,mask in [("cc_I0Q",joint),("cc_Q",orient),("cc_I",ic|ih)]:
            check[name] = len(largest(mask[:n],near))
        part = slice(n, n+support)
        check["anchor_Q"] = int(orient[part].sum())
        check["anchor_I"] = int((ic|ih)[part].sum())
        check["anchor_Imax"] = len(core & set(range(n,n+support)))
    # Diagnostic subset illustrating the old veto, never used in E.
    subset = sum(not any(ring[j] for j in near[i]) for i in np.flatnonzero(mixed))
    return check, subset


def verify(raw, target, n, key, model):
    data, subset = recompute(raw,n,target.get("m",0))
    for k,v in data.items():
        A.check(v==target[k], f"{key} {k} independent {v}, engine {target[k]}")
    return dict(model=model, key=key, counts_checked=len(data),
                core=data["N_core"], shell=data["N_shell"], mixed_total=data["iso5"],
                mixed_core=data["iso5_core"], mixed_shell=data["iso5_shell"],
                mixed_outside=data["iso5_outside"], no_exact_neighbor_subset=subset,
                ratio=A.frame_E(data,"iso5",1000))


def bath_check(report):
    """A diagnostic for the old asymmetric veto, using only plain liquids."""
    rows = []
    for model in A.SYSTEMS:
        keys = {r["key"] for r in A.read_csv("controls/seed_frames.csv")
                if r["state"]=="bath" and r["model"]==model}
        baths = [r for r in report if r["key"] in keys]
        A.check(len(baths)==len(keys)==3,"bath check missing configurations")
        rows.append(dict(model=model, baths=len(baths),
                         mean_mixed=A.mean(r["mixed_total"] for r in baths),
                         mean_no_exact_neighbor=A.mean(r["no_exact_neighbor_subset"] for r in baths)))
    A.save_csv("bath_mask_comparison",rows)


def seed_diagnostics():
    """Depth decomposition and (S_ij, q12_nconn_min) trade-off on stored controls."""
    rows = [r for r in A.read_csv("controls/seed_frames.csv") if r["state"] in ("bath", "held")]
    depth_acc = {}
    cache = []
    with zipfile.ZipFile(A.DATA/"controls"/"xyz.zip") as archive:
        for r in rows:
            _, idx, _, _, near, _, ring, _, use, dot = _raw_features(archive.read(r["key"]+".xyz"))
            all16 = use.all(axis=1)
            n = r["n"]
            if r["state"] == "held" and r["phase"] in ("I0", "I0_on_Ic"):
                depth = [-1]*n
                q = deque()
                for i in range(n):
                    if any(j >= n for j in near[i]):
                        depth[i] = 0
                        q.append(i)
                while q:
                    u0 = q.popleft()
                    for v0 in near[u0]:
                        if v0 < n and depth[v0] == -1:
                            depth[v0] = depth[u0] + 1
                            q.append(v0)
                qf = (np.sum(dot > .75, axis=1) >= 13) & all16
                jf = qf & ring
                nn16_tgt = np.sum(idx[:n] < n, axis=1)
                for i in range(n):
                    d = min(depth[i], 2)
                    key = (r["model"], r["phase"], n, d)
                    st = depth_acc.setdefault(key, [0, 0, 0, 0, 0])
                    st[0] += 1; st[1] += int(ring[i]); st[2] += int(qf[i])
                    st[3] += int(jf[i]); st[4] += int(nn16_tgt[i])
            if r["state"] == "bath" or (r["state"] == "held" and n in (20, 30, 40)):
                cache.append((r, ring, dot, all16, near))
    depth_rows = []
    for model in A.SYSTEMS:
        for phase in ("I0", "I0_on_Ic"):
            for n in (12, 20, 30, 40, 80):
                for d, dlab in [(0, "surface"), (1, "subsurface"), (2, "interior")]:
                    st = depth_acc.get((model, phase, n, d))
                    if st:
                        depth_rows.append(dict(
                            model=model, phase=phase, n=n, depth=dlab, sites=st[0],
                            mean_nn16_in_target=st[4]/st[0], ring_hits=st[1],
                            Q_hits=st[2], joint_hits=st[3]))
    A.save_csv("seed_depth", depth_rows)
    sweep_rows = []
    for model in A.SYSTEMS:
        for s_thr in (0.75, 0.70, 0.65):
            for qmin in (13, 12, 11, 10):
                b_qmax, b_i0q = [], 0
                counts = {"I0": 0, "I0_on_Ic": 0, "Ic": 0, "Ih": 0}
                i0_cc4 = 0
                for r, ring, dot, all16, near in cache:
                    if r["model"] != model:
                        continue
                    qf = (np.sum(dot > s_thr, axis=1) >= qmin) & all16
                    jf = qf & ring
                    if r["state"] == "bath":
                        b_qmax.append(len(largest(qf, near)))
                        b_i0q += int(jf.sum())
                    else:
                        n = r["n"]
                        counts[r["phase"]] += int(jf[:n].sum())
                        if r["phase"] == "I0" and len(largest(jf[:n], near)) >= 4:
                            i0_cc4 += 1
                sweep_rows.append(dict(
                    model=model, S_ij_min=s_thr, q12_nconn_min=qmin,
                    bath_mean_Qmax=A.mean(b_qmax), bath_joint_hits=b_i0q,
                    I0_target_hits=counts["I0"], I0_cc_ge4=i0_cc4,
                    cap_target_hits=counts["I0_on_Ic"],
                    Ic_target_hits=counts["Ic"], Ih_target_hits=counts["Ih"]))
    A.save_csv("seed_threshold_sweep", sweep_rows)
    print("Seed depth and threshold diagnostics saved for", len(rows), "held/bath frames")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="check all control frames")
    parser.add_argument("--controls-only", action="store_true",
                        help="check all stored controls, independently of the replay")
    parser.add_argument("--diagnostics", action="store_true",
                        help="compute depth decomposition and Q12 threshold sweep on stored controls")
    args = parser.parse_args()
    if args.diagnostics:
        seed_diagnostics()
        return
    report = []
    with zipfile.ZipFile(A.DATA/"controls"/"xyz.zip") as archive:
        for r in A.read_csv("controls/seed_frames.csv"):
            if args.all or args.controls_only or r["state"]=="bath" or (r["rep"]==0 and r["n"]==30):
                raw = archive.read(r["key"]+".xyz")
                report.append(verify(raw,r,r["n"],r["key"],r["model"]))
    bath_check(report)
    if args.controls_only:
        A.save_csv("control_mask_check",report)
        print("Independent coordinate checks passed on",len(report),"control frames")
        return
    for model,m in A.SYSTEMS.items():
        folder = A.DATA/"replay"/m["prefix"]
        def key(r):
            return r["stage"],r["trial"],r["obs"]
        index = {key(r):r for r in A.read_csv(folder/"frames.csv")}
        for item in A.read_csv(folder/"examples.csv"):
            p = folder/f"example_s{item['stage']}.xyz"
            label = "stage%d_trial%d_obs%d" % key(item)
            report.append(verify(p.read_bytes(),index[key(item)],0,label,model))
    A.save_csv("mask_check_all" if args.all else "mask_check",report)
    print("Independent coordinate checks passed on",len(report),"frames")


if __name__ == "__main__":
    main()

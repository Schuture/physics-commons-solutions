#!/usr/bin/env python3
"""Constructive check of close packing, applied only AFTER sampling.

Find short integer supercell maps and test the registered molecular sites.
A failed heuristic fit gives no exclusion. A successful fit has an explicit
matrix and sites that can be checked with --verify without doing the search.
All coordinate and cell vectors are rows.
"""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
from summarize_all import repeat_input
from structure import neighbors, site_type

HERE = Path(__file__).resolve().parent


# Integer multiples of 1/12 of each direct vector represent all three bases.
OFFSETS = {
    'fcc': [(0,0,0)],  # plus integer translations with even coordinate sum
    'hcp': [(0,0,0), (4,4,6)],
    # Four layers A C A B, with the next A translated to C.
    # Subtract the lateral part of k/4 of c from the registry in each layer.
    'mixed': [(0,0,0), (6,6,3), (8,8,6), (10,10,9)],
}


def basis(kind, v):
    d = (v*np.sqrt(2.))**(1/3)
    if kind == 'fcc':
        # Face-centered lattice in units of half the conventional cell edge
        return np.eye(3)*d/np.sqrt(2.)
    if kind in ('hcp','mixed'):
        c = len(OFFSETS[kind])*np.sqrt(2/3)
        h = d*np.array([[1, 0, 0], [.5, np.sqrt(.75), 0], [0, 0, c]])
        if kind == 'mixed':
            h[2] += (2/3)*(h[0]+h[1])
        return h
    raise ValueError(kind)


def metric_candidates(h, n, kind, strain):
    """Try row lengths compatible with the chosen strain window, up to point symmetry."""
    a = basis(kind, np.linalg.det(h)/n)
    det = 2*n if kind == 'fcc' else n//len(OFFSETS[kind])
    lengths = np.linalg.norm(h, axis=1)
    limit = np.ceil(np.linalg.norm(np.linalg.inv(a), axis=0)*max(lengths)*np.exp(strain)).astype(int)
    rows = np.array(list(itertools.product(*(range(-k, k+1) for k in limit))))
    if kind == 'fcc':
        rows = rows[rows.sum(axis=1) % 2 == 0]
    length = np.linalg.norm(rows @ a, axis=1)
    possible = [rows[(length >= l*np.exp(-strain)) & (length <= l*np.exp(strain))] for l in lengths]
    first, second, third = possible
    # FCC permits a signed permutation. For HCP use the hexagonal wedge.
    mask = (first[:,0] >= first[:,1]) & (first[:,1] >= 0) & (first[:,2] >= 0)
    if kind == 'fcc':
        mask &= first[:,1] >= first[:,2]
    upper = np.exp(2*strain)-1
    g = h @ h.T
    mats = []
    for r in first[mask]:
        def compatible(y, j):
            return np.abs((y @ a) @ (r @ a)-g[0,j]) <= upper*lengths[0]*lengths[j]
        b = second[compatible(second, 1)]
        c = third[compatible(third, 2)]
        if not len(b) or not len(c):
            continue
        keep = np.abs((b @ a) @ (c @ a).T-g[1,2]) <= upper*lengths[1]*lengths[2]
        j,k = np.nonzero(keep & (np.abs(np.cross(r, b) @ c.T) == det))
        if len(j):
            mats.append(np.stack((np.broadcast_to(r, (len(j), 3)), b[j], c[k]), axis=1))
    if not mats:
        return []
    ms = np.concatenate(mats)
    # Choose right-handed period matrices. Actual assignments are tested below.
    ms[np.linalg.det(ms)<0,:,2] *= -1
    stretch = np.linalg.svd(np.linalg.inv(h) @ (ms @ a), compute_uv=False)
    errors = np.max(np.abs(np.log(stretch)), axis=1)
    return [(errors[i], ms[i]) for i in np.argsort(errors, kind='stable') if errors[i] <= strain]


def multiplicity(m, s12):
    # s12 is integer site index times twelve. Distinct indices are tested modulo
    # the rows of M using its integer adjugate, including all PBC images.
    det = round(np.linalg.det(m))
    adj = np.rint(det*np.linalg.inv(m)).astype(int)
    return len(np.unique((s12 @ adj) % (12*det), axis=0))


def fit_matrix(h, x, m, kind):
    """Register to the first center and subtract the optimum common translation.

    Nearest-index rounding only proposes site assignments. Each assignment
    must be a bijection. Try each possible origin for the basis.
    """
    z = x @ np.linalg.solve(h, m)
    offsets = np.array(OFFSETS[kind])
    step = np.linalg.solve(m, h)
    best = None
    for origin in offsets:
        t = z[0] - origin/12
        for _ in range(3):
            target = z - t
            base = np.rint(target[:,None,:] - offsets[None,:,:]/12).astype(int)
            s12 = 12*base + offsets[None,:,:]
            dist = np.linalg.norm((target[:,None,:] - s12/12) @ step, axis=2)
            if kind == 'fcc' and np.any(base.sum(axis=2)%2):
                break
            sites = s12[np.arange(len(z)), np.argmin(dist, axis=1)]
            t = (z - sites/12).mean(axis=0)
            residual = np.linalg.norm((z - t - sites/12) @ step, axis=1)
            rms = np.sqrt(np.mean(residual**2))
            if multiplicity(m, sites) != len(x):
                continue
            if best is None or rms < best['rms_A']:
                best = dict(lattice=kind, matrix=m.tolist(), sites_times_12=sites.tolist(),
                            translation=t.tolist(), rms_A=float(rms), max_A=float(residual.max()))
    return best


def find_fit(h, x, kind, strain=.12):
    if len(x) % len(OFFSETS[kind]):
        return None
    best = None
    d = (np.sqrt(2.)*np.linalg.det(h)/len(x))**(1/3)
    for e, m in metric_candidates(h, len(x), kind, strain):
        if best and e >= best[0]:
            break
        trial = fit_matrix(h, x, m, kind)
        if trial is None:
            continue
        cost = np.hypot(e, trial['rms_A']/d)
        if best is None or cost < best[0]:
            trial['max_log_strain'] = float(e)
            best = cost, trial
    return None if best is None else best[1]


def verify_fit(h, x, match):
    """Check periodicity, cardinality, registration and strain independently."""
    m = np.array(match['matrix'])
    sites = np.array(match['sites_times_12'])
    t = np.array(match['translation'])
    n = len(x)
    kind = match['lattice']
    if m.dtype.kind != 'i' or sites.dtype.kind != 'i' or sites.shape != (n,3):
        raise ValueError('noninteger map or wrong size')
    if kind == 'fcc':
        if (np.any(m.sum(axis=1)%2) or np.any(sites%12) or np.any((sites//12).sum(axis=1)%2)
                or round(np.linalg.det(m)) != 2*n):
            raise ValueError('invalid FCC sites')
    elif kind in ('hcp', 'mixed'):
        if (len(OFFSETS[kind])*round(np.linalg.det(m)) != n or
                not all(tuple(r%12) in OFFSETS[kind] for r in sites)):
            raise ValueError('invalid hexagonal sites')
    else:
        raise ValueError(kind)
    if multiplicity(m, sites) != n:
        raise ValueError('duplicated periodic site')
    rot = np.linalg.solve(m @ basis(kind, np.linalg.det(h)/n), h)
    e = np.abs(np.log(np.linalg.svd(rot, compute_uv=False))).max()
    predicted = (sites/12+t) @ np.linalg.inv(m) @ h
    if kind == 'mixed':
        # The layer index changes by multiples of four under any supercell shift.
        tag = np.array(['hcp','hcp','fcc','fcc'])[(sites[:,2] % 12)//3]
        ideal = (sites/12+t) @ basis(kind, np.linalg.det(h)/n)
        for cell, centers in ((m @ basis(kind, np.linalg.det(h)/n), ideal), (h, x)):
            cut = 1.2*(np.sqrt(2.)*np.linalg.det(cell)/n)**(1/3)
            observed = [site_type(v, cut) for v in neighbors(cell, centers, cut)]
            if not np.array_equal(observed, tag):
                raise ValueError('mixed packing does not reproduce all layer labels')
    err = np.linalg.norm(x - predicted, axis=1)
    np.testing.assert_allclose([e, np.sqrt(np.mean(err**2)), err.max()],
                               [match['max_log_strain'], match['rms_A'], match['max_A']],
                               atol=1e-9, rtol=0, equal_nan=False)


def get_geometry(record, field):
    return np.array(record[field+'_cell']), np.array(record[field+'_centers'])


def assignments(d, name, field):
    # For the original tiled records, search the small input cell first,
    # then certify the corresponding major-cell assignment on ALL molecules.
    reduced = repeat_input(d, name)
    h, x = get_geometry(d, field)
    result = []
    for k in ('fcc','hcp'):
        if field=='input' and reduced is not None:
            base, pos, reps = reduced
            small = find_fit(base, pos, k, .30)
            if small is None:
                continue
            m = np.diag(reps) @ np.array(small['matrix'])
            fit = fit_matrix(h, x, m, k)
            if fit is not None:
                fit['max_log_strain'] = small['max_log_strain']
        else:
            fit = find_fit(h,x,k)
        if fit is not None:
            result.append(fit)
    # Explicit post hoc hypothesis from the layer counts, not a search prior.
    if name == 'q_r0' and field == 'ti':
        m = np.array([[3,0,0],[-2,1,1],[2,-4,0]])
        match = fit_matrix(h, x, m, 'mixed')
        if match is not None:
            a = basis('mixed', np.linalg.det(h)/len(x))
            stretch = np.linalg.svd(np.linalg.solve(m @ a, h), compute_uv=False)
            match['max_log_strain'] = float(np.abs(np.log(stretch)).max())
            try:
                verify_fit(h, x, match)
            except ValueError:
                pass  # An independent trajectory can adopt different stacking.
            else:
                result.append(match)
    return result


def check_examples():
    """Nonorthogonal period choices in both lattices with imposed origin shift."""
    for kind, m, expect in [('fcc', [[2,0,0],[0,2,0],[0,0,2]],4),
                            ('hcp', [[2,0,0],[-1,2,0],[0,0,1]],8)]:
        m = np.array(m)
        a = basis(kind, 49.)
        h = m @ a
        sites = []
        for v in itertools.product(range(-3,4),repeat=3):
            if kind=='fcc' and sum(v)%2:
                continue
            offsets = np.array(OFFSETS[kind])/12
            for b in offsets:
                f = (np.array(v)+b) @ np.linalg.inv(m)
                if np.all(f>=-1e-8) and np.all(f<1.-1e-8):
                    sites.append(f)
        if len(sites) != expect:
            raise ValueError('test setup error')
        h[1,0] += .1
        x = (np.array(sites)+[.16,.04,.37]) @ h
        match = find_fit(h, x, kind)
        if match is None or match['rms_A'] > 1.e-8:
            raise ValueError('could not recover example')
        verify_fit(h, x, match)
        print(f'PASS, {kind} ideal basis in a sheared cell, {len(x)} sites')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder', type=Path, nargs='?', default=HERE/'runs')
    p.add_argument('--write', type=Path)
    p.add_argument('--verify', type=Path, help='verify saved assignments instead of searching')
    p.add_argument('--names', nargs='+')
    args = p.parse_args()
    check_examples()
    fits = json.loads(args.verify.read_text()) if args.verify else {}
    for path in sorted(args.folder.glob('*.json')):
        name = path.stem
        if args.names and name not in args.names:
            continue
        d = json.loads(path.read_text())
        if 'ti_cell' not in d:
            continue
        if not args.verify:
            fits[name] = {}
        for field in ('input','ti'):
            h, x = get_geometry(d, field)
            if not args.verify:
                fits[name][field] = assignments(d, name, field)
            if not fits[name][field]:
                print(name, field, 'no assignment reported')
            for fit in fits[name][field]:
                verify_fit(h, x, fit)
                print(f"{name:12s} {field:5s} {fit['lattice']}   log strain {fit['max_log_strain']:.5f}"
                      f"   site RMS {fit['rms_A']:.5f} A   max {fit['max_A']:.5f} A   {fit['matrix']}")
    if args.write:
        args.write.write_text(json.dumps(fits,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()

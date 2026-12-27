"""Numerical sensitivity of selected fits and extra weak-field samples.

The mesh check only uses the branch within +/-0.1 eV. The extra 800 nm
samples use the full gap search. Neither changes the fixed scoring grid.
"""
import numpy as np

from line_sbe import batched, setting
from analysis_revision import fit, write_csv, dump, weights
from run_revision import shifts

POINTS = [(1600, 45, .005), (1600, 45, .007), (1300, 45, .008),
          (1030, 0, .015), (1600, 0, .009), (1600, 45, .006),
          (1300, 45, .007), (1030, 45, .007), (1030, 45, .008),
          (2000, 45, .006), (2000, 45, .007)]
MESHES = [(64,128), (128,128), (256,128), (256,256), (512,256), (256,512)]


WEAK_FIELDS = [.0045, .0055, .0065, .00725, .0075, .00775, .0078, .00785,
               .00786, .00787, .00788, .00789, .0079, .00795, .0085]


def weak_sample(field, nk, spc):
    r = setting(800, 45, field)
    x = shifts(10)
    p, t = batched(r, x, np.full_like(x, 2.), nk=nk, spc=spc)
    m = t[3:,:,3]
    full = t[0]
    undr = t[3+int(np.argmin(abs(x)))]
    item = dict(point=r, Nk=nk, spc=spc, fit_full=fit(full, m, x),
                fit_undr=fit(undr, m, x), pop_end=p)
    if field in (.00786, .00787):
        for name, spec in [('full',full), ('undr',undr)]:
            mask = weights(spec)[0]
            q, A, B, _ = spec.T
            item['cuts_'+name] = dict(q=q.astype(int).tolist(), retained=mask.tolist(),
                                      B_over_peak=(B/B.max()).tolist(),
                                      B_over_A=(B/(A+1.e-30)).tolist())
    return item


def weak_800():
    # The regular sub-0.009 fields leave fewer than two retained orders
    # in at least one channel at 800 nm on the 64-point mesh. On the
    # 256-point mesh the first resolved pair fails. Sample the mask change.
    out = [weak_sample(.0085, 64, 128)]
    for field in WEAK_FIELDS:
        out.append(weak_sample(field, 256, 256))
    dump('weak_800', out)


def mismatch_example():
    """Repeat the review's undressed example on the finer propagation mesh."""
    r = setting(1030, 0, .009)
    x = shifts(10)
    times = [2., 1.8, 2.2]
    _, t = batched(r, np.tile(x, len(times)), np.repeat(times, len(x)), nk=256, spc=256)
    obs = t[3+int(np.argmin(abs(x)))]
    phases = t[3:,:,3].reshape(len(times),len(x),-1)
    fits = [dict(template_fs=tt, **fit(obs, phase, x)) for tt, phase in zip(times,phases)]
    print('T2 mesh check', fits, flush=True)
    dump('t2_mesh_check', dict(point=r, Nk=256, spc=256, data_fs=2., fits=fits,
                               shifts_eV=x.tolist(), obs=obs.tolist(), phases=phases.tolist()))


def competing_fits():
    """Resolve the separated adiabatic minima at one new 45-degree sample."""
    r = setting(1030, 45, .007)
    x = np.arange(-160,321)/400.
    _, t = batched(r, x, np.full_like(x, 2.), nk=256, spc=256)
    models = t[3:,:,3]
    fits = []
    for stride in [8,4,2,1]:
        full, ad = [fit(obs, models[::stride], x[::stride]) for obs in t[:2]]
        fits.append(dict(step_eV=stride/400., full=full, adiabatic=ad))
        print('Gap spacing', stride/400., 'full', full['dP'], 'adiabatic', ad['dP'])
    dump('competing_fits', dict(point=r, Nk=256, spc=256, data_fs=2., fits=fits,
                                shifts_eV=x.tolist(), obs=t[:2].tolist(), phases=models.tolist()))


def main(points=POINTS, previous=()):
    out = list(previous)
    for lam, angle, field in points:
        r = setting(lam, angle, field)
        for nk, spc in MESHES:
            h = .0025 if (nk, spc) == (256, 256) else .005
            n = round(.1/h)
            grid = np.arange(-n, n+1)*h
            _, tables = batched(r, grid, np.full_like(grid, 2.), nk=nk, spc=spc)
            for step in ([.010,.005,.0025] if h < .005 else [.010,.005]):
                s = round(step/h)
                m = tables[3::s,:,3]
                f = fit(tables[0], m, grid[::s])
                u = fit(tables[3+n], m, grid[::s])
                assert f['state'] in ('fail','pass') and u['state']=='pass'
                item = dict(lam_nm=lam, phi_deg=angle, F0=field, Nk=nk, spc=spc,
                            step_eV=step, n_full=f['n'], n_undr=u['n'], dP_eV=f['dP'],
                            sigma_eV=f['sigma'], z=f['z'], state=f['state'], slip=f['slip'])
                out.append(item)
                print(lam, angle, field, nk, spc, step, f"{f['dP']:+.6f} / {f['sigma']:.6f}", f['state'], flush=True)
        write_csv('convergence', out)


if __name__ == '__main__':
    weak_800()
    mismatch_example()
    competing_fits()
    main()

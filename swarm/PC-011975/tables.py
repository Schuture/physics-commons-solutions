"""Regenerate and check the quantitative tables in the revised sections."""
import argparse
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def read(stem):
    return json.loads((ROOT / 'data' / (stem+'.json')).read_text())


def table(header, rows):
    def line(vals):
        return '| '+' | '.join(map(str,vals))+' |'
    return '\n'.join([line(header), line([':---']+['---:']*(len(header)-1))]+[line(r) for r in rows])


def short(r):
    return 'RD' if r['tgr_param']=='df_220' else '−1PN'


def reviewed(r):
    return r['K_splines']==12 and (
        short(r)=='−1PN' and r['mult_sig']==30 or
        short(r)=='RD' and r['T_days']==2 and r['mult_sig']==50)


def results(rows):
    return table(['Test','Days','$K$','$m$','Band / peak','$z$ GF','$z$ Fixed','$z$ AE','$z$ PP',
                  '$e$ GF','$e$ Fixed'],[
        [short(r),r['T_days'],r['K_splines'],r['mult_sig'],
         f"{r['psd_ratio_band']:.2f} / {r['psd_ratio_max']:.2f}",
         *(f"{r['z_'+s]:.2f}" for s in ['GF','allS_fixedPSD','allS_fixedPSD_noT','PP_fixedPSD']),
         *(f"{r['error_sigma_'+s]:+.2f}" for s in ['GF','allS_fixedPSD'])]
        for r in rows])


def decomposition(rows):
    return table(['Test','Days','$m$','$w$','$d$','Loss'],[
        [short(r),r['T_days'],r['mult_sig'],f"{r['sig_ratio_PSD_loss']:.4f}",
         f"{r['shift_fixed_minus_GF_sigma_fixed']:+.3f}",f"{1-r['z_ratio_allS_vs_GF']:.1%}"]
        for r in sorted(filter(reviewed,rows),key=lambda r:r['mult_sig'])])


def replay(rows):
    old = read('old_psd_check')
    assert set(old)==set(r['id'] for r in rows if reviewed(r))
    data = []
    for ident,t in old.items():
        r = next(r for r in rows if r['id']==ident)
        data.append([short(r),r['T_days'],r['mult_sig'],
                     *(f"{t[k]['z']:.2f} ({t[k]['error_sigma']:+.2f})"
                       for k in ['five_step','five_step_injected','refit']),
                     f"{t['refit']['delta_loglike']:+.3f}",f"{t['GR_gain_logpost']:+.3f}"])
    return table(['Test','Days','$m$','GR start $z$ ($e$)','Injection $z$ ($e$)','Refit $z$ ($e$)',
                  r'$\Delta\log L$',r'$\Delta\log p_{\rm GR}$'],data)


def convergence(audits):
    rows = []
    for key,title in [('GR','GR'),('GF','GF'),('fixed','Fixed'),('noT','AE'),('PP','PP')]:
        records = [a[key] for a in audits.values()]
        n_primary = sum(set(t['primary_starts'])<=set(t['agree']) for t in records)
        n_any = sum(len(t['agree'])>=3 for t in records)
        # Agreement within the top group uses the objective that was optimized.
        rows.append([title,len(records),sum(len(t['starts']) for t in records),n_primary,n_any,
                     f"{max(t['delta_logpost_agree'] for t in records):.2g}",
                     '—' if key=='GR' else f"{max(t['delta_z_agree'] for t in records):.2g}",
                     f"{max(t['score_norm'] for t in records):.2g}"])
    return table(['Fit','Cases','Trials','All initial','≥3 total','Max log spread',
                  'Max $z$ spread','Max selected score'],rows)


def flags():
    b = read('relocation_8sig')['summary']
    rows = []
    for key,title in [('pp','PP'),('joint','Joint')]:
        lo,hi = b[key+'_wilson95_gt_3']
        n = b[key+'_n_gt_3']
        rows.append([title,f"{b[key+'_z_mean']:.3f}",f"{b[key+'_z_std']:.3f}",
                     f"{n}/{b['n_real']}",f"{n/b['n_real']:.1%}",f"{lo:.1%}–{hi:.1%}"])
    return table(['Test on #2','Mean $z$','Sample SD','Flags','Fraction','95% Wilson interval'],rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--write',action='store_true',help='update tables in solution.md')
    args = ap.parse_args()
    path = ROOT/'solution.md'
    old = path.read_text()
    rows = read('expC')['rows']
    assert len(rows)==22
    out = old
    for name,body in [('flags',flags()),('C',results(rows)),('decomposition',decomposition(rows)),
                      ('replay',replay(rows)),('convergence',convergence(read('expC_fits')))]:
        start,end = f'<!-- begin {name} -->',f'<!-- end {name} -->'
        out,n = re.subn(start+'.*?'+end,lambda _: start+'\n'+body+'\n'+end,out,flags=re.S)
        assert n==1,name
    if args.write:
        path.write_text(out)
        print('Updated tables in solution.md')
    elif out!=old:
        raise SystemExit('Refit tables differ. Run python3 tables.py --write and inspect the changes.')
    else:
        print('Refit tables agree with saved results.')


if __name__=='__main__':
    main()

"""Replay the exploratory GR sky search used to generate sky_seeds.json.

The ten-day trials are independent of the bank of short-segment coordinates.
For the early five-day trial use only the three initial starts. In this
way the search can be reconstructed without presupposing any improvement
from the additional sky seeds. No likelihood or noise data are transferred.
"""
import json
import numpy as np
import experiment_c as c


def run():
    fits = json.loads((c.DATA/'expC_fits.json').read_text())
    stored = json.loads((c.DATA/'sky_seeds.json').read_text())
    out = {}
    def trial(days,m,source,x,old_days,limit,key='df_220'):
        case = (days,key,12,m)
        ident = c.name(case)
        d,f,df,nom,src,*_ = c.generate(case)
        prob = c.Problem(d,f,df,src,noise=c.NoiseProfile(f,12))
        start = np.array(x,dtype=float)
        start[[4,15]] += (days-old_days)*.7*86400
        ans = prob.fit(start,maxiter=limit,tol=4.e-4)
        record = ans.summary(gr=True,vectors=True)
        record['x0'] = start.tolist()
        record['delta_logpost'] = record['logpost']-fits[ident]['GR']['logpost']
        out.setdefault(ident,{})[source] = record
        print(ident,source,record['delta_logpost'],flush=True)
        return record

    # Two independent initial catalogs for each long GR fit.
    prev = fits['10d_df_220_K12_15sig']['GR']
    for m in [30,50]:
        g = fits[f'5d_df_220_K12_{m}sig']['GR']
        early = max((g['starts'][k] for k in g['primary_starts']),key=lambda t:t['logpost'])
        one = trial(10,m,'5d',early['x'],5,160)
        two = trial(10,m,'weaker',prev['x'],10,160)
        prev = max([one,two],key=lambda t:t['logpost'])

    # Transfer the long-segment solutions back to the two shorter grids.
    # Store the actual starts in a separate rounded bank for exact replay
    # of the main experiment across changes in floating-point libraries.
    for days in [2,5]:
        for m in [15,30,50]:
            source = prev if m==50 else fits[f'10d_df_220_K12_{m}sig']['GR']
            record = trial(days,m,'10d',source['x'],10,175)
            x = stored[f'{days}d_df_220_K12_{m}sig']
            print('Difference from rounded seed',max(abs(np.array(record['x'])-x)),flush=True)
    for days,m,old,amp in [(5,50,2,30),(5,30,2,30),(2,15,5,15),(5,15,2,15),
                            (2,30,2,15),(2,50,2,15),(5,30,5,15),(5,50,5,15),
                            (10,30,2,30),(10,50,2,30),(10,15,5,15)]:
        tag = f'{old}d_df_220_K12_{amp}sig'
        trial(days,m,tag,stored[tag],old,230)

    for days,m in [(2,30),(5,30),(10,30),(2,50),(5,50)]:
        x = fits['10d_dphi_m2_K12_50sig']['GR']['x']
        trial(days,m,'10d_50',x,10,210,'dphi_m2')
    x = out['5d_dphi_m2_K12_50sig']['10d_50']['x']
    for days,m in [(2,50),(5,30),(2,30),(10,30)]:
        trial(days,m,'5d_50',x,5,210,'dphi_m2')
    c.write_json(c.DATA/'gr_continuation.json',out)


if __name__=='__main__':
    run()

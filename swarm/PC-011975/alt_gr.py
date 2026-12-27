"""Independent GR likelihood check from the alternative joint-test sky branch."""
import json
import numpy as np
import relocation as b
from refit import Problem

def run(resume=True):
    data = json.loads((b.DATA/'relocation_8sig.json').read_text())
    path = b.DATA/'gr_sky.json'
    rows = json.loads(path.read_text()) if resume and path.exists() else {}
    f,df,src,psd,sig,*_ = b.make_case()
    h = b.signals(f,src,8*sig)
    for r in data['records']:
        seed = r['seed']
        key = str(seed)
        if key in rows and rows[key]['reference_logpost']==r['GR']['logpost']:
            continue
        n = b.lm.generate_noise_aet(np.random.default_rng(seed),*psd,df)
        prob = Problem(h+n,f,df,src)
        x = prob.pack()
        x[11:22] = r['joint']['starts']['sky_offset']['x0'][12:23]
        a = prob.fit(x,maxiter=100,tol=4.e-4)
        t = a.summary(gr=True,vectors=True)
        delta = -a.obj-r['GR']['logpost']
        t.update(x0=x.tolist(),reference_logpost=r['GR']['logpost'],delta=delta)
        print(seed,delta,t['score_norm'],t['iterations'],flush=True)
        rows[key] = t
        b.write_json(path,rows)

if __name__=='__main__':
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--resume',action='store_true')
    run(ap.parse_args().resume)

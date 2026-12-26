"""Tighten the one posted clean reference with a large residual force.

Preserve the archived Fe coordinates for the search and the comparison
with the original. Quantify the sensitivity of W0 and delta W separately.
"""
import csv
import numpy as np
from prepare_cells import DATA,cellfile
from relaxation import Engine,minimize,finish_cartesian
from recheck_energies import single_points
from validate_stgb import EV_A2_TO_JM2 as C

def main():
    with np.load(cellfile('G6','kumar')) as c:
        box,x,e0,es=c['box'],c['G'],float(c['eG']),float(c['eL']+c['eU'])
        cut=float(c['z'])
    engine=Engine('kumar')
    engine.setup(x,len(x),box)
    e,ff=engine.evaluate(x)
    assert abs(e-e0)<1e-6
    f=float(abs(ff).max())
    a=C/np.prod(box[:2])
    rows=[]
    def record(step):
        rows.append(dict(stage=step,n_fe=len(x),E_eV=e,max_component_eVA=f,
               W0_Jm2=(es-e)*a,W0_change_Jm2=(e0-e)*a,
               deltaW_change_Jm2=(e-e0)*a,lower_Fe=int(sum(x[:,2]<cut))))
        print(step,e,f,(e-e0)*a,flush=True)
    record('posted_reference')
    for i in range(14):
        e,x,f,nev,nit=minimize(engine,x,len(x),box,tol=5e-5,limit=40)
        record('preconditioned_'+str(i+1))
        if f<=5e-5 or nit==0:
            break
    if f>1e-4:
        for i in range(4):
            e,x,f,nc=finish_cartesian(engine,x,len(x),box,attempt=i)
            record('cartesian_'+str(i+1))
            if f<=1e-4:
                break
    engine.close()
    l,run0=single_points('kumar')
    e2,f2=run0(box,x,len(x))
    l.close()
    assert abs(e2-e)<1.e-6 and abs(f2-f)<1.e-5
    np.savez_compressed(DATA/'clean_kumar_G6_check.npz',G=x,eG=e,box=box,force=f)
    with (DATA/'clean_kumar_G6_check.csv').open('w',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

if __name__=='__main__':
    main()

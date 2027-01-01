"""Run the embedded proof checks and data-processing self-test, offline."""
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("The tests require assertions (omit -O).")
sys.dont_write_bytecode=True
import folds as f
import forecast as g
import readout as lab
import camera_bins as cam
import camera_witness as w
import pair_test as pairs
import tilt_table as tilt
import pair_readout
import phase_checks
import network_checks
import thermal_checks
import qualify
import drift
import recovery
import angular_checks
import cutoff_checks
import sector_checks
import ring_gram
import airy_bound
import square_test
import pulse_test
import affine_test
import holdoff
import source_check
import disk_modes
import disk_readout


def make_counts(folder=None):
    """Nearest integers to nominal means, not measured or simulated data."""
    sign=1
    target=[g.avg(p,sign) for p in f.P[1:]]
    assert target[0]==target[2]==0
    assert 3*(g.avg(f.P[4],1)-g.avg(f.P[4],-1))==Q(315,256)
    def record(name,labels,rows):
        if folder is not None:
            assert not (folder/name).exists(), "Choose an empty output directory."
            with open(folder/name,"x",encoding="utf-8") as out:
                for k,row in zip(labels,rows):
                    print(k,*row,sep=",",file=out)
    estimates=[]
    for global_reset in [False,True]:
        pp = g.correlated()[0] if global_reset else f.resp()
        data=[[round(g.avg(p,sign)*g.n0/3) for p in pp]]
        data.extend([round(f.ev(p,u)*n/3) for p in pp]
                    for u,n in zip(f.nodes,f.n_ref))
        y,v = lab.mode_values(data,global_reset)
        estimates.append(v)
        assert f.vnorm2(f.sub(y,target))<Q(1,10**6)
        if not global_reset:
            yy,_,fallback=f.readout(data)
            assert not fallback and f.vnorm2(f.sub(yy,target))<Q(1,10**6)
            assert f.readout([[0]*8 for _ in range(6)])[2]
        record("reset.csv" if global_reset else "local.csv",
               ["scene","+1","+0.7","0","-0.7","-1"],data)
    pp=cam.estimator()[0]
    data=[[round(g.N*(g.avg(p,sign)/2+g.tap_noise)) for p in pp],
          [round(g.N*g.tap_noise)]*len(pp)]
    y,v=lab.camera_values(data)
    assert f.vnorm2(f.sub(y,target))<Q(1,10**5)
    record("camera.csv",["scene","shutter"],data)
    assert Q("37.70")<v/estimates[0]<Q("37.75")
    assert Q("7.62")<estimates[1]/estimates[0]<Q("7.65")
    print("nearest-mean and fallback readout tests passed (not data)")


def run():
    assert w.camera_lower()==33555147448
    print("nominal response (decimal figures for orientation)")
    f.describe(f.resp())
    print("simultaneous tolerance box")
    f.certify()
    drift.check()
    _,_,_,_,_,_,v,b=cam.estimator()
    assert b<Q(5151,10**6)**2 and v<630340964
    assert ceil(v/(Q(1,100)-b))==63201769093
    assert cam.err<Q(1451,10**23)
    print("ideal binned control bias upper",float(f.sqrt_up(b)))
    print("ideal binned control sufficient incident photons",ceil(v/(Q(1,100)-b)))
    g.show()
    recovery.check()
    pairs.check()
    tilt.check()
    phase_checks.check()
    network_checks.check()
    thermal_checks.check()
    angular_checks.check()
    cutoff_checks.check()
    sector_checks.check()
    ring_gram.check()
    assert airy_bound.check()>=110498154573
    square_test.check()
    pulse_test.check()
    affine_test.check()
    holdoff.check()
    source_check.check()
    disk_modes.check()
    disk_readout.test()
    qualify.check()
    pair_readout.test()
    make_counts()
    print("PASS")


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--example":
        folder=Path(sys.argv[2])
        folder.mkdir(exist_ok=True,parents=True)
        make_counts(folder)
    elif len(sys.argv)==1:
        run()
    else:
        raise SystemExit("usage: reproduce.py [--example EMPTY_DIR]")

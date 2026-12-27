"""Four-functionals check on the whole closed rectangle of #6652."""
import json
from fractions import Fraction as F
from pathlib import Path
from radial import require
from targets import verify_alpha

RECT=tuple(map(F,['.5095','.526','1.26','1.48']))
LIMITS=tuple(map(F,['.97','1.19','.5','2.4']))


def coarse():
    data=json.loads(Path(__file__).with_name('coarse.json').read_text())
    require(tuple(map(F,data['box']))==RECT and tuple(map(F,data['bounds']))==LIMITS,'coarse claim')
    for mode in ('slo','sup','elo','eup'):
        counts=verify_alpha(RECT,mode,LIMITS,data['params'],data['certs'][mode])
        print('coarse',mode,counts,'PASS',flush=True)
    print('PASS  0.97 < lambda_sse < 1.19     0.5 < lambda_eee < 2.4')


if __name__=='__main__':
    coarse()

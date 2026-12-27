"""Replay the local tests, compare outputs, and optionally rerun the exact proof.

No files in submission/ are changed. Run from any directory. All scratch
space is under .tmp at the top of the experiment.
"""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from os import environ
import sys

if not __debug__: raise RuntimeError("Enable Python assertions")
base=Path(__file__).resolve().parent
tmp=base.parent/'.tmp'
tmp.mkdir(parents=True,exist_ok=True)
env=environ.copy()
env.update({x:'1' for x in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS',
                             'NUMEXPR_NUM_THREADS','MKL_NUM_THREADS']})
env.pop('PYTHONOPTIMIZE',None)
env['TMPDIR']=str(tmp)
env['PYTHONDONTWRITEBYTECODE']='1'
def test(source,output=None,*,strict=False):
    if output is None: output=source.with_suffix('.txt')
    path=base/source
    p=run([sys.executable,'-B',path.name],cwd=path.parent,env=env,capture_output=True)
    ok=p.stdout==(base/output).read_bytes()
    print(source,'matched' if ok else 'output differs','exit',p.returncode,flush=True)
    if not ok or p.returncode:
        print(p.stdout.decode(errors='replace'),flush=True)
        print(p.stderr.decode(errors='replace'),file=sys.stderr,flush=True)
        p.check_returncode()
        if strict: raise RuntimeError("Expected exact match")
    return int(not ok)
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--exact',action='store_true',help='verify all rational witnesses and the independent identities')
    parser.add_argument('--tests',action='store_true',help='finite and numerical tests from the text')
    parser.add_argument('--explore',action='store_true',help='also run the old model calculations and the two long graph searches')
    parser.add_argument('--strict',action='store_true',help='require byte-for-byte matches even for floating point tests')
    args=parser.parse_args()
    num=0
    if args.exact:
        for file in ('check_positive','audit'):
            test(Path('bootstrap')/(file+'.py'),strict=True)
    if args.tests or (not args.exact and not args.explore):
        for file in sorted((base/'tests').glob('*.py'))+[base/'bootstrap/radial_test.py']:
            num+=test(file.relative_to(base),strict=args.strict)
    if args.explore:
        for file in sorted((base/'tests/explore').glob('*.py')):
            num+=test(file.relative_to(base),strict=args.strict)
    print('Output differences',num)

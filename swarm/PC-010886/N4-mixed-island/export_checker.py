#!/usr/bin/env python3
"""Copy only the proof inputs and code to a new directory.

Requires the standard library only. The --core result is meant to run
verify.py --core --direct. The full result can run verify_all.py.
--integer isolates the separate integer proof of the three rungs.
--stability isolates the original two proofs of Section 16 and their
integer alternatives. --extended adds the last two refinements.
"""
import argparse
import ast
from pathlib import Path

HERE=Path(__file__).resolve().parent

def files(core,integer=False,stability=False):
    def py(*names):
        return {n+'.py' for n in names}
    paths=py('verify','certify','basis','radial','positive','tiles')
    certificates=['outer','edge','wide','inner','directions','ratio']
    if integer or stability:
        other={'alternate/'+f for f in py('row','control','equations','dyadic','recheck')}
        if integer:
            paths=other
        else:
            paths|=other|{'quick.py','alternate/stability.py'}
            paths|={'stability/'+f for f in py('enclose','weight','primaries')}
            paths|={'stability/'+f for f in ('reuse.json','primary-reuse.json','additional.jsonl','primary.jsonl')}
            certificates.append('quick')
    elif not core:
        names={}
        for statement in ast.parse((HERE/'verify.py').read_text()).body:
            if isinstance(statement,ast.Assign) and len(statement.targets)==1:
                name=getattr(statement.targets[0],'id',None)
                if name in ('FILES','MAGNITUDES'):names[name]=ast.literal_eval(statement.value)
        certificates=names['FILES']+names['MAGNITUDES']+['ward','windows']
        paths|=py('verify_all','sharing','multiplicity','extras','ward','quick',
                  'audit_fourier','audit_blocks','mass','windows','window_table')
        paths.add('multiplicity.jsonl')
        paths|={'projection/'+f for f in py('enclose','halfspaces','hull','eliminate','export','audit_polygon','corollaries','volume')}
        paths.add('projection/full.jsonl')
        paths|={'threshold/'+f for f in py('enclose','lower_bounds','multiple','magnitudes')}
        paths|={'threshold/'+f+'.jsonl' for f in ('extra','gap','lower','lower-extra',
                                                  'lower-magnitudes','threshold-magnitudes')}
    for name in certificates:
        if not name.isalnum():raise ValueError('invalid file name')
        paths.add('certificates/'+name+'.jsonl')
    return sorted(paths)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    group=ap.add_mutually_exclusive_group()
    for name in ('--core','--integer','--stability','--extended'):group.add_argument(name,action='store_true')
    ap.add_argument('--compare',action='store_true',help='compare against an existing export without writing files')
    args=ap.parse_args()
    paths=files(args.core,args.integer,args.stability or args.extended)
    if args.extended:
        paths+=['stability/floors.py','extension/strip.py','extension/strip.jsonl','extension/integer.py','extension/integer_floors.py']
    if not args.compare:args.out.mkdir(parents=True,exist_ok=False)
    nbytes=0
    for path in paths:
        contents=(HERE/path).read_bytes()
        nbytes+=len(contents)
        target=args.out/path
        if not args.compare:
            target.parent.mkdir(parents=True,exist_ok=True)
            with target.open('xb') as f:f.write(contents)
        if target.read_bytes()!=contents:raise ValueError(path)
    print('Identical',len(paths),'files totaling',nbytes,'bytes')
    command='verify.py --core --direct --workers 4' if args.core else 'verify_all.py --workers 8'
    if args.integer:command='alternate/recheck.py --workers 6'
    if args.extended:
        print('To verify all of Section 16, use Python 3 and --workers 8 for each of')
        print('stability/enclose.py, stability/floors.py, stability/primaries.py, extension/strip.py')
        return
    if args.stability:
        print('Run both stability/enclose.py and stability/primaries.py with Python 3, or use the alternate proof below')
        command='alternate/stability.py --workers 8'
    print('From the exported directory run python3',command)

if __name__=='__main__':main()

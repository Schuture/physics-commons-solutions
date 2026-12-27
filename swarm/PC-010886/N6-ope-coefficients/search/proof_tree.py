"""Check the files needed by the main proof, optionally comparing a clean copy.

Use --output PATH to copy just the standard-library proof code and its integer
data to a new directory, or --compare PATH to compare against an earlier copy.
This is file management only. Run verify.py in the resulting directory to
prove the inequalities. With --polar use the extended verifier instead.
"""
import argparse
import ast
import json
import sys
from pathlib import Path
from shutil import copyfile

ROOT=Path(__file__).resolve().parent.parent

def modules(entry):
    todo=[entry]
    seen=set()
    while todo:
        name=todo.pop()
        if name in seen:continue
        seen.add(name)
        f=ROOT/(name+'.py')
        yield f
        for node in ast.walk(ast.parse(f.read_text(),str(f))):
            if isinstance(node,ast.ImportFrom):names=[node.module]
            elif isinstance(node,ast.Import):names=[a.name for a in node.names]
            else:continue
            for z in names:
                z=z.split('.')[0]
                if (ROOT/(z+'.py')).is_file():todo.append(z)
                elif z not in sys.stdlib_module_names:raise ValueError('unexpected dependency '+z)

def parse(raw):
    def reject(x):raise ValueError('inexact JSON token '+x)
    def strict(pairs):
        if len(dict(pairs))!=len(pairs):raise ValueError('duplicate JSON key')
        return dict(pairs)
    return json.loads(raw,parse_float=reject,parse_constant=reject,object_pairs_hook=strict)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--compare',type=Path)
    modes.add_argument('--output',type=Path)
    parser.add_argument('--polar',action='store_true')
    args=parser.parse_args()
    start='polar' if args.polar else 'verify'
    code=sorted(modules(start))
    data=[ROOT/f for f in ['coarse.json','chart12.json','ngchart12.json']]
    data+=sorted((ROOT/'certificates').glob('*.json'))
    if args.polar:data.append(ROOT/'polar.json')
    paths=code+data
    for f in data:parse(f.read_bytes())
    if args.output:args.output.mkdir(parents=True)
    print('Entry point',start+'.py','--workers 8')
    print('Local modules',' '.join(f.name for f in code))
    print('Standard library only.',len(code),'Python files and',len(data),'JSON files.')
    print('Total bytes',sum(f.stat().st_size for f in paths))
    for f in paths:
        path=f.relative_to(ROOT)
        if args.output:
            g=args.output/path
            g.parent.mkdir(parents=True,exist_ok=True)
            copyfile(f,g)
        if args.compare:
            a=f.read_bytes()
            b=(args.compare/path).read_bytes()
            if a==b:continue
            if f.suffix=='.json' and parse(a)==parse(b):continue
            raise ValueError('mismatch '+str(path))
    if args.compare:print('PASS replay inputs match, comparing Python bytes and exact JSON data')
    elif args.output:print('PASS copied replay inputs to',args.output)
    else:print('PASS module and data inventory')
if __name__=='__main__':main()

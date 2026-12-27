"""Check internal references and consistency of transcripts, without network access.
This verifies packaging only. See reproduce.py for running the computations."""
from pathlib import Path
import re
import json
import hashlib
from fractions import Fraction

if not __debug__:raise RuntimeError("run without optimization")
root=Path(__file__).resolve().parent
def read(s):return (root/s).read_text(encoding="utf-8")
def entries(folder,filename):
    return re.findall(r'^(\d+)\. ([^\n]+)$',read(folder+'/output/'+filename),re.M)
def audit_replays():
    for folder,counts,files in [('cert',(201,200255,3904,16),['native.log','port.log']),
                                ('cert/four',(17,200256,5384,7),['direct.log','port.log'])]:
        listed,checked,matched,target=counts
        output=folder+'/output/'
        standard=read(output+'compare.log')
        assert 'Native matches '+str(matched) in standard
        assert 'errors 0' in standard or 'differences 0, other 0' in standard
        A=entries(folder,'raw.txt')
        assert A==entries(folder,'readable.txt')
        assert [int(i) for i,_ in A]==list(range(1,listed+1))
        names=[j for i,j in A[:target]]
        if folder=='cert':assert names==read('cert/targets').splitlines()
        for file in files:
            log=read(output+file).splitlines()
            assert f'Checked {checked} kernel submissions, 0 recursors differ.' in log
            assert 'Empty-environment replay complete' in log
            assert any(x.endswith('initial imports 0') for x in log)
            assert {x.split()[1] for x in log if x.startswith('Axiom ')}=={
                'Classical.choice','propext','Quot.sound'}
            assert {x.split()[1] for x in log if x.startswith('Accepted ')}==set(names+['Cubic.beta_exists'])
        print(folder,'paired statement lists and replay logs consistent',listed,checked,matched)
def audit_tests():
    files=(list((root/'tests').glob('*.py'))+list((root/'tests/explore').glob('*.py'))+
            [root/'bootstrap/radial_test.py'])
    for s in files:
        assert s.with_suffix('.txt').stat().st_size>0
    transcript=read('reproduce.txt').splitlines()
    assert sorted(transcript)==sorted([s.relative_to(root).as_posix()+' matched exit 0' for s in files]+
                                    ['Output differences 0'])
    print(len(files),'test outputs, all present in strict replay transcript')
    assert read('exact-replay.txt').splitlines()==['bootstrap/check_positive.py matched exit 0',
                                                   'bootstrap/audit.py matched exit 0',
                                                   'Output differences 0']
    pos=read('bootstrap/check_positive.txt').splitlines()
    assert pos[-1]=='Covered 1 <= p <= 1029/1000'
    log=read('bootstrap/audit.txt').splitlines()
    listing=read('tests/cover.txt').splitlines()
    assert len(log)==len(pos)==14
    end=1
    for row,rec,audit in zip(pos[:-1],listing[:13],log[1:],strict=True):
        _,low,high,_,order,*_=row.split()
        k,l,u,g,digest=rec.split()
        assert k==order and audit.startswith(k+'.json crossing nodes ') and audit.endswith(' OK')
        assert Fraction(l)==end==Fraction(int(low),10**6)
        end=Fraction(int(high),10**6)
        assert Fraction(u)==end and Fraction(l)<end
        assert 1<Fraction(g)<=1+Fraction(l)/3
        assert hashlib.sha256((root/f'bootstrap/rows/{k}.json').read_bytes()).hexdigest()==digest
    assert end==Fraction(1029,1000)
    print('13 row digests, audit orders and interval endpoints consistent')
def audit_links():
    for file in root.rglob('*.md'):
        for u in re.findall(r'\]\(([^)(\n]+)\)',file.read_text(encoding="utf-8")):
            if u.startswith(('http://','https://','#')):continue
            if file.name=='blocks.md' and u=='1+w':continue # coefficient extraction in a formula
            path=(file.parent/u.split('#')[0]).resolve()
            assert path.is_relative_to(root) and path.exists(),(file,u)
    assert set(json.loads(read('result.json')))=={'verdict','statement','weakest_step'}
    print('local Markdown links and result fields present')
if __name__=='__main__':
    audit_replays()
    audit_tests()
    audit_links()


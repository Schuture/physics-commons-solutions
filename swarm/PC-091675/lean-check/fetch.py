"""Fetch exact git dependencies in the pinned Lake manifest, without history."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess, json

def fetch(p):
    assert p['type']=='git'
    d=Path('.lake/packages') / p['name']
    d.mkdir(parents=True,exist_ok=True)
    def git(*args):
        return subprocess.check_output(['git',*args],cwd=d,text=True).strip()
    if not (d/'.git').exists():
        git('init','-q')
        git('remote','add','origin',p['url'])
    assert git('remote','get-url','origin')==p['url']
    if subprocess.run(['git','rev-parse','--verify','-q','HEAD'],cwd=d).returncode:
        git('fetch','--depth=1','origin',p['rev'])
        git('checkout','--detach',p['rev'])
    assert git('rev-parse','HEAD')==p['rev']
    print(p['name'],p['rev'],git('rev-parse','HEAD^{tree}'),flush=True)

with ThreadPoolExecutor(6) as pool:
    list(pool.map(fetch,json.load(open('lake-manifest.json'))['packages']))

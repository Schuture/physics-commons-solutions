#!/usr/bin/env python3
"""Record versions and hashes without depending on the paths of installed libraries."""
import ctypes as c
import hashlib
from pathlib import Path
import platform
import subprocess as sp

base=Path('.tmp/w3')
def read(*args):
    return sp.check_output(args,text=True,stderr=sp.STDOUT).strip()

def describe(exe):
    print('linked by',exe)
    libs = {}
    for line in read('ldd',base/exe).splitlines():
        if '=>' not in line:
            continue
        key,_,loc,_=line.split()
        if key.startswith(('libgmp','libmpfr','libflint','libstdc++','libgomp')):
            p=Path(loc).resolve()
            print('  ',p.name,hashlib.sha256(p.read_bytes()).hexdigest())
            libs[key.partition('-')[0].partition('.')[0]]=p
    # Load the resolved files by absolute path, GMP first.
    g = c.CDLL(str(libs['libgmp']))
    print('  GMP', c.c_char_p.in_dll(g,'__gmp_version').value.decode())
    print('  GMP bits per limb', c.c_int.in_dll(g,'__gmp_bits_per_limb').value)
    m = c.CDLL(str(libs['libmpfr']))
    m.mpfr_get_version.restype=c.c_char_p
    print('  MPFR',m.mpfr_get_version().decode(),'TLS',m.mpfr_buildopt_tls_p())
    if 'libflint' in libs:
        f=c.CDLL(str(libs['libflint']))
        print('  FLINT',(c.c_char*6).in_dll(f,'flint_version').value.decode())

print(platform.freedesktop_os_release()['PRETTY_NAME'],platform.machine(),read('getconf','GNU_LIBC_VERSION'))
print(next(line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if 'model name' in line))
print(read('g++','--version').splitlines()[0])
print('tiling',read('python3','--version'))
print('algebra',read('./files/python','--version'),read('./files/python','-c','import sympy; print("SymPy",sympy.__version__)'))
if (base/'env/bin/python').exists():
    print('wheel',read(base/'env/bin/python','-c','import flint; print("python-flint",flint.__version__)'))
print('Tectonic',read('tectonic','--version').split()[-1])
describe('verify')
describe('verify_mpfr')

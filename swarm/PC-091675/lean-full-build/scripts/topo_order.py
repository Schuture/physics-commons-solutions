import re,os,sys
src=sys.argv[1]; mods=sorted(f[:-5] for f in os.listdir(src) if f.endswith('.lean'))
deps={m:[re.match(r'^import\s+(\S+)',l).group(1) for l in open(f'{src}/{m}.lean') if re.match(r'^import\s+\S+',l)] for m in mods}
out=[];done=set()
def visit(m):
    if m in done or m not in deps: return
    done.add(m)
    for d in deps[m]: visit(d)
    out.append(m)
for m in mods: visit(m)
print(' '.join(out))

import json,sys
ns={0:""}
for line in sys.stdin.buffer:
 if line.startswith((b'{"in"',b'{"num"',b'{"str"',b'{"def"',b'{"induc',b'{"thm"',b'{"theor',b'{"opaque"')):
  d=json.loads(line)
  if 'in' in d:
   a=d.get('str',d.get('num',{}))
   ns[d['in']]=(ns.get(a['pre'],'???')+'.'+str(a.get('str',a.get('num')))).strip('.')
  elif 'inductive' in d:
   for typ in d['inductive']['types']:
    print(ns.get(typ['name'],'Err'),'induct',typ['type'])
  else:
   for key,typ in d.items():
    print(ns.get(typ['name'],'Err'),key,typ['type'])

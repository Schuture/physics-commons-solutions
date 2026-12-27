import sys,re
for f in sys.argv[1:]:
    r=[]
    for l in open(f):
        if l.startswith("MPB"):
            k=l.split("k= ")[1].split(" lam")[0]; lam=[float(x) for x in l.split("lam=w^2:")[1].split("|")[0].split()]
            a=float(re.search(r"a=([\d.]+)",l).group(1)); b=float(re.search(r"b=([\d.]+)",l).group(1)); r.append((k,lam))
    if not r: print(f,"no data yet"); continue
    m2=max(r,key=lambda t:t[1][1]); m3=min(r,key=lambda t:t[1][2])
    print(f.split("/")[-1],"points",len(r),"| max lam2 %.6f at %s (a=%.6f, margin %.5f) | min lam3 %.6f at %s (b=%.6f, margin %.5f)"%(m2[1][1],m2[0],a,a-m2[1][1],m3[1][2],m3[0],b,m3[1][2]-b))

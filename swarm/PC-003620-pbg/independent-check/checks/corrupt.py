import subprocess,sys,random,struct
work,tree,k=sys.argv[1],sys.argv[2],sys.argv[3:]
d=bytearray(open(tree,"rb").read())
def run(b,name):
    open(work+"/bad.bin","wb").write(bytes(b)); q=subprocess.run([work+"/zone",work+"/matrix.txt",work+"/bad.bin",*k],capture_output=True)
    print("%-52s exit %d %s"%(name,q.returncode,"ACCEPTED" if q.returncode==0 else "rejected"))
run(d,"original tree"); run(d[:-1],"last byte dropped"); run(d+b"\0","extra byte")
i=0
while d[i]!=0: i+=1
b=bytearray(d); b[i+1:i+1+84*9]=bytes(84*9); run(b,"first leaf basis zeroed")
b=bytearray(d); b[0]=0; run(b,"first split removed")
o=struct.unpack_from("<189i",d,i+1)
v=list(o)
for j in range(0,189,9): v[j]=0
b=bytearray(d); struct.pack_into("<189i",b,i+1,*v); run(b,"one basis column of first leaf zeroed")
v=list(o)
for j in range(0,189,9): v[j]=v[j+1]
b=bytearray(d); struct.pack_into("<189i",b,i+1,*v); run(b,"duplicate basis column in first leaf (rank 8)")

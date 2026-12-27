import itertools,sys
m=int(sys.argv[1]); part,parts=int(sys.argv[2]),int(sys.argv[3])
p=[(i/m,j/m,l/m) for i,j,l in itertools.product(range(m+1),repeat=3) if i>=j>=l and i+j+l<=1.5*m and i>0]
print(";".join("%.10g,%.10g,%.10g"%q for q in p[part::parts]))

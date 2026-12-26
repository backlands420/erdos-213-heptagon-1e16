import sys
f,a,b=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
out=[]
for line in open(f):
    x,y=map(int,line.split())
    if a<=x+y<b: out.append((x,y))
for x,y in sorted(out): print(x,y)

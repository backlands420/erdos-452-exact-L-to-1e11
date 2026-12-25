import sys,math
N=int(sys.argv[1]);lo=int(sys.argv[2]) if len(sys.argv)>2 else 2
w=bytearray(N+1)
for p in range(2,N+1):
    if w[p]==0:
        for j in range(p,N+1,p): w[j]+=1
runs=[];st=None
for n in range(2,N+1):
    g= w[n]>math.log(math.log(n)) if n>=3 else w[n]>=1
    if g and st is None: st=n
    if (not g) and st is not None: runs.append((st,n-st)); st=None
for st,l in runs:
    if st>=lo: print("R",st,l)

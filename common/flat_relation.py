import itertools, math, time
from functools import reduce
S=[(27,84,110,133,-144),(55,3183,28969,85282,-85359),(-220,5027,6237,14068,-14132),(719115,1331622,-1340632,1956213,-1956878)]
def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def null(rows):
    # 4x5 integer matrix -> the one direction (5 numbers) at right angles to all rows
    out=[]
    for skip in range(5):
        cols=[i for i in range(5) if i!=skip]
        M=[[r[i] for i in cols] for r in rows]
        d=0
        for j in range(4):
            minor=[[M[r][c] for c in range(4) if c!=j] for r in range(1,4)]
            d+=(-1)**j*M[0][j]*det3(*minor)
        out.append((-1)**skip*d)
    g=reduce(math.gcd,[abs(x) for x in out]) or 1
    return [x//g for x in out]
nat=null(S)
print('natural order (smallest to biggest, then -e):',nat)
best=None; t0=time.time(); n=0
P1=list(itertools.permutations(S[1])); P2=list(itertools.permutations(S[2])); P3=list(itertools.permutations(S[3]))
import random
random.seed(1)
# full scan is 1.7 million cases; sample 150,000 of them and also keep the best
cases=[(random.choice(P1),random.choice(P2),random.choice(P3)) for _ in range(150000)]
sizes=[]
for a,b,c in cases:
    v=null([S[0],a,b,c]); m=max(abs(x) for x in v)
    sizes.append(m)
    if best is None or m<best[0]: best=(m,v,(a,b,c))
sizes.sort()
print('cases tried:',len(cases),'time',round(time.time()-t0),'s')
print('smallest biggest-coefficient found:',best[0]); print('  coefficients:',best[1])
print('typical (median) size:',sizes[len(sizes)//2])

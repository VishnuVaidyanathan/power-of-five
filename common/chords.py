import itertools, math
from sympy import Poly, symbols, Rational, gcd as sgcd
from functools import reduce
t=symbols('t')
S=[(27,84,110,133,-144),(55,3183,28969,85282,-85359),(-220,5027,6237,14068,-14132),(719115,1331622,-1340632,1956213,-1956878)]
NAME={0:'144',1:'85359',2:'14132',3:'1956878'}
for s in S: assert sum(x**5 for x in s)==0
def norm(z):
    g=reduce(math.gcd,[abs(x) for x in z]) or 1
    z=tuple(sorted(x//g for x in z))
    zn=tuple(sorted(-x for x in z))
    return min(z,zn)
KNOWN={norm(s):NAME[i] for i,s in enumerate(S)}
def trivial(z):
    z=[x for x in z if x!=0]
    # trivial if the non-zero entries cancel in +/- pairs
    from collections import Counter
    c=Counter(z)
    return all(c[x]==c[-x] for x in c)
def cubic(X,Y):
    A=5*sum(x**4*y for x,y in zip(X,Y)); B=10*sum(x**3*y**2 for x,y in zip(X,Y))
    C=10*sum(x**2*y**3 for x,y in zip(X,Y)); D=5*sum(x*y**4 for x,y in zip(X,Y))
    return A,B,C,D
stats={'lines':0,'inside':0,'rational_roots':0,'trivial_pts':0,'known_pts':0,'NEW':0}
new=set()
def test(X,Y,label):
    A,B,C,D=cubic(X,Y)
    stats['lines']+=1
    if A==B==C==D==0:
        stats['inside']+=1; return
    P=Poly(A+B*t+C*t**2+D*t**3,t)
    for r,mult in P.ground_roots().items():
        r=Rational(r); p,q=int(r.p),int(r.q)
        Z=tuple(q*x+p*y for x,y in zip(X,Y))
        if all(z==0 for z in Z): continue
        assert sum(z**5 for z in Z)==0
        stats['rational_roots']+=1
        n=norm(Z)
        if trivial(Z): stats['trivial_pts']+=1
        elif n in KNOWN: stats['known_pts']+=1
        else:
            stats['NEW']+=1; new.add((n,label))
# 1. chords between two different known solutions, every arrangement
for i in range(4):
    for j in range(i+1,4):
        for perm in itertools.permutations(S[j]):
            test(S[i],perm,f'{NAME[i]}-{NAME[j]}')
print('chords between different solutions:',dict(stats))
# 2. chords between a solution and a rearranged copy of itself
for i in range(4):
    for perm in itertools.permutations(S[i]):
        if perm!=S[i]: test(S[i],perm,f'{NAME[i]}-self')
print('adding chords to rearranged copies:',dict(stats))
# 3. chords from a known solution to trivial points (s,-s,u,-u,0) and rearrangements
triv=set()
for s_ in range(0,7):
    for u_ in range(0,7):
        if (s_,u_)==(0,0) or math.gcd(s_,u_)!=1: continue
        for perm in set(itertools.permutations((s_,-s_,u_,-u_,0))):
            triv.add(perm)
for i in range(4):
    for T in triv: test(S[i],T,f'{NAME[i]}-trivial')
print('adding chords to trivial points (',len(triv),'points ):',dict(stats))
print('NEW points:',new if new else 'none')

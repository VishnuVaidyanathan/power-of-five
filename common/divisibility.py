import itertools, math
from sympy import factorint
S=[(27,84,110,133,144),(55,3183,28969,85282,85359),(-220,5027,6237,14068,14132),(719115,1331622,-1340632,1956213,1956878)]
for s in S: assert sum(x**5 for x in s[:4])==s[4]**5
print("== forced divisors: moduli m where some number in every solution must be divisible ==")
def forced(m):
    # is x1^5+..+x5^5 = 0 mod m solvable with every x_i not divisible by the prime of m?
    p=min(q for q in range(2,m+1) if m%q==0)
    units=sorted({pow(x,5,m) for x in range(m) if x%p})
    two={(u+v)%m for u in units for v in units}
    three={(t+u)%m for t in two for u in units}
    return not any((-(t+u))%m in three for t in two for u in [0]) if False else not any(((-t)%m) in three for t in two)
out=[]
for m in list(range(2,200)):
    f=factorint(m)
    if len(f)!=1: continue
    if forced(m): out.append(m)
print(out)
print("== factor tables ==")
for s in S:
    print(s[4], {x:dict(factorint(abs(x))) for x in s})
print("== who carries 2, 5, 11 ==")
for s in S:
    print(s[4],'even:',[x for x in s if x%2==0],'| mult of 5:',[x for x in s if x%5==0],'| mult of 11:',[x for x in s if x%11==0], '| mult of 55:',[x for x in s if x%55==0])
print("== simple numbers ==")
for s in S:
    a,b,c,d,e=s
    tot=a+b+c+d-e
    print(e,'sum-e',tot,dict(factorint(abs(tot))),'| k=e-d',e-d,dict(factorint(e-d)),'| gcd(k,sum-e)',math.gcd(e-d,tot))

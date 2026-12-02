from sympy import symbols, resultant, Poly, factor_list, Rational
S=[(27,84,110,133,-144),(55,3183,28969,85282,-85359),(-220,5027,6237,14068,-14132),(719115,1331622,-1340632,1956213,-1956878)]
v2,v3=symbols('v2 v3')
for P in S:
    p1,p2,p3,p4,p5=P
    out=[]
    for v4 in (1,0):
        # v5 = 0; v1 from the linear condition
        v1=-(p2**4*v2+p3**4*v3+p4**4*v4)/Rational(p1**4)
        V=(v1,v2,v3,v4,0)
        c2=sum(p**3*v**2 for p,v in zip(P,V)); c3=sum(p**2*v**3 for p,v in zip(P,V))
        if v4==0:
            c2=c2.subs(v3,1); c3=c3.subs(v3,1)
            from sympy import gcd as G
            r=resultant(Poly(c2,v2),Poly(c3,v2))
            out.append(('v4=0 case: common root exists' if r==0 else 'v4=0 case: none'))
            continue
        r=resultant(c2,c3,v3)
        fl=factor_list(Poly(r,v2))
        degs=sorted(f.degree() for f,m in fl[1])
        out.append(f'degree-{Poly(r,v2).degree()} equation splits into pieces of degree {degs}')
    print(-p5, '|', ' ; '.join(out))

import sympy as s
from itertools import product
from fractions import Fraction as F
a=s.symbols('a')
assert s.factor(s.Rational(3,4)*(1+1/(1-2*a)-2/(1-a)) - 3*a*a/(2*(1-a)*(1-2*a))) == 0
for parity in (0,1):
    cfg=[v for v in product((0,1),repeat=3) if sum(v)%2==parity]
    singles=[sum(F(v[i],4) for v in cfg) for i in range(3)]
    pairs=[sum(F(v[i]*v[j],4) for v in cfg) for i,j in [(0,1),(0,2),(1,2)]]
    triple=sum(F(v[0]*v[1]*v[2],4) for v in cfg)
    means=[]
    for v in cfg:
        n=sum(v)
        K=(s.ones(n)-s.eye(n))*s.Rational(1,4)
        means.append(sum((s.eye(n)-K).inv()*s.ones(n,1)) if n else s.Integer(0))
    assert singles == [F(1,2)]*3 and pairs == [F(1,4)]*3
    assert triple == F(parity,4)
    assert sum(means)/4 == (s.Integer(2) if parity==0 else s.Rational(9,4))

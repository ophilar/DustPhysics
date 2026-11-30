import sympy as s
from math import pi,exp,sqrt
from pathlib import Path
from fractions import Fraction as F
# Algebraic checks, not universal proof by testing
D,tau,t=s.symbols('D tau t',positive=True)
V=2*D*(t-tau*(1-s.exp(-t/tau)))
assert s.simplify(V.subs(t,0))==0
assert s.simplify(s.diff(V,t)-2*D*(1-s.exp(-t/tau)))==0
assert s.simplify(s.diff(V,t,2)-2*D/tau*s.exp(-t/tau))==0
assert s.limit(V/t**2,t,0,dir='+')==D/tau
assert s.limit(V/t,t,s.oo)==2*D
# scalar non-exponential model: exact residual/perturbation relation
k,j,b,c=s.symbols('k j b c')
x=b/(1-k); y=c/(1-j)
assert s.factor((1-k)*(x-y)-(b-c)-(k-j)*y)==0
# Covariance perturbation in a two-outcome common coupling
X=s.Matrix([1,3]); Y=s.Matrix([2,5]); U=s.Matrix([2,4]); W=s.Matrix([1,5]);
def center(x): return x-s.ones(2,1)*sum(x)/2
def cov(x,y):return (center(x).T*center(y))[0]/2
assert cov(X,Y)-cov(U,W)==cov(X-U,Y)+cov(U,Y-W)
# translation invariance of two equal phasors (symbolic trigonometric check)
a,b,h=s.symbols('a b h',real=True)
assert s.trigsimp((s.cos(a+h)+s.cos(b+h))**2+(s.sin(a+h)+s.sin(b+h))**2-(2+2*s.cos(a-b)))==0
print('PASS: 8 symbolic checks')
# illustrative Brownian reference for 2.5 um (same scenario as preceding ledger)
T=300; rho=2690; mu=1.85e-5; d=2.5e-6; ell=66e-9; kb=1.380649e-23
kn=2*ell/d; cc=1+kn*(1.257+0.4*exp(-1.1/kn)); tv=rho*d*d*cc/(18*mu); Db=kb*T*cc/(3*pi*mu*d)
print('tau',tv,'D',Db)
for lam in [550e-9,10e-6,4e-3]:
 q=4*pi/lam
 print(lam,0.1/q,1/(Db*q*q),exp(-q*q*Db*(0.001-tv*(1-exp(-0.001/tv)))))

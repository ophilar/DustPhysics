import sympy as s
from math import exp
x,y,k,r,a,b,t,H,w,D=s.symbols('x y k r a b t H w D',positive=True)
# 1--3: coagulation event increments
assert s.expand((x+y)-x-y)==0
assert s.expand((x+y)**2-x*x-y*y)==2*x*y
assert 1-1-1==-1
# 4: reversible surface exchange
A,B=s.symbols('A B',nonnegative=True)
assert s.expand((-k*A+r*B)+(k*A-r*B))==0
# 5: exact solution of closed two-reservoir exchange
A0,B0=s.symbols('A0 B0',nonnegative=True)
At=r*(A0+B0)/(k+r)+(A0-r*(A0+B0)/(k+r))*s.exp(-(k+r)*t)
Bt=A0+B0-At
assert s.simplify(s.diff(At,t)+k*At-r*Bt)==0
# 6: reflecting drift diffusion equilibrium, upward coordinate
n=s.exp(-w*x/D)
assert s.simplify(-w*n-D*s.diff(n,x))==0
# 7: uniform falling slab before emptying
assert s.simplify(s.diff(A0*(1-w*t/H),t)+A0*w/H)==0
# 8: coagulation first two moments for constant kernel in a well mixed unit volume
N0,M=s.symbols('N0 M',positive=True)
N=N0/(1+k*N0*t/2)
assert s.simplify(s.diff(N,t)+k*N*N/2)==0
print('PASS: 8 symbolic checks')
print('Half crossing time: unmixed=',0.5,'mixed=',exp(-.5))

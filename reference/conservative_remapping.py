import sympy as s
from fractions import Fraction as F
l,r,x=s.symbols('l r x',real=True)
a=(r-x)/(r-l);b=(x-l)/(r-l)
assert s.cancel(a+b)==1
assert s.cancel(a*l+b*r)==x
assert s.simplify(a*l*l+b*r*r-x*x-(x-l)*(r-x))==0
w=[F(1,2),F(1,2)]; m=[1,3]
assert sum(w)==1 and sum(a*b for a,b in zip(w,m))==2 and sum(a*b*b for a,b in zip(w,m))==5
G=s.Matrix([[-3,1,2],[2,-1,0],[1,0,-2]])
assert s.ones(1,3)*G==s.zeros(1,3)
P=s.eye(3)+G/3
assert all(v>=0 for v in P) and s.ones(1,3)*P==s.ones(1,3)
N=s.Matrix([2,0]); dN=s.Matrix([-3,1]); dt=s.Rational(1,4); new=N+dt*dN
assert all(v>=0 for v in new) and (s.Matrix([[1,3]])*new)[0]==2
assert sum(new)==s.Rational(3,2)
assert (s.Matrix([[1,9]])*new)[0]==s.Rational(7,2)
z=s.Matrix([1,-2,1]); assert sum(abs(v) for v in P*z)<=sum(abs(v) for v in z)
print('PASS 10 checks; N',new.T,'M2', (s.Matrix([[1,9]])*new)[0])

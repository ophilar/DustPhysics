import sympy as s
x=s.symbols('x', nonnegative=True)
a,b=s.exp(-x),s.exp(-3*x)
Xu=(a+b)/2; Xc=(a+3*b)/4
pu=-s.diff(Xu,x); h=-s.diff(Xu,x)/Xu
assert s.simplify(pu-2*Xc)==0
assert s.integrate(Xc,(x,0,s.oo))==s.Rational(1,2)
assert s.simplify(s.diff(h,x)+4*a*b/(a+b)**2)==0
assert h.subs(x,0)==2
assert (-s.diff(Xc,x)/Xc).subs(x,0)==s.Rational(5,2)
S=s.Matrix([[0,s.Rational(1,2)],[0,0]])
A=s.eye(2)-S.H*S; E=s.eye(2)-S*S.H
assert A!=E and s.trace(A)==s.trace(E) and S*S.H+E==s.eye(2)
w1,w2=s.Rational(1,4),s.Rational(3,4); b1,b2=1,3
assert w1*b1+w2*b2==s.Rational(5,2)
assert w1*b2+w2*b1==s.Rational(3,2)

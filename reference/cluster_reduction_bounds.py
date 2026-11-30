import sympy as s
Q=s.Rational
# Finite analogue: two particles, each with two equal-volume sites.
# Local response maps; interparticle propagation varies by site.
T=s.diag(Q(1,2),Q(1,3),Q(2,5),Q(1,4))
H=s.Matrix([[0,0,Q(1,5),Q(1,6)],[0,0,Q(1,4),Q(1,5)],[Q(1,5),Q(1,4),0,0],[Q(1,6),Q(1,5),0,0]])
K=H*T
b=s.Matrix([1,Q(9,10),Q(4,5),Q(7,10)])
J=s.Matrix([[1,0],[1,0],[0,1],[0,1]])
P=J.T/2
K0=P*K*J
u=(s.eye(2)-K0).inv()*P*b
v=J*u
e=(s.eye(4)-K).inv()*b
r=b+K*v-v
norm=lambda x:max(abs(i) for i in x)
q=max(sum(abs(K[i,j]) for j in range(4)) for i in range(4))
assert e-v==(s.eye(4)-K).inv()*r
assert norm(e-v)<=norm(r)/(1-q)
print('q',q,'actual error',norm(e-v),'certified bound',norm(r)/(1-q))
# Test generic far amplitude phase Taylor bound in exact rational surrogate,
# using observation matrices whose differences are specified, not Maxwell phases.
F=s.Matrix([[1,Q(9,10),-1,-Q(4,5)]])*T
F0=s.Matrix([[1,1,-1,-1]])*T
err=norm(F*e-F0*v)
B=sum(abs(i) for i in F)*norm(e-v)+sum(abs(i) for i in F-F0)*norm(v)
assert err<=B
print('observable bound PASS',err,B)

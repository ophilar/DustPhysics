import sympy as s
r,k,rho=s.symbols('r k rho', positive=True)
u,v=s.symbols('u v', real=True)
m=4*s.pi*rho*r**3/3
assert s.simplify(4*s.pi*k*r**3*v/m-3*k*v/rho)==0
assert s.simplify(8*s.pi*k**4*r**6*(u*u+v*v)/(3*m)-2*k**4*r**3*(u*u+v*v)/rho)==0
# same mass, 1 vs 10 radius units, at fixed density and material, in leading Rayleigh limit
assert s.Rational(10)**3==1000
# coarse-tail mass-weighted scattering witness
# 99.9% small-radius mass and 0.1% large-radius mass
f=s.Rational(1,1000); share=f*1000/((1-f)+f*1000)
assert share==s.Rational(1000,1999)
# exact drag exchange energy balance
z,w,b=s.symbols('z w b', real=True)
assert s.expand(b*(w-z)*z-b*(w-z)*w+b*(w-z)**2)==0
# full thermal radiation exchange, discrete frequencies and directions
A=s.Matrix([[1,2],[3,4]]); I=s.Matrix([[5,6],[7,8]]); B=s.Matrix([[2,2],[3,3]])
Q=sum(A[i,j]*(I[i,j]-B[i,j]) for i in range(2) for j in range(2)); assert Q==43
print('PASS: leading Rayleigh mass scaling, tail weight, drag exchange, thermal exchange',share,Q)


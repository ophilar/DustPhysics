import sympy as s
from math import pi,sqrt,exp
R,D,U,r,eps,nu=s.symbols('R D U r eps nu',positive=True)
c=1-R/r
assert s.simplify(s.diff(r*r*s.diff(c,r),r))==0
assert c.subs(r,R)==0 and s.limit(c,r,s.oo)==1
assert s.simplify(4*s.pi*R**2*D*s.diff(c,r).subs(r,R)-4*s.pi*R*D)==0
th=s.symbols('th',real=True)
assert s.integrate(2*s.pi*R**2*U*s.cos(th)*s.sin(th),(th,0,s.pi/2))==s.pi*R**2*U
sig=R*s.sqrt(eps/(15*nu))
assert s.simplify(4*s.pi*R**2*sig/s.sqrt(2*s.pi)-s.sqrt(8*s.pi/15)*R**3*s.sqrt(eps/nu))==0
x,y=s.symbols('x y',positive=True)
assert s.expand((x+y)**2-x*x-y*y)==2*x*y
# nonlinear inward flux is not additive: opposing deterministic radial velocities
assert max(0,-(-1+1)) < max(0,1)+max(0,-1)
# exact two-class instantaneous moment derivative with unordered pair convention
K11,K12,K22,n1,n2,m1,m2=s.symbols('K11 K12 K22 n1 n2 m1 m2',positive=True)
assert s.expand(K11*n1**2*m1**2+2*K12*n1*n2*m1*m2+K22*n2**2*m2**2-(K11*(n1*m1)**2+2*K12*(n1*m1)*(n2*m2)+K22*(n2*m2)**2))==0
print('PASS 8 algebraic/symbolic checks')
T=300;kb=1.380649e-23;mu=1.85e-5;rho=2690;g=9.81;nu=1.55e-5;ell=66e-9
C=lambda d:1+2*ell/d*(1.257+.4*exp(-1.1*d/(2*ell)))
D=lambda d:kb*T*C(d)/(3*pi*mu*d)
v=lambda d:(rho-1.2)*g*d*d*C(d)/(18*mu)
m=lambda d:pi/6*rho*d**3
d1,d2=2.5e-6,10e-6
R=(d1+d2)/2
K_B=4*pi*R*(D(d1)+D(d2));K_G=pi*R**2*abs(v(d1)-v(d2));K_S=sqrt(8*pi/15)*R**3*sqrt(.01/nu)
n=1e-5/m(d1)
print(K_B,K_G,K_S,K_G/K_B,60*n*K_G,1-exp(-60*n*K_G),K_G*n*m(d1)/m(d2)*60)


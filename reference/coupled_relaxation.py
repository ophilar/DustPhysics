import sympy as s
M,tau,t=s.symbols('M tau t', positive=True)
u0,v0=s.symbols('u0 v0', real=True)
w0=v0-u0; w=w0*s.exp(-(1+M)*t/tau)
u=(u0+M*v0-M*w)/(1+M); v=u+w
assert s.simplify(u+M*v-u0-M*v0)==0
assert s.simplify(s.diff(u,t)-M*(v-u)/tau)==0
assert s.simplify(s.diff(v,t)+(v-u)/tau)==0
assert s.simplify(s.diff((u*u+M*v*v)/2,t)+M*w*w/tau)==0
rho,d,mu,cp,k,Nu,C=s.symbols('rho d mu cp k Nu C',positive=True)
m=s.pi*rho*d**3/6; h=s.pi*d*k*Nu
assert s.simplify(m/h*cp/(rho*d*d/(18*mu))-3*mu*cp/(k*Nu))==0
# temperature exchange is the same linear system with capacity ratio, not mass ratio
G,P,H=s.symbols('G P H',positive=True); Tg,Tp=s.symbols('Tg Tp',real=True)
assert s.simplify(G*(-H*(Tg-Tp)/G)+P*H*(Tg-Tp)/P)==0
assert s.expand(-H*(Tg-Tp)**2-(Tg*(-H*(Tg-Tp))+Tp*H*(Tg-Tp)))==0
print('PASS: 7 exact identities; coupled relaxation, momentum, kinetic energy, thermal timescale, exchange')

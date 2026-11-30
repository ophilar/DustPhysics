import sympy as s
I=s.I; Q=s.Rational
G=I*s.Matrix([[1,Q(1,2)],[Q(1,2),1]])
R=(G-G.H)/(2*I); eye=s.eye(2); b=s.ones(2,1)
def im(A): return (A-A.H)/(2*I)
def zero(A): return all(s.simplify(x)==0 for x in A)
def T(V): return (eye-V*G).inv()*V
Vs=[s.diag(Q(1,2),Q(1,3)),s.diag(Q(2,3)+I/5,Q(1,4)+I/7)]
Ts=[]; losses=[]
for V in Vs:
    t=T(V); L=(eye+G*t).H*im(V)*(eye+G*t)
    assert zero(im(t)-t.H*R*t-L)
    Ts.append(t); losses.append(L)
M=sum(Ts,s.zeros(2))/2
C=sum(((t-M).H*R*(t-M) for t in Ts),s.zeros(2))/2
assert zero(im(M)-M.H*R*M-C-sum(losses,s.zeros(2))/2)
t=T(eye/2); t0=eye/(2-I)
for name,u in [('isolated',t0),('coupled',t)]:
    ext=s.simplify((b.H*im(u)*b)[0]); sca=s.simplify((b.H*u.H*R*u*b)[0]); print(name,ext,sca,s.simplify(ext-sca))
assert s.simplify((b.H*(im(t0)-t0.H*R*t0)*b)[0])==-Q(1,5)
assert zero(im(t)-t.H*R*t)
r,k=s.symbols('r k',positive=True,real=True)
g=s.exp(I*k*r)/(4*s.pi*r)
assert s.simplify(k*k*g+s.diff(g,r)/r-s.exp(I*k*r)/(4*s.pi*r**3)*((k*r)**2+I*k*r-1))==0
assert s.simplify(k*k*g+s.diff(g,r,2)-s.exp(I*k*r)/(4*s.pi*r**3)*2*(1-I*k*r))==0
print('PASS: 2 exact operator identities, averaged identity, counterexample, radial/transverse Green eigenvalues')

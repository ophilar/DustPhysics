"""Exact rational enclosures for the illustrative dust calculation, no float inputs.
Conditional on the stated analytic formulas and exact nominal inputs, not a physical calibration.
"""
from fractions import Fraction as F
from math import factorial

def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    p=[x*y for x in a for y in b]; return min(p),max(p)
def div(a,b):
    if b[0]<=0<=b[1]: raise ValueError('division interval contains zero')
    return mul(a,(1/b[1],1/b[0]))
def pt(x):
    q=F(x); return q,q

def exp_positive(x,n=260):
    # Positive series; omitted terms bounded by a geometric series if x/(n+2)<1.
    assert x>=0 and x<n+2
    term=F(1); total=term
    for k in range(1,n+1):
        term*=x/k; total+=term
    next_term=term*x/(n+1)
    return total,total+next_term/(1-x/(n+2))
def exp_negative(x): return div(pt(1),exp_positive(x))
def atan_inverse(q,n=30):
    # alternating series; first omitted term bounds error
    terms=[F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)]
    a=sum(terms,F(0)); b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
pi=sub(mul(pt(16),atan_inverse(5)),mul(pt(4),atan_inverse(239)))
# Machin identity pi=16 atan(1/5)-4 atan(1/239), follows from tangent addition + quadrant.
T=F(300); kb=F('1.380649e-23'); mu=F('1.85e-5'); rho=F(2690); rho_g=F('1.2'); g=F('9.81'); ell=F('66e-9')
def cc(d):
    kn=2*ell/d
    return add(pt(1+kn*F('1.257')),mul(pt(kn*F('.4')),exp_negative(F('1.1')/kn)))
def v(d): return mul(pt((rho-rho_g)*g*d*d/(18*mu)),cc(d))
def D(d): return div(mul(pt(kb*T/(3*mu*d)),cc(d)),pi)
d1,d2=F('2.5e-6'),F('10e-6'); R=(d1+d2)/2
KB=mul(mul(pt(4*R),pi),add(D(d1),D(d2)))
dv=sub(v(d2),v(d1)); assert dv[0]>0
KG=mul(mul(pt(R*R),pi),dv)
ratio=div(KG,KB)
# fixed nominal size scenario: exact rational proof of containment
assert F('936.9912619152')<ratio[0]<=ratio[1]<F('936.9912619153')
# Cancellation stress case: constructive precision rather than fixed binary64
x=F(10)**200; assert (x+1)-x==1 and (1e200+1)-1e200==0

def display(a,places):
    k=10**places
    l=a[0]*k; u=a[1]*k
    lo=l.numerator//l.denominator; hi=-((-u.numerator)//u.denominator)
    def fmt(v):
        sign='-' if v<0 else ''; v=abs(v)
        return f'{sign}{v//k}.{v%k:0{places}d}'
    return f'[{fmt(lo)}, {fmt(hi)}]'
if __name__=='__main__':
    print('K_B:',display(KB,30),'m^3/s')
    print('K_G:',display(KG,30),'m^3/s')
    print('K_G/K_B:',display(ratio,13))
    print('PASS: nominal ratio enclosure and cancellation witness')

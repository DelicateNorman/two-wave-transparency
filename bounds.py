"""Exact constants and independent derivation of the tilt coefficients."""
from fractions import Fraction as Q
import sympy as s

lo,hi=Q(314,100),Q(22,7)
eps=Q(1,10**6)
assert (3+eps)**2-1<9
assert (hi/6)**2*eps/2<1
assert 1+9*eps<Q(101,100)
assert 1/(4*hi)>eps/2
assert (100*hi*eps)**2 < (Q(16,1000)-Q(1,100))**3
assert hi**2/24+hi/36<1
assert hi/432+hi**2/288<1
err=Q(5,1000)
mass=Q(27,1000)
assert eps+hi/12*Q(16,1000)<err
assert lo/96-err>mass
lower=2-2*err/mass-4*eps/mass**2
upper=Q(4,3)+Q(1,100)/(3*(1-Q(101,200)))
assert lower>Q(3,2)>Q(135,100)>upper
print('signed-moment ratio: lower',lower,'upper',upper,'separation',lower-upper)

n,z,h,t,r=s.symbols('n z h t r',positive=True)
F=s.sin((n-1)*h)/(2*(n-1))+s.sin((n+1)*h)/(2*(n+1))
assert s.trigsimp(F.diff(h)-s.cos(h)*s.cos(n*h))==0
assert s.trigsimp(s.expand_trig(F.subs(n,3))-s.sin(h)*s.cos(h)**3)==0
assert s.simplify(F.subs(h,s.pi/2)+s.cos(n*s.pi/2)/(n*n-1))==0
assert s.simplify(-F.diff(n).subs({n:3,h:s.pi/2})/6)==s.pi/96
# Use transverse frequency t (not its square) and a direct azimuthal average.
a=s.symbols('a',real=True)
y=s.cos(z*s.sqrt(n*n-t*t))*s.cos(t*r*s.cos(a))
B=z*s.sin(n*z)/(2*n)
C=B/(4*n*n)-z**2*s.cos(n*z)/(8*n*n)
expected=[s.cos(n*z),B-r*r*s.cos(n*z)/4,C-r*r*B/4+r**4*s.cos(n*z)/64]
for j,g in enumerate(expected):
    direct=s.integrate(s.diff(y,t,2*j).subs(t,0),(a,0,2*s.pi))/(2*s.pi*s.factorial(2*j))
    assert s.simplify(direct-g)==0
    assert s.simplify(direct+g)!=0
print('axial primitive, endpoint, slope, direct order 0/2/4 azimuthal averages verified')

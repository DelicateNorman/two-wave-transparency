"""Exact algebra, including off-diagonal positive definite tensors."""
import sympy as s

I=s.eye(3)
x,y,z,K=s.symbols("x y z K",real=True)
r=s.Matrix([x,y,z])
def cross(v):
    a,b,c=v
    return s.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])
def C(v):
    T=cross(v)
    O=s.zeros(3)
    return O.row_join(-T).col_join(T.row_join(O))
def eq(U,V):
    return all(s.cancel(t)==0 for t in U-V)

# Fourier symbol inversion on a scalar polarized source.
B=-cross(r)**2-K*K*I
assert eq(B*(-I+r*r.T/K**2),(K*K-r.dot(r))*I)
assert not eq(B*(-I-r*r.T/K**2),(K*K-r.dot(r))*I)
assert not eq(B*(-I),(K*K-r.dot(r))*I)
print("curl-curl reduction exact; both wrong longitudinal terms rejected")

# A nonorthogonal S, permeability chosen so S^T mu S = I.
S=s.Matrix([[2,1,0],[0,1,1],[1,0,2]])
P=s.diag(S,S)
mu=S.inv().T*S.inv()
p=S.det()*S.inv()*r
assert eq(P.T*C(r)*P,C(p))
assert not eq(P.T*C(r)*P,C(S.det()*S.inv().T*r))
for vals in [(2,3,5),(3,3,5),(2,2,2)]:
    A=s.diag(*vals)
    E=S.inv().T*A*S.inv()
    Q=s.expand((C(r)-s.diag(E,mu)).det(method='domain-ge')*P.det()**2)
    F=p.dot(p)*p.dot(A*p)-p.dot((s.trace(A)*A-A*A)*p)+A.det()
    assert s.expand(Q-F)==0
    for i in range(3):
        v=I[:,i]
        l,m=[a for j,a in enumerate(vals) if i!=j]
        w=S*v/S.det()
        assert s.factor(Q.subs(dict(zip(r,K*w)))/A.det()-(1-K**2/l)*(1-K**2/m))==0
print('3 exact determinant checks; 9 radial factorizations; wrong congruence rejected')
a,b,c=s.symbols('a b c')
F=r.dot(r)*r.dot(s.diag(a,b,c)*r)-a*(b+c)*x*x-b*(a+c)*y*y-c*(a+b)*z*z+a*b*c
assert s.expand(F-(r.dot(r)-b)*(r.dot(s.diag(a,b,c)*r)-a*c)+(b-a)*(c-b)*y*y)==0
Q=F.subs({x:x+1,y:y-2,z:z+3},simultaneous=True)
for j,v in enumerate(r):
    i=r[(j+1)%3]
    X=i*Q.diff(v)
    Y=-i*Q.diff(i)
    assert s.expand(X*Q.diff(i)+Y*Q.diff(v))==0
    assert s.expand(X.diff(i)+Y.diff(v))==Q.diff(v).expand()
    assert s.expand(X.diff(i)-Y.diff(v)-Q.diff(v))!=0
print('shifted quartic multiplier in all coordinates exact; reversed sign rejected')

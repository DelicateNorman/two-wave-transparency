"""Second-order Taylor check, independent of the velocity equation."""
import sympy as s

r,m,K,u = s.symbols('r m K u',positive=True)
x,y,z = s.symbols('x y z')
ball = (s.sin(r)-r*s.cos(r))/r**3
shell = s.sin(r)/r


def axial(g):
    return s.expand(m*s.diff(g,r)+(1-m*m)/r*s.diff(g,m))


def integral(g,poly):
    # Integrate a polynomial in the axial coordinate by transform differentiation.
    return s.expand(sum(s.I**j * c * iterate(g,j) for (j,),c in s.Poly(poly,u).terms()))


def iterate(g,j):
    for _ in range(j):
        g=axial(g)
    return g


def on_root(g):
    return s.factor(g.subs(r,K).subs(s.sin(K),K*s.cos(K))/s.cos(K))


def check():
    h=(5*u**2-1)/(2*K**2)
    G1=integral(shell,h)-integral(ball,u**2/2)
    assert on_root(G1)==0
    # Integration to 1+t h +t^2 H: the quadratic edge term is
    # h^2 times (1 + r d/dr / 2) applied to the shell transform.
    quad=integral(shell,h**2)
    G2=(integral(shell,x+y*u**2+z*u**4)-integral(shell,h*u**2/2)
        +quad+r*s.diff(quad,r)/2+integral(ball,u**4/24))
    vals=s.solve(s.Poly(on_root(G2),m).all_coeffs(),[x,y,z],dict=True)[0]
    assert on_root(G2.subs(vals))==0
    print('h1:',h)
    for var in [x,y,z]:
        print('h2',var,':',s.factor(vals[var]))
    assert on_root(G1+integral(shell,1/K**2))!=0
    assert on_root((G2-r*s.diff(quad,r)/2).subs(vals))!=0
    assert on_root((G2-quad).subs(vals))!=0
    print('rejected: wrong h1; missing radial derivative; missing Jacobian term')


if __name__=="__main__":
    check()

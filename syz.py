import sympy as s
import itertools as it
import sys
x,y,z=s.symbols("x y z")
R=(x,y,z)
a,b,c=s.symbols("a b c") if len(sys.argv)>1 else (1,2,3)
A=x*x+y*y+z*z
B=a*x*x+b*y*y+c*z*z
f=s.Poly((A-b)*(B-a*c)-(b-a)*(c-b)*y*y,*R)
def mon(m,pat):
    for k in it.product(range(m+1),repeat=3):
        if sum(k)<=m and all(i%2==j for i,j in zip(k,pat)):
            yield s.prod(q**e for q,e in zip(R,k))
def syz(p):
    cols=[]
    for i in range(4):
        poly=f.diff(R[i]) if i<3 else -f
        for term in mon(4-(i==3),tuple((j+(i==h))%2 for h,j in enumerate(p))):
            cols.append((i,term,(poly*s.Poly(term,*R)).as_dict()))
    keys=sorted(set(k for _,_,u in cols for k in u))
    M=s.Matrix([[u.get(k,0) for _,_,u in cols] for k in keys])
    for sol in M.nullspace():
        X=[s.factor(sum(t*v for (i,t,_),v in zip(cols,sol) if i==j)) for j in range(4)]
        C=s.factor(X[-1]-sum(s.diff(t,q) for q,t in zip(R,X)))
        if C!=0:
            print('pat',p,'constraint',C,'field',X,flush=True)
for p in it.product(range(2),repeat=3):
    syz(p)

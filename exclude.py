"""Rigorous necessary tests for profile boxes. No positive verdict."""
import json
from fractions import Fraction
from sys import argv
from flint import arb,ctx

ctx.prec=160


def num(x):
    if not isinstance(x,str):
        raise ValueError("use rational strings")
    return Fraction(x)


def A(x):
    return arb(str(x))


def box(bounds):
    if not isinstance(bounds,list) or len(bounds)!=2:
        raise ValueError("interval needs two endpoints")
    l,u=map(num,bounds)
    if l>u:
        raise ValueError("reversed interval")
    return A(l).union(A(u))


def jets(n,h):
    G=G1=G2=arb(0)
    for a in [n-1,n+1]:
        S=(a*h).sin()/2
        C=(a*h).cos()/2
        G+=S/a
        G1+=h*C/a-S/a**2
        G2+=-h*h*S/a-2*h*C/a**2+2*S/a**3
    return G,-G1/(2*n),G2/(8*n*n)-G1/(8*n**3)


def check(spec):
    if not isinstance(spec,dict) or set(spec)!={'index','radius','cells'}:
        raise ValueError("expected index, radius, cells only")
    n,R=box(spec['index']),box(spec['radius'])
    if not n>1 or not R>0:
        raise ValueError("need index >1 and radius >0 with separated intervals")
    total=[arb(0) for _ in range(3)]
    a=Fraction(0)
    if not isinstance(spec['cells'],list):
        raise ValueError("expected a partition")
    for row in spec['cells']:
        if not isinstance(row,list) or len(row)!=4:
            raise ValueError("expected [s0,s1,height0,height1]")
        l,b=map(num,row[:2])
        if l!=a or not a<b<=1 or num(row[2])<0:
            raise ValueError("partition gap/overlap, bad endpoint or negative height")
        h=box(row[2:])
        if not h<arb.pi()/2:
            raise ValueError("upper height must be strictly below pi/2")
        G,B,C=jets(n,h)
        w0,w1,w2=[A((b**i-a**i)/i) for i in (1,2,3)]
        total[0]+=w0*G
        total[1]+=w0*B-R**2*w1*G/4
        total[2]+=w0*C-R**2*w1*B/4+R**4*w2*G/64
        a=b
    if a!=1:
        raise ValueError("incomplete partition")
    signs=['+' if v>0 else '-' if v<0 else '?' for v in total]
    return ('EXCLUDED' if any(c!='?' for c in signs) else 'INCONCLUSIVE'),signs,total


if __name__=='__main__':
    with open(argv[1],encoding='utf8') as file:
        verdict,signs,values=check(json.load(file))
    for j,v in enumerate(values):
        print('order',2*j,v)
    print(verdict,''.join(signs))

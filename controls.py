"""Exclusion-box adversarial cases and independent quadrature cross-check."""
from copy import deepcopy
import json
from pathlib import Path
from fractions import Fraction as F
from flint import arb,ctx
from exclude import check,jets

s=json.loads(Path('thin.json').read_text())
v,flags,t=check(s)
assert v=='EXCLUDED' and flags==['?','+','-']
assert t[1]>arb('0.01') and t[2]<0
# Includes the strict convex smooth superellipsoid r^2000 + (z/.86)^2000 < 1.
assert F(99,100)**1000 + F(85,86)**2000 < 1
print('order 0 alone inconclusive; orders 2 and 4 exclude the whole box')
s2=deepcopy(s)
s2['cells']=[['0','1','0','1.5']]
assert check(s2)[:2]==('INCONCLUSIVE',['?']*3)
s3=deepcopy(s)
s3['cells']=[['0','1','1/4','1/3']]
assert check(s3)[1][0]=='+'
print('coarse enclosure inconclusive; short-height box excluded axially')
mutations=[('index',0,'1'),('radius',0,'0'),('cells',0,['0','1/2','0','1']),
           ('cells',1,['98/100','1','0','1']),('cells',1,['99/100','1','1','0']),
           ('cells',1,['99/100','1','0','1.58']),('cells',1,['99/100','1','-1','1']),
           ('cells',1,['99/100','0.995','0','1']),('index',0,4.0)]
for key,i,wrong in mutations:
    bad=deepcopy(s)
    bad[key][i]=wrong
    try:
        check(bad)
    except ValueError:
        continue
    raise AssertionError(wrong)
print('rejected',len(mutations),'invalid certificates')
# Independent Arb integration via cosine product power series, including
# analytic derivatives in n, with rational truncation errors at h<=1.
def verify(n,h):
    from math import factorial
    # sin(a h)/a series and its n derivatives. Terms past j=47 are bounded
    # for 1<=a<=6 and each of the first two derivatives by
    # (2j)^2 6^(2j)/(2j+1)!. At j>=48 ratios are below 1/100.
    error=F(2*96**2*6**96,factorial(97))
    assert error<F(1,10**70)
    g=d=e=F(0)
    for a in (n-1,n+1):
        for j in range(48):
            u=(-1)**j*a**(2*j)*h**(2*j+1)/(2*factorial(2*j+1))
            g+=u
            d+=2*j*u/a
            e+=2*j*(2*j-1)*u/a**2
    for got,ref in zip(jets(arb(str(n)),arb(str(h))),(g,-d/(2*n),e/(8*n*n)-d/(8*n**3))):
        assert got.overlaps(arb(str(ref),str(error)))
for nn in (F(2),F(7,2),F(4),F(5)):
    for hh in (F(1,17),F(1,3),F(17,20),F(1)):
        verify(nn,hh)
print('48 Arb derivative enclosures overlap independent rational series')

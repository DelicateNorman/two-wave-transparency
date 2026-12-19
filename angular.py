"""Direct numerical integration. Diagnostic only, not a validated bound."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

K=brentq(lambda k: np.sin(k)-k*np.cos(k),np.pi,1.5*np.pi,xtol=2e-15)
q=K*K
c0=-(q-235)/(8*q*q*(q-35))
c2=-5*(9*q-115)/(4*q*q*(q-35))
c4=(16*q*q-135*q-7875)/(24*q*q*(q-35))
print("K ~ %.12f; h2 coefficients ~ %.9f %.9f %.9f"%(K,c0,c2,c4))


def check(N):
    s,w=roots_legendre(N)
    z=s[:,None]
    w=w[:,None]/(4*N)
    az=np.pi*np.arange(2*N)/N
    x=np.sqrt(1-z*z)*np.cos(az)
    rad,rw=roots_legendre(N)
    rad=(1+rad)/2
    rw=rw*rad**2/2
    h1=(5*z*z-1)/(2*q)
    h2=c0+c2*z*z+c4*z**4
    peak=wrong=0.
    for angle in np.linspace(0,np.pi/2,13):
        b=K*(np.cos(angle)*z+np.sin(angle)*x)
        # 4π-normalized constant, linear and quadratic moments:
        shell=np.cos(b)
        jac=shell-b*np.sin(b)/2
        base=0.
        first=np.sum(w*shell*h1)
        second=np.sum(w*(shell*(h2-h1*z*z/2)+jac*h1**2))
        for r,t in zip(rad,rw):
            osc=t*w*np.cos(b*r)
            base+=np.sum(osc)
            first-=np.sum(osc*(r*z)**2)/2
            second+=np.sum(osc*(r*z)**4)/24
        wrong=max(wrong,abs(second-np.sum(w*shell*c4*z**4)))
        peak=max(peak,abs(base),abs(first),abs(second))
    assert peak<2e-13 and wrong>1e-5
    print('13 angles, %d x %d x %d nodes: all three jets below 2e-13; omitting quartic detected'%(N,N,2*N))


if __name__=='__main__':
    for n in (18,32):
        check(n)

"""A floating-point cross-check, independent of Bessel evaluation and Legendre nodes."""
import numpy as np
from scipy.integrate import simpson
from scipy.special import betainc
assert __debug__

def estimate(n):
    x=np.linspace(-6,11,n+1)
    u=np.linspace(0,11,n+1)
    psi=np.exp(-.5*((x-1.65)/.58)**2-1.3j*x)
    # Integrate length first, then the cosine transform in the Bessel integral.
    core=simpson(psi[None,:]*np.exp(-4*np.outer(np.cosh(u),np.exp(-x/2))),x=x)
    s=np.linspace(0,np.sqrt(6.96),n+1)
    f=2*simpson(np.cos(2*np.outer(s,u))*core[None,:],x=u)
    window=betainc(4,4,np.clip(1-s**2/6.96,0,1))
    measure=s*np.sinh(2*np.pi*s)/np.pi**2
    mass=simpson(abs(f*window)**2*measure*np.exp(-.075*s*s),x=s)
    twice=simpson(abs(f*window)**2*measure*np.exp(-.15*s*s),x=s)
    assert abs(twice-.45620551)>.01
    print(n,"mass",f"{mass:.13g}","wrong double heat",f"{twice:.9g}")
    return mass
for n in [400,800]:
    assert abs(estimate(n)-.456205510981505855)<1e-10
print('PASS')

"""Interval computation of the cold vacuum mass. No sampling of the JT dynamics."""
from flint import arb,acb,ctx
from fractions import Fraction as F
import sys
assert __debug__
n,m,precision=(190,160,240) if len(sys.argv)==1 else tuple(map(int,sys.argv[1:]))
assert n>=190 and m>=160 and precision>=240
ctx.prec=precision
def error(length,rho,M,order):
    return 4*length*M*rho**(-2*order)/(1-1/rho)
def upper(x):
    return arb(x.numerator)/x.denominator
inner=error(28,F(4,3),10**8,n)+F(1,10**39)
outer=error(3,F(7,5),10**20,m)
pi=arb.pi()
S=arb("6.96").sqrt()
nodes=[]
for j in range(n):
    z,w=arb.legendre_p_root(n,j,weight=True)
    v=14*z
    x=arb('1.65')+arb('.58')*v
    g=acb(-v*v/2,-arb('1.3')*x).exp()
    nodes.append((acb(4*(-x/2).exp()),28*w*arb('.58')*g))
total=arb(0)
for j in range(m):
    t,w=arb.legendre_p_root(m,j,weight=True)
    s=S*(1+t)/2
    a=acb(0,2*s)
    val=sum((c*z.bessel_k(a) for z,c in nodes),acb(0))
    norm=abs(val)+arb(0,upper(inner))
    y=1-s*s/arb("6.96")
    l=y**4*(35+y*(-84+y*(70-20*y)))
    total+=w*l**2*(-arb('.075')*s*s).exp()*norm**2*s*(2*pi*s).sinh()/pi**2
total=total*S/2+arb(0,upper(outer))
print("orders",n,m,"mass",total,"norm",total.sqrt())
assert abs(total-arb("0.4562055109815058554722500"))<arb("1e-23")
print("PASS")

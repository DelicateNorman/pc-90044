"""Rational error budgets for #730. Uses no simulated matrix element."""
from fractions import Fraction as F
from math import factorial, isqrt
assert __debug__

def up_sqrt(x):
    return F(isqrt(x*10**50//1)+1,10**25)
def exp_up(x,n=40):
    assert 0<=x<n+2
    s=v=F(1)
    for j in range(1,n+1):
        v=v*x/j
        s+=v
    return s+v*x/(n+1)/(1-x/(n+2))
def exp_neg(x,n=30):
    assert x>=0
    return 1/sum(x**k/factorial(k) for k in range(n+1))

def norm_bound(t):
    return F(22,7)*up_sqrt(F(1,24))*exp_up(t/6)*(1+up_sqrt(t/F("18.84")))/t


hot=norm_bound(F(".075"))
tail=norm_bound(F(".015"))
assert hot<F("9.21") and tail<45
print("field bounds",float(hot),float(tail))

def weight(r,s,b,x2):
    return F(".2")*F(".975")*b*up_sqrt(F(r)**2+F(s)**2)*exp_neg(x2/(1-x2))

a=max(weight(*v) for v in [
    (".05179609672131554","-.998657681272435",F(5,9),F(3,5)),
    (".10744133330642712","-.06587399966303796",F(8,9),F(0)),
    (".14510917664915576",".3921061450718098",F(5,9),F(3,5))])
assert a<F(".025")
u=F(0)
for j in range(256):
    x=F(j,256)
    u+=exp_neg(x*x/(1-x*x),8)/256
assert u<F(".61")
print("node max and opening integral bounds",float(a),float(u))
assert F(".91")*F(".61")*F("9.21")**2<48
assert F(".025")*F("9.21")<F(".25")

def budget(E,N,M):
    leakage=F(".025")*45*exp_neg(F(".36")*E,160)
    pulse=F(".25")**(N+1)/factorial(N+1)
    opening=F(2,3)*exp_up(F(90),230)/4**M
    err=(1+leakage+pulse)**6*(1+opening)-1
    return leakage,pulse,opening,err*(2+err)

res=budget(128,14,96)
print("single leakage, Taylor, Chebyshev, trace bounds",*(f"{float(q):.10g}" for q in res))
assert res[-1]<F(41,10**20)
for case in [(106,14,96),(128,10,96),(128,14,94)]:
    assert budget(*case)[-1]>F(1,10**18)
    print("budget insufficient",case)
print("PASS")

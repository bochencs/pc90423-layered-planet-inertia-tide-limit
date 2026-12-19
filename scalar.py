"""Arithmetic for the enclosure, independent of the polynomial sign checker."""
import datetime
from flint import arb as R, ctx
ctx.prec=190
print(datetime.datetime.now(datetime.timezone.utc).isoformat())
a=R(35)/39
f0=R(7)/9
q=R(13)/2
lam=R(13)/7
ratio=32/(30*a**2*a.sqrt())/lam
C=R(21)/16*a**2*a.sqrt()
Dc=C-1
alpha=R(35)*R(1365).sqrt()/1664
kappa=R(20)/91
P0=alpha*kappa*kappa/720*(5/lam)**5
center=-R(650815)/10**7
lower=P0+Dc*center.exp()*a**(-R(39)/4)
print('P0',P0,'lower',lower)
# Check a fixed core with five mantles. Last f obtained from exact inertia.
ylist=[688363,874174,887613,898167,944358]
flist=[819889,809582,806488,803894]
x=R(1); fprev=R(1); z=R(2)/5; contrast=R(1)
for j,ratio_y in enumerate(ylist):
    y=R(ratio_y)/10**6
    f=R(flist[j])/10**6 if j<4 else (a-y**2*x)/(1-y**5-y**2*(1-y**3)*x)
    rel=f+(1-f)/y**3
    print('shell',j+1,'f',f,'jump',fprev-f/rel)
    assert 0<f<1 and fprev>f/rel
    fprev=f
    contrast*=rel
    x=f*(1-y**5)+rel*y**5*x
    v=z+3*f/(5*rel)
    z=1/(1+(1/v-1)*y**5)-3*f/5
assert (x-a).contains(0) and fprev>f0
D=C-3*a**2*a.sqrt()*z/(2*(1-z))
assert 0<D<Dc
upper=P0+contrast**q*D/(1-ratio*D)
print('contrast',contrast,'D',D,'upper',upper)
low=R(111444)/10**7
high=R(112388)/10**7
assert 0<low<lower<upper<high and high/low<R(101)/100
print('enclosure ratio',high/low)
print('PASS',datetime.datetime.now(datetime.timezone.utc).isoformat())

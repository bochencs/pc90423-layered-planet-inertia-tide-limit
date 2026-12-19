"""Independent verification from the radial equations and an exact-rational core.
No import from barrier.py, scalar.py or their numerical dependencies is needed.
"""
from fractions import Fraction as Q
from math import isqrt, factorial
import sympy as sp
if not __debug__: raise RuntimeError("Use with assertions enabled")

def identities():
    x,f,z,D,v=sp.symbols('x f z D v',positive=True)
    a=sp.Rational(35,39)
    C=sp.Rational(21,16)*a**sp.Rational(5,2)
    # derivatives in log radius, then ds/d log r = -3 f
    xr=(5-3*x)*f-2*x
    fr=3*f*(1-f)
    zr=5*z*(1-z)+sp.Rational(6,5)*f*(1-5*z)
    def radial(u):
        return sum(sp.diff(u,i)*h for i,h in [(x,xr),(f,fr),(z,zr)])
    vs=z+3*f/5
    assert sp.factor(radial(vs)-5*vs*(1-vs))==0
    assert sp.factor((3-3*f+3*xr/(2*x))/(3*f)-5*(1/x-1)/2)==0
    G=3*x**sp.Rational(5,2)*z/(2*(1-z))
    flux=(18*x**5+(125-111*x)*x**sp.Rational(3,2)*G-32*G**2)/(30*x**sp.Rational(5,2))
    assert sp.factor(radial(G)/(3*f)-flux)==0
    H=sp.cancel(-xr/(3*f))
    f0=sp.solve(H.subs(x,a),f)[0]
    assert f0==sp.Rational(7,9)
    assert sp.simplify(((f0-1)*sp.diff(H,f)).subs({x:a,f:f0}))==sp.Rational(20,91)
    zd=2*(C-D)/(3*x**sp.Rational(5,2)+2*(C-D))
    drift=sp.cancel(flux.subs(z,zd))
    w=-drift.subs(D,0)
    assert sp.simplify(w.subs(x,a))==sp.simplify(w.diff(x).subs(x,a))==0
    assert sp.simplify(w.diff(x,2).subs(x,a)/2)==35*sp.sqrt(1365)/1664
    assert sp.simplify(drift.diff(D).subs({x:a,D:0}))==sp.Rational(13,7)
    b=v**2/2-v/2+sp.Rational(1,12)
    assert [sp.integrate(h,(v,0,1)) for h in (b,b*v,b*b)]==[0,0,sp.Rational(1,720)]
    print('PASS radial identities, double zero, curvature, propagation rate and affine projection')

def core():
    a=Q(35,39)
    yids=[688363,874174,887613,898167,944358]
    fids=[819889,809582,806488,803894]
    # Keep physical radii and densities. Set central density and radius to one temporarily.
    m=i=rad=density=Q(1)
    z=Q(2,5)
    for j,key in enumerate(yids):
        y=Q(key,10**6)
        r1=rad/y
        mass_increment=r1**3-rad**3
        inertia_increment=r1**5-rad**5
        if j<4:
            # Prescribed ratio to the mean inside the new outer radius.
            k=Q(fids[j],10**6)
            dens=k*m/(r1**3-k*mass_increment)
        else:
            dens=(a*r1**2*m-i)/(inertia_increment-a*r1**2*mass_increment)
        assert 0<dens<density
        density=dens
        v0=z+Q(3,5)*density*rad**3/m
        m+=density*mass_increment
        i+=density*inertia_increment
        rad=r1
        frac=density*rad**3/m
        z=1/(1+(1/v0-1)*y**5)-Q(3,5)*frac
        assert Q(2,5)<=z<1
    assert i==a*rad**2*m and frac>Q(7,9)
    R=rad**3/m
    print('PASS exact inertia equality, five strict density drops and terminal fraction')
    unit=10**70
    def sq(u):
        s=isqrt(u.numerator*unit*unit//u.denominator)
        return Q(s,unit),Q(s+1,unit)
    alo,ahi=sq(a)
    rtlo,rthi=sq(Q(1365))
    clo=Q(21,16)*a*a*alo
    chi=Q(21,16)*a*a*ahi
    fac=Q(35,1664)*Q(20,91)**2*Q(35,13)**5/720
    coef=Q(21,16)-Q(3,2)*z/(1-z)
    assert coef>0
    D=coef*a*a*ahi
    assert D<clo-1
    beta=Q(32,30)*Q(7,13)/(a*a*alo)
    assert beta*(chi-1)<1
    upper=rthi*fac+R**6*sq(R)[1]*D/(1-beta*D)
    # Lower Taylor sum for exp(-a), with 0<a<1 and odd last degree.
    v=-Q(650815,10**7)
    exp_lower=sum(v**k/factorial(k)for k in range(24))
    lower=rtlo*fac+(clo-1)*exp_lower*sq(alo)[0]/a**10
    assert Q(111444,10**7)<lower<upper<Q(112388,10**7)
    assert Q(112388,111444)<Q(100848,100000)
    print('PASS rational sandwich in units 10^-15',lower*10**15//1,-((-upper)*10**15//1))
if __name__=='__main__':
    identities()
    core()


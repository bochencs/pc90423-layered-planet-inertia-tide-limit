"""Sign certificate for the clipped logarithmic comparison function.

Only exact integer operations, including the sign tests over Q(sqrt(1365)).
NumPy tensor operations use dtype=object and Python integers.
"""
import datetime
from math import comb, factorial, isqrt, lcm
from functools import lru_cache
import numpy as np
import sympy as sp
from sympy.polys.rings import ring
K=sp.QQ.algebraic_field(sp.sqrt(1365))
R,H,J,T=ring("H,J,T",K)
u0=R(K.unit)/39
du=1-u0
C=u0**5*21/16
Dc=C-1
coeff=[-832247,-636385,636385,-2627196,312771,400607,-548844,4721087,3028004,27569,153820,-716786,-7775387,-987464,4253250]
powers=[(1,0,0)]+[(i,j,k) for i in range(4) for j in range(4-i) for k in range(2) if 2<=i+j<=3]
def evaluate(y,d,t,diff=None):
    out=R.zero
    for cf,p in zip(coeff,powers,strict=True):
        q=list(p)
        if diff is not None:
            cf*=q[diff]
            if not cf:continue
            q[diff]-=1
        out+=d**q[0]*y**q[1]*(t if q[2] else R.one)*cf
    return out/10**7

def polys(y,d,u,clipx=False,clipd=False):
    x=u**2
    f=x*(1-T)
    t=1-f
    pd,py,pt=[evaluate(y,d,t,i) for i in range(3)]
    G=C-Dc*d
    F=(18*x**5+(125-111*x)*u**3*G-32*G**2)/((30*Dc).LC)
    drift=R.zero if clipd else F*(1+d*pd)
    W=u**3*(1-x)*d*65/4-drift-u**5*d*t*pt
    if not clipx:
        W=W*f+u**4*d*((R(5)/3-x)*f-2*x/3)*py/((2*du).LC)
    return W,pt

@lru_cache(None)
def power_to_bern(n):
    # Multiply by n! to clear all denominators from binomial inversions.
    return np.array([[comb(i,j)*(factorial(n)//comb(n,j)) for j in range(n+1)] for i in range(n+1)],dtype=object)

@lru_cache(None)
def left_matrix(n):
    return np.array([[comb(i,j)*(1<<(n-i)) for j in range(n+1)] for i in range(n+1)],dtype=object)

def apply(a,m,k):
    return np.moveaxis(np.tensordot(m,a,axes=(1,k)),0,k)

def integer_lower(P):
    shape=tuple(int(v)+1 for v in P.degrees())
    a=np.zeros(shape,dtype=object)
    b=np.zeros(shape,dtype=object)
    denominator=1
    for v in P.values():
        for c in v.to_list():denominator=lcm(denominator,int(c.denominator))
    for k,v in P.items():
        vals=[int(c.numerator)*(denominator//int(c.denominator)) for c in v.to_list()]
        a[k]=vals[-1]
        if len(vals)==2:b[k]=vals[0]
    for j,n in enumerate(shape):
        m=power_to_bern(n-1)
        a=apply(a,m,j)
        b=apply(b,m,j)
        denominator*=factorial(n-1)
    scale=10**22
    for k in np.ndindex(shape):
        u=a[k]*scale
        v=b[k]*scale
        root=isqrt(v*v*1365)
        a[k]=(u+(root if v>=0 else -root-1))//denominator
        assert type(a[k]) is int
    return a

def split(a,axis):
    left=left_matrix(a.shape[axis]-1)
    return apply(a,left,axis),apply(a,left[::-1,::-1],axis)

def positive(a,depth=0,box=((0.,1.),)*3):
    if a.min()>=0:return 1,depth
    if depth>60 or a.max()<0:
        raise ValueError(('failed',box,a.min(),a.max()))
    varying=[i for i,n in enumerate(a.shape) if n>1]
    i=varying[depth%len(varying)]
    u,v=box[i];m=(u+v)/2
    vals=[positive(child,depth+1,box[:i]+(b,)+box[i+1:]) for child,b in zip(split(a,i),((u,m),(m,v)))]
    return sum(t[0] for t in vals),max(t[1] for t in vals)

def prove(name,P,divide=False):
    if divide:
        assert all(k[0]>=2 for k in P)
        P=P.exquo(H**2)
    mat=integer_lower(P)
    count,depth=positive(mat)
    print(name,'degree',P.degrees(),'leaves',count,'depth',depth,flush=True)
def run():
    print(datetime.datetime.now(datetime.timezone.utc).isoformat(),sp.__version__,np.__version__,flush=True)
    W_num=-(18*H**10+(125-111*H**2)*H**3*C-32*C**2)
    W_scaled=W_num.exquo((H-u0)**2)
    assert integer_lower(W_scaled).min()>0
    print('W positive off the double root')
    center=evaluate(R.one,R.one,R.zero)
    print('center polynomial',center)
    assert center==-R(650815)/10**7
    # Triangulate each of the two rectangles touching y=d=0.
    for s in (R.one,-R.one/2):
        for y,d in ((s*H,H*J),(s*H*J,H)):
            u=u0+du*y
            w,pt=polys(y,d,u)
            prove(('main',str(y),str(d)),w,True)
            prove(('jump',str(y),str(d)),pt,True)
    y=(3*H-1)/2
    prove('d clipped',polys(y,R.one,u0+du*y,clipd=True)[0])
    y=-R.one/2
    u=(u0+du*y)*H
    prove('y clipped',polys(y,J,u,clipx=True)[0])
    prove('both clipped',polys(y,R.one,u,clipx=True,clipd=True)[0])
    print('PASS',datetime.datetime.now(datetime.timezone.utc).isoformat())
if __name__=='__main__':run()

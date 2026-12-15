"""M=G=c=1 in all metric functions. Areal gauge for spherical models.
Kerr uses BL radius, signed a relative to positive orbital direction.
"""
import math
import numpy as np
import sympy as s
from functools import lru_cache
from scipy.optimize import brentq
from scipy.integrate import quad
GM_SUN=1.3271244e20
C_LIGHT=299792458.
K0=1/(2*math.pi*6**1.5)
C0=3*math.sqrt(3)*math.pi
def scales(m):
    if not math.isfinite(m) or m<=0:raise ValueError("mass")
    return GM_SUN*m/C_LIGHT**2,GM_SUN*m/C_LIGHT**3
def spin(a):
    if not math.isfinite(a) or abs(a)>=1:raise ValueError("open Kerr domain |a|<1")
    return a
def kerr_isco(a):
    a=spin(a)
    z1=1+(1-a*a)**(1/3)*((1+a)**(1/3)+(1-a)**(1/3))
    z2=math.sqrt(3*a*a+z1*z1)
    return 3+z2-np.sign(a)*math.sqrt(max(0,(3-z1)*(3+z1+2*z2)))
def kerr_isco_independent(a):
    a=spin(a)
    return brentq(lambda x:x*x-6*x+8*a*math.sqrt(x)-3*a*a,1+math.sqrt(1-a*a),10,xtol=1e-13)
def kerr_orbit(x,a):
    a=spin(a)
    if x<kerr_isco(a)-1e-10:raise ValueError("stable circular branch required")
    o=1/(x**1.5+a)
    rr=1-6/x+8*a/x**1.5-3*a*a/x**2
    th=1-4*a/x**1.5+3*a*a/x**2
    E=(1-2/x+a/x**1.5)/math.sqrt(1-3/x+2*a/x**1.5)
    return dict(omega=o,radial2=o*o*rr,vertical2=o*o*th,efficiency=1-E,
                periastron=o-o*math.sqrt(max(0,rr)),nodal=o-o*math.sqrt(th))
r,u=s.symbols("r u",positive=True)
zc=brentq(lambda z:np.expm1(z)-3*z,1,3);xc=2*(-np.expm1(-zc))
CAPS={"schwarzschild":0.,"hayward":4/(3*math.sqrt(3)),"bardeen":4/(3*math.sqrt(3)),
"dymnikova":math.sqrt(xc**3/(2*zc)),"simpson_visser":2.,"reissner_nordstrom":1.}
@lru_cache(None)
def expressions(name):
    if name=="schwarzschild":A=1-2/r
    elif name=="hayward":A=1-2*r*r/(r**3+2*u*u)
    elif name=="bardeen":A=1-2*r*r/(r*r+u*u)**s.Rational(3,2)
    elif name=="dymnikova":A=1-2/r*(1-s.exp(-r**3/(2*u*u)))
    elif name=="simpson_visser":A=1-2/r
    elif name=="reissner_nordstrom":A=1-2/r+u*u/r**2
    else:raise ValueError(name)
    B=1/A if name!="simpson_visser" else r*r/((r*r-u*u)*A)
    return A,B
@lru_cache(None)
def funcs(name):
    A,B=expressions(name)
    return s.lambdify((r,u),(A,B,s.diff(A,r),s.diff(A,r,2)),"numpy")
def check(name,p):
    if not math.isfinite(p) or p<0 or (p>0 and p>=CAPS[name]):raise ValueError("parameter")
def jets(name,x,p):
    check(name,p)
    return funcs("schwarzschild" if p==0 else name)(x,p)
def horizon(name,p):
    check(name,p)
    if p==0 or name=="simpson_visser":return 2.
    if name=="reissner_nordstrom":return 1+math.sqrt(1-p*p)
    # use lapse only at horizon, avoiding reciprocal pole
    A=s.lambdify((r,u),expressions(name)[0],"numpy")
    lo={"hayward":(4*p*p)**(1/3),"bardeen":math.sqrt(2)*p,
        "dymnikova":(2*p*p*zc)**(1/3)}[name]
    return brentq(lambda x:A(x,p),lo,3.,xtol=1e-13)
def orbit(name,x,p):
    A,B,Ap,App=map(float,jets(name,x,p))
    if min(A,B,Ap,2*A-x*Ap)<=0:raise ValueError("no physical circular timelike orbit")
    o2=Ap/(2*x);k2=(App-2*Ap*Ap/A+3*Ap/x)/(2*B)
    E=math.sqrt(2*A*A/(2*A-x*Ap))
    return dict(omega2=o2,radial2=k2,vertical2=o2,efficiency=1-E)
def landmarks(name,p):
    rh=horizon(name,p)
    def photon(x):
        A,B,Ap,App=jets(name,x,p);return 2*A-x*Ap
    rp=brentq(photon,rh+1e-8,10)
    def stability(x):
        A,B,Ap,App=jets(name,x,p);return x*A*App+3*A*Ap-2*x*Ap*Ap
    ri=brentq(stability,rp+1e-8,20)
    o=orbit(name,ri,p)
    return dict(R_horizon=rh,R_isco=ri,K_norm=math.sqrt(o["omega2"])/(2*math.pi*K0),
        shadow_norm=rp/math.sqrt(jets(name,rp,p)[0])/(3*math.sqrt(3)),
        efficiency=o["efficiency"],horizon_area_norm=(rh/2)**2)
def deflection(name,p,turn):
    """Scattering orbit from infinity, outer turning radius above photon sphere."""
    A=jets(name,turn,p)[0];b=turn/math.sqrt(A)
    def integrand(t):
        x=(1-t*t)/turn;R=1/x
        a,B,_,_=jets(name,R,p)
        Q=1/b**2-a*x*x
        return 2*t/turn*math.sqrt(a*B)/math.sqrt(Q)
    if turn<=3.5:raise ValueError("benchmark requires turn >3.5")
    return 2*quad(integrand,0,1,epsabs=1e-9)[0]-math.pi

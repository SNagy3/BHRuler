"""Grey test-fluid emission, radial free fall from rest at infinity.
Not a self-consistent fluid, disk, spectrum or instrument model.
"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from .geometry import jets,horizon
from .optics import ray,critical_impact
def emitter_frequency(A,b,r,future_radial_sign):
    """E=1 future-directed photon; local nu=-k.u, emitter energy per mass=1."""
    if not 0<A<=1:raise ValueError("free-fall exterior domain")
    z=1-A*b*b/r**2
    return (1+future_radial_sign*math.sqrt(max(0,(1-A)*z)))/A
def coefficients(r,power):
    t=np.clip((r-3)/9,0,1)
    shell=256*t**4*(1-t)**4
    return shell*(r/6)**(-power),shell
def transfer_infall(model,u,b,observer=50.,opacity=.02,power=2.,step=.0125):
    if opacity<0 or step<=0 or observer<=12:raise ValueError("domain")
    tr=ray(model,u,b,observer=observer,max_step=step)
    if tr["status"]=="unresolved":raise ValueError("unresolved ray")
    r=tr["r"];p=tr["phi"];rm=2/(1/r[:-1]+1/r[1:])
    A=np.asarray([jets(model,x,u)[0] for x in rm]);Ao=jets(model,observer,u)[0]
    # Backward trace is opposite the future photon direction.
    direction=-np.sign(np.diff(r))
    nu=(1+direction*np.sqrt(np.maximum(0,(1-A)*(1-A*b*b/rm**2))))/A
    g=1/(math.sqrt(Ao)*nu)
    dl=nu*rm**2/b*np.diff(p);j,s=coefficients(rm,power)
    tau=opacity*s*dl
    fac=np.ones_like(tau);np.divide(-np.expm1(-tau),tau,out=fac,where=tau>0)
    I=np.sum(np.exp(-np.r_[0.,np.cumsum(tau[:-1])])*g**3*j*dl*fac)
    return dict(intensity=float(I),tau=float(tau.sum()),status=tr["status"])
def thin_reference(model,u,b,observer=50.,power=2.):
    """Independent radial quadrature, optically thin only, noncritical rays."""
    bc=critical_impact(model,u)
    if abs(b/bc-1)<1e-5:raise ValueError("critical ray")
    Ao=jets(model,observer,u)[0]
    if b<bc:
        turn=horizon(model,u);signs=[1]
    else:
        def photon(r):
            A,B,Ap,App=jets(model,r,u);return 2*A-r*Ap
        rp=brentq(photon,horizon(model,u)+1e-6,10)
        turn=brentq(lambda r:1-jets(model,r,u)[0]*b*b/r**2,rp,observer)
        signs=[1,-1]
    low=max(turn,3.);high=12.
    if low>=high:return 0.
    def f(t,sgn):
        r=low+(high-low)*t*t
        A,B,*_=jets(model,r,u);Q=1-A*b*b/r**2
        nu=emitter_frequency(A,b,r,sgn);g=1/(math.sqrt(Ao)*nu)
        j,_=coefficients(r,power)
        return g**3*j*nu*math.sqrt(A*B)/math.sqrt(Q)*2*(high-low)*t
    return sum(quad(lambda t:f(t,s),0,1,epsabs=1e-9)[0] for s in signs)

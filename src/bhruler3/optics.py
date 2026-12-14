"""Vacuum geometric optics in M=1; no emissivity, plasma or detector model."""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
from scipy.ndimage import gaussian_filter
from .geometry import jets,landmarks,horizon,spin
def critical_impact(model,u):
    return 3*math.sqrt(3)*landmarks(model,u)["shadow_norm"]
def ray(model,u,b,observer=50.,rtol=1e-9,max_step=.05):
    """Equatorial inward null ray in areal coordinates, E=1, L=b.
    Integrate inverse radius vs azimuth; stop at near-horizon cutoff or observer.
    A finite integration budget may return unresolved, never relabel it captured."""
    if b<=0 or observer<=10:raise ValueError("positive b and distant observer required")
    rh=horizon(model,u);start=1/observer;end=1/(rh+1e-4)
    def F(x):
        A,B,_,_=jets(model,1/x,u)
        return (1/b**2-A*x*x)/(A*B)
    if F(start)<=0:raise ValueError("direction unavailable")
    def rhs(phi,y):
        x,q=y
        # AB=1 except SV in areal gauge, where 1/(AB)=1-u² x².
        A,B,Ap,_=jets(model,1/x,u)
        f=1/b**2-A*x*x;fp=Ap-2*A*x
        g=1-u*u*x*x if model=="simpson_visser" else 1.
        gp=-2*u*u*x if model=="simpson_visser" else 0.
        return [q,(fp*g+f*gp)/2]
    def capture(t,y):return y[0]-end
    capture.terminal=True;capture.direction=1
    def escape(t,y):return y[0]-start
    escape.terminal=True;escape.direction=-1
    sol=solve_ivp(rhs,(0,80),[start,math.sqrt(F(start))],events=[capture,escape],rtol=rtol,atol=rtol/100,max_step=max_step)
    status="captured" if len(sol.t_events[0]) else "escaped" if len(sol.t_events[1]) else "unresolved"
    residual=max(abs(q*q-F(x)) for x,q in zip(*sol.y))
    return dict(status=status,phi=sol.t,r=1/sol.y[0],residual=float(residual))
def shadow_mask(model,u,n=201,extent=8.,blur_pixels=0.):
    """Asymptotic impact-plane geometric capture mask, not an emission image."""
    x=np.linspace(-extent,extent,n);X,Y=np.meshgrid(x,x)
    mask=(X*X+Y*Y<=critical_impact(model,u)**2).astype(float)
    return x,gaussian_filter(mask,blur_pixels) if blur_pixels>0 else mask
def kerr_shadow(a,inc=math.pi/2,n=2001):
    """Analytic spherical photon orbit critical curve at infinity."""
    spin(a)
    if not 0<inc<math.pi:raise ValueError("exclude polar coordinate singularity")
    if abs(a)<1e-8:
        t=np.linspace(0,2*math.pi,n);return 3*math.sqrt(3)*np.cos(t),3*math.sqrt(3)*np.sin(t)
    lo=2*(1+math.cos(2/3*math.acos(-abs(a))));hi=2*(1+math.cos(2/3*math.acos(abs(a))))
    r=np.linspace(lo,hi,n);xi=(r*r*(r-3)+a*a*(r+1))/(a*(1-r))
    eta=r**3*(4*a*a-r*(r-3)**2)/(a*a*(r-1)**2)
    beta2=eta+a*a*math.cos(inc)**2-xi*xi/math.tan(inc)**2
    keep=beta2>=-1e-10;x=-xi[keep]/math.sin(inc);y=np.sqrt(np.maximum(0,beta2[keep]))
    return np.r_[x,x[::-1]],np.r_[y,-y[::-1]]
def scattering_time(model,u,turn,observer):
    """Round-trip Killing coordinate time from observer to turning point.
    Not a Shapiro delay until a matched reference is subtracted."""
    if observer<=turn or turn<=3.5:raise ValueError("domain")
    b=turn/math.sqrt(jets(model,turn,u)[0]);span=observer-turn
    def f(t):
        r=turn+span*t*t;A,B,_,_=jets(model,r,u)
        q=1-A*b*b/r**2
        return 2*span*t*math.sqrt(B/A)/math.sqrt(q)
    return 2*quad(f,0,1,epsabs=1e-8)[0]
def static_redshift(model,u,r):
    return math.sqrt(jets(model,r,u)[0])

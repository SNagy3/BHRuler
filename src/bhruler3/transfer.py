"""Unpolarized, no-scattering toy transfer along spherical null rays.
Static supported emitters, grey absorption, fixed observed frequency.
No plasma dynamics, Doppler model, or instrument calibration.
"""
import numpy as np
import math
from scipy.ndimage import gaussian_filter
from .geometry import jets
from .optics import ray
def slab(j,alpha,length):
    if min(j,alpha,length)<0:raise ValueError("nonnegative coefficients")
    return j*length if alpha==0 else j*(-math.expm1(-alpha*length))/alpha
def transfer(model,u,b,observer=50.,opacity=.02,power=2.,step=.025):
    if opacity<0 or step<=0:raise ValueError("domain")
    trace=ray(model,u,b,observer=observer,max_step=step)
    if trace["status"]=="unresolved":raise ValueError("unresolved ray")
    ph=trace["phi"];r=trace["r"];rm=2/(1/r[:-1]+1/r[1:])
    A=np.asarray([jets(model,x,u)[0] for x in rm]);Ao=jets(model,observer,u)[0]
    g=np.sqrt(A/Ao)
    # Smooth static shell avoids the horizon and observer; arbitrary emissivity units.
    t=np.clip((rm-3.)/9.,0,1);shell=256*t**4*(1-t)**4
    j=shell*(rm/6)**(-power);alpha=opacity*shell
    dl=rm**2/b*np.diff(ph)/np.sqrt(A)
    tau=alpha*dl
    attenuation=np.exp(-np.r_[0.,np.cumsum(tau[:-1])])
    factor=np.ones_like(tau);np.divide(-np.expm1(-tau),tau,out=factor,where=tau>0)
    intensity=float(np.sum(attenuation*g**3*j*dl*factor))
    return dict(intensity=intensity,tau=float(tau.sum()),status=trace["status"],residual=trace["residual"])
def image(model,u,n=81,extent=9.,opacity=.02,blur=1.,noise=0.,seed=42):
    # Radial symmetry: solve 1D profiles then interpolate screen pixels.
    b=np.linspace(.03,extent*math.sqrt(2),2*n+1)
    y=np.array([transfer(model,u,x,opacity=opacity)["intensity"] for x in b])
    x=np.linspace(-extent,extent,n);X,Y=np.meshgrid(x,x)
    raw=np.interp(np.hypot(X,Y),b,y)
    out=gaussian_filter(raw,blur) if blur>0 else raw.copy()
    if noise:out+=noise*raw.max()*np.random.default_rng(seed).normal(size=out.shape)
    return x,raw,out

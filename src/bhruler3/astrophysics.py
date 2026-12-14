"""Explicit model assumptions; no measured quantities implied."""
import math
import numpy as np
from .geometry import scales,spin,kerr_isco,kerr_orbit,GM_SUN,C_LIGHT
def hills_equatorial(a,mstar=1.,rstar=1.,eta=1.):
    """Mummery 2024 Eq.64, signed spin relative to equatorial stellar orbit.
    Solar radius nominal 6.957e8 m. Not the arbitrary-inclination maximum."""
    spin(a)
    if min(mstar,rstar,eta)<=0:raise ValueError("stellar inputs")
    return math.sqrt(5*(6.957e8*rstar)**3*C_LIGHT**6/(eta*GM_SUN**3*mstar))/(1+math.sqrt(1-a))**3
def bz(m,a,flux_G_cm2,kappa=.05):
    """CGS magnetic flux convention; high-spin correction from GRMHD fits."""
    spin(a)
    if flux_G_cm2<0 or kappa<=0:raise ValueError("flux")
    rg,tg=scales(m);x=a/(2*(1+math.sqrt(1-a*a)))
    return kappa/(4*math.pi*C_LIGHT*100)*flux_G_cm2**2*(x/tg)**2*(1+1.38*x*x-9.2*x**4)
def mdot(lam,coef,mode):
    if lam<0 or coef<=0:raise ValueError("accretion")
    if mode=="eta":return lam/coef
    if mode=="adaf":return math.sqrt(lam/coef)
    raise ValueError(mode)
def uncertainty(mean,cov,n=10000,seed=47):
    """Gaussian log mass and signed spin, rejected outside physical domain."""
    draws=np.random.default_rng(seed).multivariate_normal(mean,cov,n,check_valid="raise")
    valid=draws[np.abs(draws[:,1])<1]
    values=np.array([1/(2*math.pi*(kerr_isco(a)**1.5+a)*scales(math.exp(m))[1]) for m,a in valid])
    return dict(accepted=len(valid),requested=n,frequency_quantiles=np.quantile(values,[.16,.5,.84]).tolist())

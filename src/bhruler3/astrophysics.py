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

def hills_inclined(a,psi,mstar=1.,rstar=1.,eta=1.):
    """Mummery 2024 equations 62-64; psi in [0,pi/2], signed spin.
    Select outermost IBSO root, subextremal domain. Not a TDE probability."""
    from scipy.optimize import brentq
    spin(a)
    if not 0<=psi<=math.pi/2 or min(mstar,rstar,eta)<=0:raise ValueError("domain")
    co=math.cos(psi)**2;si=math.sin(psi)
    def poly(x):
        return x**4-4*x**3-a*a*(1-3*co)*x*x+a**4*co+4*a*si*math.sqrt(x**5-a*a*x**3*co)
    grid=np.linspace(1+math.sqrt(1-a*a)+1e-10,8.,501)
    roots=[brentq(poly,x,y,xtol=1e-13) for x,y in zip(grid[:-1],grid[1:]) if poly(x)*poly(y)<0]
    if not roots:raise ValueError("IBSO unresolved")
    x=max(roots)
    bracket=1+6*x/(x*x-a*a*co)+3*a*a/(2*x*x)-6*a*si/math.sqrt(x**3-a*a*x*co)
    return dict(chi=x,hills_msun=math.sqrt(2*(6.957e8*rstar)**3*C_LIGHT**6/(eta*GM_SUN**3*mstar)*bracket)/x**1.5)

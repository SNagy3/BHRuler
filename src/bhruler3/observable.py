"""Synthetic observable models; not an instrument-specific likelihood."""
import numpy as np
import math
from scipy.special import logsumexp
from .geometry import kerr_orbit,scales,kerr_isco
def qpo(m,a,r):
    f=kerr_orbit(r,a);tg=scales(m)[1];scale=1/(2*math.pi*tg)
    return np.array([f["omega"],f["periastron"],f["nodal"]])*scale
def posterior_grid(obs,sigma,masses,spins,radii):
    """Uniform discrete priors, known radius grid, RPM hypothesis.
    No astrophysical QPO model selection or empirical calibration."""
    obs=np.asarray(obs);sigma=np.asarray(sigma)
    if np.any(sigma<=0):raise ValueError("uncertainties")
    rows=[]
    for m in masses:
        for a in spins:
            for r in radii:
                if r>=kerr_isco(a):
                    chi=np.sum(((qpo(m,a,r)-obs)/sigma)**2);rows.append([m,a,r,-chi/2])
    x=np.asarray(rows);x[:,3]=np.exp(x[:,3]-logsumexp(x[:,3]))
    return x

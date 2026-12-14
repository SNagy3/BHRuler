"""Conditional finite-interval areal-gauge inverse with known A at upper endpoint."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import UnivariateSpline
def reconstruct(r,omega2,kappa2,A_outer,smoothing=0.):
    r=np.asarray(r,float);o=np.asarray(omega2,float);k=np.asarray(kappa2,float)
    if len(r)<5 or np.any(np.diff(r)<=0) or np.any(o<=0) or np.any(k<=0) or A_outer<=0:raise ValueError("domain")
    fit=UnivariateSpline(r,2*r*o,s=smoothing)
    Ap=fit(r);App=fit.derivative()(r)
    primitive=fit.antiderivative()
    A=A_outer+primitive(r)-primitive(r[-1])
    B=(App-2*Ap*Ap/A+3*Ap/r)/(2*k)
    return A,B
def exact_jets(r,omega2,domega2,kappa2,A):
    Ap=2*r*omega2;App=2*omega2+2*r*domega2
    return (App-2*Ap*Ap/A+3*Ap/r)/(2*kappa2)

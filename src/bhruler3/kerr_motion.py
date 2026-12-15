"""Separated Kerr potentials, Mino-time r/theta integration.
BL coordinates, E,Lz,Q specified; mass2=0 null or 1 timelike."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from .geometry import spin
def potentials(r,th,a,E,L,Q,mass2):
    d=r*r-2*r+a*a;P=E*(r*r+a*a)-a*L;U=mass2*r*r+(L-a*E)**2+Q
    R=P*P-d*U;Rp=4*E*r*P-(2*r-2)*U-2*mass2*r*d
    s=math.sin(th);c=math.cos(th)
    T=Q-c*c*(a*a*(mass2-E*E)+L*L/s**2)
    Tp=2*c*s*a*a*(mass2-E*E)+2*L*L*c/s**3
    return R,T,Rp,Tp
def integrate(a,E,L,Q,r0,theta0,span,mass2=1,radial_sign=-1,polar_sign=1):
    spin(a);rh=1+math.sqrt(1-a*a)
    if r0<=rh+1e-4 or not .001<theta0<math.pi-.001 or span<=0 or mass2 not in (0,1):raise ValueError("domain")
    R,T,_,_=potentials(r0,theta0,a,E,L,Q,mass2)
    if min(R,T)<-1e-9:raise ValueError("forbidden initial point")
    def rhs(t,y):
        r,th,p,q,_,_=y;d=r*r-2*r+a*a;P=E*(r*r+a*a)-a*L
        _,_,Rp,Tp=potentials(r,th,a,E,L,Q,mass2)
        return [p,q,Rp/2,Tp/2,a*(L-a*E*math.sin(th)**2)+(r*r+a*a)*P/d,L/math.sin(th)**2-a*E+a*P/d]
    def stop(t,y):return min(y[0]-rh-1e-4,y[1]-.001,math.pi-.001-y[1],1000-y[0])
    stop.terminal=True;stop.direction=-1
    sol=solve_ivp(rhs,(0,span),[r0,theta0,radial_sign*math.sqrt(max(R,0)),polar_sign*math.sqrt(max(T,0)),0,0],events=stop,rtol=1e-10,atol=1e-11,max_step=.005)
    residual=max(max(abs(p*p-R)/(1+abs(R)),abs(q*q-T)/(1+abs(T))) for r,th,p,q,_,_ in sol.y.T for R,T,_,_ in [potentials(r,th,a,E,L,Q,mass2)])
    return sol,residual

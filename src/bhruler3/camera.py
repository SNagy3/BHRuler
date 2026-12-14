"""Finite-radius ZAMO camera and Kerr null integration in Mino time.
Screen coordinates are local direction cosines times observer radius.
Axis and horizon cutoffs are explicit; unresolved rays are retained.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from .geometry import spin
from .kerr_motion import potentials
def camera_constants(a,theta,r,alpha,beta):
    spin(a)
    if not .01<theta<math.pi-.01 or r<=1+math.sqrt(1-a*a):raise ValueError("camera")
    nphi=-alpha/r;nth=beta/r
    if nphi*nphi+nth*nth>=1:raise ValueError("outside camera")
    S=r*r+a*a*math.cos(theta)**2;D=r*r-2*r+a*a
    G=(r*r+a*a)**2-a*a*D*math.sin(theta)**2
    lapse=math.sqrt(S*D/G);omega=2*a*r/G
    L=math.sqrt(G/S)*math.sin(theta)*nphi;E=lapse+omega*L
    Q=S*nth*nth+math.cos(theta)**2*(L*L/math.sin(theta)**2-a*a*E*E)
    return E,L,Q,math.copysign(1,nth)
def trace(a,theta,alpha,beta,r=40.,rtol=1e-12):
    E,L,Q,sgn=camera_constants(a,theta,r,alpha,beta)
    R,T,_,_=potentials(r,theta,a,E,L,Q,0)
    if min(R,T)<-1e-8:raise ValueError("forbidden start")
    rh=1+math.sqrt(1-a*a)
    def rhs(t,y):
        R,T,Rp,Tp=potentials(y[0],y[1],a,E,L,Q,0)
        return [y[2],y[3],Rp/2,Tp/2]
    def cap(t,y):return y[0]-rh-1e-4
    def esc(t,y):return y[0]-r
    def pole(t,y):return min(y[1]-.001,math.pi-.001-y[1])
    cap.terminal=esc.terminal=pole.terminal=True
    cap.direction=-1;esc.direction=1;pole.direction=-1
    sol=solve_ivp(rhs,(0,20),[r,theta,-math.sqrt(max(0,R)),sgn*math.sqrt(max(0,T))],events=[cap,esc,pole],method='DOP853',rtol=rtol,atol=rtol/100,max_step=.002)
    status="captured" if len(sol.t_events[0]) else "escaped" if len(sol.t_events[1]) else "unresolved"
    residual=max(max(abs(p*p-R)/(1+abs(R)),abs(q*q-T)/(1+abs(T))) for rr,th,p,q in sol.y.T for R,T,_,_ in [potentials(rr,th,a,E,L,Q,0)])
    return dict(status=status,residual=float(residual),r=sol.y[0],theta=sol.y[1])

import math
import numpy as np
import pytest
from bhruler3.optics import *
from bhruler3.kerr_motion import integrate
from bhruler3.observable import qpo,posterior_grid
@pytest.mark.parametrize("model,u",[("schwarzschild",0.),("hayward",.5),("bardeen",.5),("simpson_visser",1.5),("reissner_nordstrom",.7),("dymnikova",.9)])
def test_capture(model,u):
    b=critical_impact(model,u)
    for ratio,status in [(.98,"captured"),(1.02,"escaped")]:
        a=ray(model,u,b*ratio)
        assert a["status"]==status and a["residual"]<1e-7
def test_kerr_shadow():
    x,y=kerr_shadow(0.)
    assert np.max(abs(x*x+y*y-27))<1e-12
    x,y=kerr_shadow(.9);xx,yy=kerr_shadow(-.9)
    assert np.allclose(x,-xx) and np.allclose(y,yy)
def test_circular_geodesic():
    r=8.;E=(1-2/r)/math.sqrt(1-3/r);L=r/math.sqrt(r-3)
    a,e=integrate(0,E,L,0,r,math.pi/2,.4)
    assert np.max(abs(a.y[0]-r))<1e-5 and e<1e-7
def test_qpo():
    y=qpo(10,.5,8)
    p=posterior_grid(y,np.array([1,1,1]),[9,10,11],[.4,.5,.6],[8])
    assert np.allclose(p[p[:,3].argmax(),:3],[10,.5,8])
    assert p[:,3].sum()==pytest.approx(1)
def test_time():
    assert scattering_time("schwarzschild",0,5,20)>2*math.sqrt(20**2-5**2)

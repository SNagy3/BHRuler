import math
import numpy as np
import pytest
from bhruler3.geometry import *
from bhruler3.inverse import reconstruct
from bhruler3.astrophysics import hills_equatorial,bz,mdot
from bhruler3.catalog import audit
@pytest.mark.parametrize("a",[-.999,-.9,-.3,0,.3,.9,.999])
def test_signed(a):
    assert kerr_isco(a)==pytest.approx(kerr_isco_independent(a),abs=1e-10)
    assert abs(kerr_orbit(kerr_isco(a),a)["radial2"])<1e-10
def test_anchors():
    assert kerr_isco(0)==6
    assert kerr_isco(-.9)>6>kerr_isco(.9)
    assert landmarks("schwarzschild",0)["K_norm"]==pytest.approx(1)
    with pytest.raises(ValueError):kerr_isco(1.01)
@pytest.mark.parametrize("m",CAPS)
def test_inverse(m):
    p=.5*CAPS[m];r=np.linspace(8,30,301)
    A,B,*_=jets(m,r,p);f=[orbit(m,x,p) for x in r]
    aa,bb=reconstruct(r,[x["omega2"] for x in f],[x["radial2"] for x in f],A[-1])
    assert np.max(abs(aa-A))<1e-7
    assert np.linalg.norm(bb-B)/np.linalg.norm(B)<1e-3
def test_physics():
    assert hills_equatorial(.9)>hills_equatorial(0)>hills_equatorial(-.9)
    assert bz(1e9,0,1e33)==0
    assert bz(1e9,.9,1e33)==pytest.approx(bz(1e9,-.9,1e33))
    assert mdot(.01,.1,"eta")==pytest.approx(.1)
    assert deflection("schwarzschild",0,1000)==pytest.approx(.004,rel=.005)
def test_catalog():
    a=audit("data/50_BH_Survey_V2_verified.csv")
    assert len(a)==49 and a.spin_a.isna().sum()==9
    assert a.ratio_relative_error.max()<4e-5

@pytest.mark.parametrize("a",[-.999,-.9,0,.9,.999])
def test_inclined(a):
    from bhruler3.astrophysics import hills_inclined
    assert hills_inclined(a,math.pi/2)["hills_msun"]==pytest.approx(hills_equatorial(a),rel=1e-10)
    assert hills_inclined(0,.3)["hills_msun"]==pytest.approx(hills_equatorial(0))
def test_high_spin_inclination():
    from bhruler3.astrophysics import hills_inclined
    assert hills_inclined(.999,math.radians(60))["hills_msun"]>hills_equatorial(.999)

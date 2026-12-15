import math
import pytest
from bhruler3.transfer import slab,transfer
from bhruler3.camera import trace
def test_slab():
    assert slab(2,0,3)==6
    assert slab(2,.5,3)==pytest.approx(4*(1-math.exp(-1.5)))
def test_transfer():
    a=transfer("schwarzschild",0,6,opacity=0,step=.025)
    b=transfer("schwarzschild",0,6,opacity=.1,step=.025)
    c=transfer("schwarzschild",0,6,opacity=0,step=.0125)
    assert 0<b["intensity"]<a["intensity"]
    assert a["intensity"]==pytest.approx(c["intensity"],rel=.002)
@pytest.mark.parametrize("inc",[math.pi/3,math.pi/2])
def test_camera(inc):
    for b,expected in [(3,"captured"),(8,"escaped")]:
        x=trace(0,inc,b,.1)
        assert x["status"]==expected and x["residual"]<1e-5

def test_emission_catalog():
    import pandas as pd
    d=pd.read_csv("data/sourced_emission_v1.csv")
    assert len(d)==2 and (d.quantity=="emission_ring_diameter").all()

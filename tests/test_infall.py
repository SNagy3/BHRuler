import pytest
from bhruler3.infall import emitter_frequency,transfer_infall,thin_reference
def test_frequency():
    assert emitter_frequency(1.,3.,10.,1)==1
    assert emitter_frequency(.5,3.,5.,1)>emitter_frequency(.5,3.,5.,-1)>0
@pytest.mark.parametrize("model,u",[("schwarzschild",0),("hayward",.5),("simpson_visser",1.)])
@pytest.mark.parametrize("b",[3.,6.,8.])
def test_reference(model,u,b):
    a=transfer_infall(model,u,b,opacity=0)
    x=thin_reference(model,u,b)
    assert a["intensity"]==pytest.approx(x,rel=.002)
def test_absorption():
    assert transfer_infall("schwarzschild",0,6,opacity=.1)["intensity"]<transfer_infall("schwarzschild",0,6,opacity=0)["intensity"]

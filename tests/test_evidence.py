from bhruler3.evidence import scenarios
def test_mass_pilot():
    d=scenarios("data/sourced_mass_estimates_v1.csv")
    assert len(d)==10
    assert d.spin_a.isna().all() and d.f_ISCO_Hz.isna().all() and d.C_norm.isna().all()
    assert d.loc[d.object=="NGC 1277","mass_msun"].iloc[0]==4.9e9
    assert d.loc[d.object=="M87*","systematic_msun"].iloc[0]==7e8

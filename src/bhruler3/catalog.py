"""Historical inputs retained, no silent upgrading of provenance."""
import pandas as pd
from .geometry import scales,kerr_isco,K0
import math
def audit(path):
    df=pd.read_csv(path);rows=[]
    for _,x in df.iterrows():
        m=float(x.Mass_Msun);a=float(x.Spin_a);rg,tg=scales(m)
        r=kerr_isco(a);K=1/(2*math.pi*(r**1.5+a))
        placeholder=str(x.Spin_Known).lower()!="yes"
        rows.append(dict(name=x.Name,mass_msun=m,spin_a=None if placeholder else a,
            legacy_spin=a,spin_status="placeholder" if placeholder else "legacy_claim_unverified",
            quantity_origin="historical_input_unverified",mass_status="legacy_claim_unverified",
            computed_K_scenario=K,computed_K=None if placeholder else K,
            ratio_relative_error=abs(float(x.f_ratio)/(K/K0)-1),rg_m=rg,tg_s=tg))
    return pd.DataFrame(rows)

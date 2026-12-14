import streamlit as st
import numpy as np
import pandas as pd
from bhruler3.geometry import kerr_isco,kerr_orbit,scales
from bhruler3.astrophysics import hills_equatorial,bz
st.title("BHRuler v3 exterior laboratory")
a=st.slider("Signed spin",-.99,.99,.0)
m=st.number_input("Assumed mass in solar masses",min_value=1.,value=10.)
r=kerr_isco(a);rg,tg=scales(m)
st.json(dict(isco_rg=r,f_isco_Hz=1/(2*np.pi*(r**1.5+a)*tg),hills_equatorial_msun=hills_equatorial(a)))
df=pd.DataFrame([dict(r=x,**kerr_orbit(x,a)) for x in np.linspace(r,20,101)])
st.line_chart(df.set_index("r")[["omega","radial2","vertical2"]].assign(radial=lambda x:np.sqrt(x.radial2.clip(lower=0)),vertical=lambda x:np.sqrt(x.vertical2))[["omega","radial","vertical"]])
st.caption("Calculated model scenarios, not measured orbital or TDE parameters.")

"""Versioned estimates, not a consensus or latest-value catalog."""
from pathlib import Path
import pandas as pd
import numpy as np
from .geometry import scales
def load_estimates(path):
    df=pd.read_csv(path)
    if df.object.duplicated().any() or df.source.isna().any() or not df.source.str.startswith("https://").all():raise ValueError("provenance")
    for k in ["mass_msun","error_minus","error_plus"]:
        if not np.isfinite(df[k]).all() or (df[k]<=0).any():raise ValueError(k)
    if (df.error_minus>=df.mass_msun).any():raise ValueError("invalid interval")
    if df.spin_a.notna().any():raise ValueError("mass-only pilot")
    return df
def scenarios(path):
    df=load_estimates(path)
    df["rg_m"]=[scales(m)[0] for m in df.mass_msun]
    df["tg_s"]=[scales(m)[1] for m in df.mass_msun]
    df["quantity_origin"]="published mass estimate"
    df["f_ISCO_Hz"]=np.nan
    df["C_norm"]=np.nan
    return df

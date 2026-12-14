import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .geometry import CAPS
from .optics import *
from .observable import qpo,posterior_grid
def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for m,cap in CAPS.items():
        for u in ([0.] if cap==0 else [.25*cap,.75*cap]):
            b=critical_impact(m,u)
            for ratio in [.95,.99,1.01,1.05]:
                v=ray(m,u,b*ratio);rows.append(dict(model=m,u=u,b=b*ratio,status=v["status"],expected="captured" if ratio<1 else "escaped",residual=v["residual"]))
    df=pd.DataFrame(rows);df.to_csv(out/"rays.csv",index=False)
    fig,ax=plt.subplots()
    for a in [0,.5,.9,.99]:
        x,y=kerr_shadow(a,math.pi/3);ax.plot(x,y,label=f"a={a}")
    ax.set_aspect("equal");ax.legend();ax.set(xlabel="alpha / M",ylabel="beta / M",title="Vacuum Kerr critical curves");fig.savefig(out/"kerr_critical_curves.png",dpi=180);plt.close(fig)
    x,mask=shadow_mask("hayward",.5,blur_pixels=2)
    plt.imsave(out/"capture_mask.png",mask,cmap="gray_r")
    y=qpo(10,.5,8);p=posterior_grid(y,[3,3,1],np.linspace(8,12,41),np.linspace(.2,.8,31),np.linspace(7,9,21))
    pd.DataFrame(p,columns=["mass","spin","radius","weight"]).to_csv(out/"qpo_posterior.csv",index=False)
    report=dict(ray_cases=len(df),failures=int((df.status!=df.expected).sum()),max_residual=float(df.residual.max()),posterior_rows=len(p),scope="synthetic vacuum optics and RPM, no emission or instrument data")
    (out/"report.json").write_text(json.dumps(report,indent=2))
    (out/"SHA256SUMS").write_text("\n".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}" for p in sorted(out.iterdir()) if p.is_file())+"\n")
    print(json.dumps(report))
    if report["failures"] or report["max_residual"]>1e-7:raise SystemExit("gate")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",required=True);run(p.parse_args().output)

import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .transfer import transfer,image
from .camera import trace
def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for m,u in [("schwarzschild",0),("hayward",.5),("bardeen",.5),("simpson_visser",1.)]:
        for b in [3.,4.,6.,8.]:
            a=transfer(m,u,b,step=.025);c=transfer(m,u,b,step=.0125)
            rows.append(dict(model=m,u=u,b=b,intensity=c["intensity"],relative_change=abs(a["intensity"]-c["intensity"])/max(c["intensity"],1e-12)))
    df=pd.DataFrame(rows);df.to_csv(out/"transfer.csv",index=False)
    cams=[]
    for a in [-.7,0,.7]:
        for inc in [45,60,90]:
            for b in [-8,-3,3,8]:
                x=trace(a,np.deg2rad(inc),b,.2)
                cams.append(dict(a=a,inc=inc,b=b,status=x["status"],residual=x["residual"]))
    c=pd.DataFrame(cams);c.to_csv(out/"camera.csv",index=False)
    x,raw,img=image("schwarzschild",0,n=31,noise=.01)
    plt.imsave(out/"toy_emission.png",img,cmap="magma",origin="lower")
    np.savez_compressed(out/"toy_emission.npz",x=x,raw=raw,blurred_noisy=img)
    report=dict(transfer_cases=len(df),max_step_change=float(df.relative_change.max()),camera_cases=len(c),unresolved=int((c.status=="unresolved").sum()),max_camera_residual=float(c.residual.max()),scope="static grey shell toy, finite ZAMO vacuum rays, no calibrated instrument")
    (out/"report.json").write_text(json.dumps(report,indent=2));print(json.dumps(report))
    if report["max_step_change"]>.005 or report["max_camera_residual"]>1e-5:raise SystemExit("gate")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",required=True);run(p.parse_args().output)

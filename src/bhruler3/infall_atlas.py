import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from .infall import transfer_infall,thin_reference
from .transfer import transfer
def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for m,u in [("schwarzschild",0),("hayward",.5),("bardeen",.5),("simpson_visser",1.),("reissner_nordstrom",.5)]:
        for b in [3.,4.,6.,8.]:
            a=transfer_infall(m,u,b,opacity=0)
            ref=thin_reference(m,u,b)
            static=transfer(m,u,b,opacity=0)["intensity"]
            rows.append(dict(model=m,u=u,b=b,static=static,infall=a["intensity"],reference=ref,relative_error=abs(a["intensity"]-ref)/max(ref,1e-12)))
    d=pd.DataFrame(rows);d.to_csv(out/"infall.csv",index=False)
    report=dict(cases=len(d),max_relative_error=float(d.relative_error.max()),scope="radial geodesic test emitters and grey shell, no self-consistent accretion")
    (out/"report.json").write_text(json.dumps(report,indent=2));print(json.dumps(report))
    if report["max_relative_error"]>.002:raise SystemExit("infall gate")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",required=True);run(p.parse_args().output)

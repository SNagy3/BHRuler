import argparse,json,hashlib,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .geometry import CAPS,landmarks,kerr_isco,kerr_isco_independent,kerr_orbit,orbit,jets,deflection
from .inverse import reconstruct
from .catalog import audit
from .evidence import scenarios
from .astrophysics import hills_equatorial,bz,uncertainty,hills_inclined
def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    rows=[dict(model=m,u=float(p),**landmarks(m,float(p))) for m,c in CAPS.items() for p in ([0.] if c==0 else np.linspace(0,.999*c,101))]
    atlas=pd.DataFrame(rows);atlas.to_csv(out/"static.csv",index=False)
    k=pd.DataFrame([dict(a=a,isco=kerr_isco(a),independent=kerr_isco_independent(a),**kerr_orbit(kerr_isco(a),a),hills=hills_equatorial(a),bz=bz(1e9,a,1e33)) for a in np.linspace(-.999,.999,301)])
    k.to_csv(out/"kerr.csv",index=False)
    cat=audit("data/50_BH_Survey_V2_verified.csv");cat.to_csv(out/"catalog_audit.csv",index=False)
    sourced=scenarios("data/sourced_mass_estimates_v1.csv");sourced.to_csv(out/"sourced_mass_estimates.csv",index=False)
    pd.DataFrame([dict(a=a,psi_deg=float(psi),**hills_inclined(a,np.deg2rad(psi))) for a in [-.99,-.9,-.5,0,.5,.9,.95,.99,.999] for psi in np.linspace(0,90,91)]).to_csv(out/"inclined_hills.csv",index=False)
    rng=np.random.default_rng(42);inv=[]
    for m,c in CAPS.items():
        p=.5*c;R=np.linspace(8,30,301)
        f=[orbit(m,x,p) for x in R];o=np.array([x["omega2"] for x in f]);q=np.array([x["radial2"] for x in f])
        A,B,*_=jets(m,R,p)
        for noise in [0.,.001,.01]:
            oo=o*(1+noise*rng.normal(size=len(o)));qq=q*(1+noise*rng.normal(size=len(q)))
            for sm in [False,True]:
                # Scale smoothing to observed absolute derivative noise.
                budget=float(np.sum((2*R*o*noise)**2)) if sm else 0.
                aa,bb=reconstruct(R,oo,qq,float(A[-1]),budget)
                inv.append(dict(model=m,u=p,noise=noise,smoothed=sm,A_error=float(np.max(abs(aa-A))),B_error=float(np.linalg.norm(bb-B)/np.linalg.norm(B))))
    inv=pd.DataFrame(inv);inv.to_csv(out/"inverse.csv",index=False)
    pd.DataFrame([dict(model=m,u=.5*c,turn=x,angle=deflection(m,.5*c,x)) for m,c in CAPS.items() for x in [5.,10.,100.]]).to_csv(out/"lensing.csv",index=False)
    (out/"uncertainty.json").write_text(json.dumps(uncertainty([np.log(21.2),.9],[[.02,0],[0,.0025]]),indent=2))
    fig,ax=plt.subplots();ax.plot(k.a,k.isco);ax.set(xlabel="signed spin",ylabel="ISCO / M");fig.tight_layout();fig.savefig(out/"kerr.png");plt.close(fig)
    report=dict(commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),static_rows=len(atlas),kerr_rows=len(k),max_kerr_root_error=float(abs(k.isco-k.independent).max()),catalog_rows=len(cat),sourced_mass_rows=len(sourced),placeholder_rows=int(cat.spin_a.isna().sum()),inverse_cases=len(inv),max_noiseless_B_error=float(inv[inv.noise==0].B_error.max()),scope="computed geometry; legacy catalog not source verified")
    (out/"report.json").write_text(json.dumps(report,indent=2))
    (out/"sha256.txt").write_text("\n".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}" for p in sorted(out.iterdir()) if p.is_file() and p.name!="sha256.txt")+"\n")
    print(json.dumps(report))
    if report["max_kerr_root_error"]>1e-9 or report["max_noiseless_B_error"]>1e-3:raise SystemExit("gate")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",required=True);run(p.parse_args().output)

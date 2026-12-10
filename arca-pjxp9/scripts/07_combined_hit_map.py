"""One figure with all four ArcA scans (strong / all-sites motif x p<1e-4 / p<1e-5) along pJXP9."""
import os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
GB = os.path.join(ROOT, 'data', 'MK673549.gb')
import pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import importlib.util
spec=importlib.util.spec_from_file_location("a", os.path.join(HERE, "02_arca_scan.py")); a=importlib.util.module_from_spec(spec); spec.loader.exec_module(a)
rec,feats=a.load_features(GB); L=len(rec.seq)
col={"resistance":"tab:red","transfer":"tab:blue","mobile":"tab:orange","metal":"tab:green","other/backbone":"dimgray"}
runs=[("all","1e-4","All-sites motif, p < 1e-4"),("all","1e-5","All-sites motif, p < 1e-5"),
      ("strong","1e-4","Strong-sites motif, p < 1e-4"),("strong","1e-5","Strong-sites motif, p < 1e-5")]
fig,ax=plt.subplots(5,1,figsize=(11,7.2),sharex=True,gridspec_kw={"height_ratios":[1,1,1,1,.7]})
for k,(m,t,title) in enumerate(runs):
    h=pd.read_csv(os.path.join(ROOT,"results",f"{m}_{t}","hits.tsv"),sep="\t")
    for _,r in h.iterrows(): ax[k].plot([r.start,r.start],[0,1],color=col[r.region],lw=1.4)
    ax[k].set_yticks([]); ax[k].set_ylim(0,1.15); ax[k].set_ylabel(f"n = {len(h)}",rotation=0,labelpad=28,va="center")
    ax[k].set_title(title,loc="left",fontsize=10)
for _,f in feats[feats.cls!="other"].iterrows(): ax[4].barh(0,f.end-f.start,left=f.start,height=.6,color=col[f.cls],alpha=.55)
ax[4].set_yticks([]); ax[4].set_title("Gene classes",loc="left",fontsize=10); ax[4].set_xlim(0,L); ax[4].set_xlabel("position on pJXP9 (bp)")
fig.legend(handles=[Patch(color=c,label=n) for n,c in col.items()],loc="upper right",ncol=5,fontsize=8,frameon=False)
fig.suptitle("Predicted ArcA binding sites on pJXP9 (colored by the region each falls in)",x=0.01,ha="left",fontsize=11)
fig.tight_layout(rect=[0,0,1,.95]); fig.savefig(os.path.join(ROOT,"results","hit_maps_all_cutoffs.png"),dpi=200)

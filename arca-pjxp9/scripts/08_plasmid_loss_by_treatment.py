"""Per-treatment version of the plasmid loss map: relative abundance of each pJXP9 gene
(paper's Data S2 / S3) in every evolved population or group, colored from 0 (lost) to 2+ (amplified)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
GB = os.path.join(ROOT, 'data', 'MK673549.gb')
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
d=pd.read_csv(os.path.join(ROOT,"results","plasmid_gene_abundance_with_classes.csv")).sort_values("s").reset_index(drop=True)
order=["E-No drug (avg of 3)","E-CTX-CIP (avg of 3)","E-CTX-CS (avg of 3)","E-CIP-CS (avg of 3)","E-CTX-CIP-CS (avg of 3)",
       "E-CIP0.001-D63","E-CIP0.008-D63","E-CIP0.06-D63","E-CS0.125-D63","E-CS1-D63","E-CS8-D63","E-CTX1-D63","E-CTX8-D63","E-CTX64-D63"]
label=lambda c:c.replace("E-","").replace("-D63"," (single pop.)").replace(" (avg of 3)"," (avg of 3 pops.)")
fig=plt.figure(figsize=(11,6.6)); gs=fig.add_gridspec(2,2,height_ratios=[6,.8],width_ratios=[40,1],hspace=.12,wspace=.02)
ax=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[1,0])]; cax=fig.add_subplot(gs[0,1]); ax[1].sharex(ax[0])
cmap=plt.get_cmap("RdBu"); norm=TwoSlopeNorm(vmin=0,vcenter=1,vmax=2)
for i,c in enumerate(order):
    v=np.clip(d[c].values,0,2)
    polys=[[(s,i),(e,i),(e,i+1),(s,i+1)] for s,e in zip(d.s,d.e)]
    ax[0].add_collection(PolyCollection(polys,facecolors=cmap(norm(v)),edgecolors="none"))
ax[0].set_ylim(len(order),0); ax[0].set_xlim(0,244799); ax[0].tick_params(labelbottom=False)
ax[0].set_yticks(np.arange(len(order))+.5); ax[0].set_yticklabels([label(c) for c in order],fontsize=8)
ax[0].axhline(5,color="k",lw=.8); ax[0].axhline(14-0,color="k",lw=0)
ax[0].set_title("Relative abundance of pJXP9 genes in each evolved population (1 = same as ancestor)",loc="left",fontsize=10)
sm=plt.cm.ScalarMappable(norm=norm,cmap=cmap); cb=fig.colorbar(sm,cax=cax); cb.set_label("relative abundance (capped at 2)")
col={"resistance":"tab:red","transfer":"tab:blue","mobile":"tab:orange","metal":"tab:green"}
for _,r in d[d.cls!="other/backbone"].iterrows(): ax[1].barh(0,r.e-r.s,left=r.s,height=.8,color=col[r.cls],alpha=.6)
ax[1].set_yticks([]); ax[1].set_xlabel("position on pJXP9 (bp)  [red resistance, blue transfer, orange mobile, green metal]")
fig.subplots_adjust(left=.17,right=.93,top=.94,bottom=.1); fig.savefig(os.path.join(ROOT,"results","plasmid_loss_by_treatment.png"),dpi=200)
print(d[order].max().round(2).to_dict())

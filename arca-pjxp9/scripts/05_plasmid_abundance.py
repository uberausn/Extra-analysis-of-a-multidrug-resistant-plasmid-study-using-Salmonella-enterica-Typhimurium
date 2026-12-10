"""Use the paper's Data S2/S3 (per-gene relative abundance of pJXP9 in endpoint evolved populations)
to see which plasmid regions are lost, and compare with the region classes used for the ArcA scan."""
import os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
GB = os.path.join(ROOT, 'data', 'MK673549.gb')
import pandas as pd, numpy as np, re, importlib.util
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
spec=importlib.util.spec_from_file_location("a", os.path.join(HERE, "02_arca_scan.py")); a=importlib.util.module_from_spec(spec); spec.loader.exec_module(a)
rec,feats=a.load_features(GB)
lens,lab=a.class_lengths(len(rec.seq),feats)
XL=os.path.join(ROOT,"data","msystems.01197-24-s0002.xlsx"); OUT=os.path.join(ROOT,"results"); os.makedirs(OUT,exist_ok=True)
def coords(s):
    n=[int(x) for x in re.findall(r"\d+",str(s))]; return (min(n),max(n)) if len(n)>=2 else (np.nan,np.nan)
def base(sheet):
    raw=pd.read_excel(XL,sheet_name=sheet,header=None); return raw
# Data S2: mono-drug endpoint populations (9 columns); Data S3: 5 combination/no-drug groups (average column of each triplicate)
r2=base("supplement data 2"); r3=base("supplement data 3")
g=r2.iloc[2:,[0,1]].copy(); g.columns=["gene","loc"]
cols={}
for j in range(2,r2.shape[1]): cols[str(r2.iloc[1,j])]=pd.to_numeric(r2.iloc[2:,j],errors="coerce").values
names3=["CTX-CIP","CTX-CS","CIP-CS","CTX-CIP-CS","No drug"]
for k,j in enumerate([5,9,13,17,21]): cols["E-"+names3[k]+" (avg of 3)"]=pd.to_numeric(r3.iloc[2:,j],errors="coerce").values
A=pd.DataFrame(cols); A.insert(0,"gene",g.gene.values); A.insert(1,"loc",g["loc"].values)
A[["s","e"]]=A["loc"].apply(lambda x:pd.Series(coords(x))); A=A.dropna(subset=["s"]).reset_index(drop=True)
A["mid"]=((A.s+A.e)//2).astype(int); A["cls"]=[lab[m-1] for m in A.mid]
sam=[c for c in A.columns if c.startswith("E-")]
lost=(A[sam]<0.3)                     # gene (nearly) absent in that population
print("populations/groups:",len(sam)," genes:",len(A))
cm=A.groupby("cls")[sam].mean().T
print("\nmean relative abundance by region class (1 = unchanged):"); print(cm.round(2).to_string())
lf=lost.groupby(A.cls).mean().mean(axis=1)
print("\nfraction of populations in which a gene of each class is lost (abundance<0.3), averaged over genes:"); print(lf.round(3).to_string())
A["loss_freq"]=lost.mean(axis=1)
A.to_csv(os.path.join(OUT,"plasmid_gene_abundance_with_classes.csv"),index=False)
# contiguous segments lost in >=50% of populations
seg=[];cur=None
for _,r in A.sort_values("s").iterrows():
    if r.loss_freq>=0.5:
        cur=[r.s,r.e,[r.gene]] if cur is None else [cur[0],r.e,cur[2]+[r.gene]]
    elif cur is not None: seg.append(cur);cur=None
if cur: seg.append(cur)
print("\nsegments lost (<0.3) in >=50% of populations:")
for s,e,gs in seg: print(f"  {s}-{e} ({(e-s+1)/1000:.1f} kb, {len(gs)} genes)  first/last: {gs[0]} .. {gs[-1]}")
# figure
fig,ax=plt.subplots(2,1,figsize=(11,4.2),gridspec_kw={"height_ratios":[3,1]},sharex=True)
ax[0].fill_between(A.sort_values("s").mid,A.sort_values("s").loss_freq,step="mid",color="tab:red",alpha=.7)
ax[0].set_ylabel("fraction of populations\nlosing the gene"); ax[0].set_ylim(0,1)
col={"resistance":"tab:red","transfer":"tab:blue","mobile":"tab:orange","metal":"tab:green"}
for _,f in feats[feats.cls!="other"].iterrows(): ax[1].barh(0,f.end-f.start,left=f.start,height=.6,color=col[f.cls],alpha=.6)
ax[1].set_yticks([]); ax[1].set_xlabel("position on pJXP9 (bp)  [red resistance, blue transfer, orange mobile, green metal]")
ax[0].set_title("Plasmid regions lost in endpoint evolved populations (paper's Data S2, S3)")
fig.tight_layout(); fig.savefig(os.path.join(OUT,"plasmid_loss_map.png"),dpi=200)

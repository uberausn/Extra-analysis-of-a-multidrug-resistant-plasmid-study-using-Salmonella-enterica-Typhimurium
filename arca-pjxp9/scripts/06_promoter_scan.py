"""ArcA motif hits in promoter-proximal windows (300 bp upstream of each CDS start, strand-aware),
grouped by the class of the gene they would control. Controls: shuffled plasmid and column-permuted motif."""
import os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
GB = os.path.join(ROOT, 'data', 'MK673549.gb')
import sys, os, random, tempfile
import numpy as np, pandas as pd, importlib.util
spec=importlib.util.spec_from_file_location("scan", os.path.join(HERE, "02_arca_scan.py")); scan=importlib.util.module_from_spec(spec); spec.loader.exec_module(scan)
W=300; N=200
rec,feats=scan.load_features(GB); seq=str(rec.seq).upper(); L=len(seq)
prio=["metal","mobile","resistance","transfer"]            # low -> high
lab=np.array(["none"]*L,dtype=object)
cds=feats[feats.type=="CDS"]
for c in ["other"]+prio:
    for _,g in cds[cds.cls==c].iterrows():
        a,b=(g.start-W,g.start-1) if g.strand==1 else (g.end+1,g.end+W)
        a=max(a,1); b=min(b,L); lab[a-1:b]=c
classes=["resistance","transfer","mobile","metal","other"]
length={c:int((lab==c).sum()) for c in classes}
def count(hits):
    r=[lab[int((s+e)//2)-1] for s,e in zip(hits.start,hits.stop)]
    return pd.Series(r,dtype=object).value_counts().reindex(classes).fillna(0)
def run(motif,thr):
    obs_h=scan.run_fimo(motif,seq,rec.id,thr); obs=count(obs_h)
    rng=random.Random(1); n1=pd.DataFrame([count(scan.run_fimo(motif,scan.block_shuffle(seq,rng=rng),"s",thr)) for _ in range(N)])
    lines=open(motif).read().splitlines(); i=next(k for k,l in enumerate(lines) if l.startswith("letter-prob"))
    head,rows=lines[:i+1],[l for l in lines[i+1:] if l.strip()]; n2=[]
    for _ in range(N):
        p=rows[:]; rng.shuffle(p)
        with tempfile.NamedTemporaryFile("w",suffix=".meme",delete=False) as fh: fh.write("\n".join(head+p)+"\n")
        n2.append(count(scan.run_fimo(fh.name,seq,rec.id,thr))); os.unlink(fh.name)
    n2=pd.DataFrame(n2)
    out=pd.DataFrame({"class":classes,"window_kb":[round(length[c]/1000,1) for c in classes],"hits":obs.values,
      "seqshuf_mean":n1.mean().round(2).values,"p_seqshuf":[round((1+(n1[c]>=obs[c]).sum())/(1+N),3) for c in classes],
      "motifperm_mean":n2.mean().round(2).values,"p_motifperm":[round((1+(n2[c]>=obs[c]).sum())/(1+N),3) for c in classes]})
    return obs_h,out
OUT=os.path.join(ROOT,"results","promoter"); os.makedirs(OUT,exist_ok=True)
rows=[]
for tag in ["strong","all"]:
    for thr in [1e-4,1e-5]:
        h,t=run(os.path.join(ROOT,"results","motifs",f"arca_{tag}.meme"),thr); print(f"\n=== {tag} motif, p<{thr}: {len(h)} hits"); print(t.to_string(index=False))
        # list hits in resistance/transfer promoter windows
        h["win"]=[lab[int((s+e)//2)-1] for s,e in zip(h.start,h.stop)]
        h["motif"]=tag; h["thr"]=thr; rows.append(h[h.win.isin(["resistance","transfer","mobile","metal"])])
pd.concat(rows).sort_values(["motif","thr","start"]).to_csv(os.path.join(OUT,"promoter_hits_non_other.tsv"),sep="\t",index=False)
d=pd.concat(rows); print("\nhits in promoter windows of resistance genes:"); print(d[d.win=="resistance"][["motif","thr","start","stop","strand","pvalue","matched"]].to_string(index=False))

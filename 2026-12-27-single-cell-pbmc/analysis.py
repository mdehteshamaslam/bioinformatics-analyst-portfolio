"""PBMC3k: sparse count QC, graph clustering, marker annotation and robustness audit."""
from pathlib import Path
import base64, hashlib, html, io, json, tarfile, urllib.request
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
URL = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
SOURCE = "https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0"
SHA = "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5"
SEED=42
PANELS = {
    "T cells":["CD3D","CD3E","CD2","TRBC1","TRBC2","LCK"],
    "B cells":["MS4A1","CD79A","CD79B","CD19","BANK1"],
    "NK cells":["GNLY","NKG7","KLRD1","PRF1","NCR1"],
    "Monocytes":["LST1","LYZ","TYROBP","CTSS","FCN1","MS4A7"],
    "Dendritic-like":["FCER1A","CD1C","CLEC10A","CD1E"],
    "Platelet-like":["PPBP","PF4","NRGN","RGS18"],
}
COLORS = {"T cells":"#3274a1","B cells":"#df8e2e","NK cells":"#815ba5","Monocytes":"#138779",
          "Dendritic-like":"#c6536c","Platelet-like":"#8c6d43","Unresolved":"#8293a0"}

def acquire():
    DATA.mkdir(exist_ok=True)
    p=DATA/"pbmc3k_filtered_gene_bc_matrices.tar.gz"
    if not p.exists():
        part=p.with_suffix(".part")
        urllib.request.urlretrieve(URL,part)
        part.replace(p)
    actual=hashlib.sha256(p.read_bytes()).hexdigest()
    if actual!=SHA:
        raise ValueError("Upstream data changed: "+actual)
    return p

def load(p):
    # Read fixed archive members directly; avoid unpacking arbitrary tar entries.
    with tarfile.open(p,"r:gz") as t:
        prefix="filtered_gene_bc_matrices/hg19/"
        genes=pd.read_csv(t.extractfile(prefix+"genes.tsv"),sep="\t",header=None,names=["gene_id","symbol"],dtype=str)
        barcodes=pd.read_csv(t.extractfile(prefix+"barcodes.tsv"),sep="\t",header=None,dtype=str)[0]
        raw=mmread(t.extractfile(prefix+"matrix.mtx")).T.tocsr()
    assert raw.shape==(len(barcodes),len(genes))==(2700,32738)
    assert genes.gene_id.is_unique and barcodes.is_unique and not genes.isna().any().any() and not barcodes.isna().any()
    assert np.isfinite(raw.data).all() and (raw.data>=0).all() and np.equal(raw.data,np.floor(raw.data)).all()
    raw.sum_duplicates();raw.eliminate_zeros()
    return raw.astype(np.float32), genes

def quality(x, genes):
    umi=np.asarray(x.sum(axis=1)).ravel()
    detected=x.getnnz(axis=1)
    mito=100*np.asarray(x[:,genes.symbol.str.startswith("MT-").to_numpy()].sum(axis=1)).ravel()/np.maximum(umi,1)
    return pd.DataFrame({"umis":umi,"detected_genes":detected,"mito_percent":mito})

def keep_cells(q,max_genes=2500,max_mt=5):
    return ((q.detected_genes>=200)&(q.detected_genes<=max_genes)&(q.umis>=500)&(q.mito_percent<=max_mt)).to_numpy()

def normalize(x):
    umi=np.asarray(x.sum(axis=1)).ravel()
    assert np.all(umi>0)
    cp=x.multiply((10000/umi)[:,None]).tocsr()
    log=cp.copy()
    log.data=np.log1p(log.data)
    return cp,log

def prepare(raw,genes,q,mask):
    x=raw[mask]
    valid=x.getnnz(axis=0)>=3
    # Retain original stable Ensembl feature IDs, not duplicate symbol keys.
    gene=genes.loc[valid].reset_index(drop=True)
    # Compute size factors on all features before removing low-detection genes.
    cp,log=normalize(x)
    cp,log=cp[:,valid].tocsr(),log[:,valid].tocsr()
    mean=np.asarray(log.mean(axis=0)).ravel()
    var=np.maximum(np.asarray(log.power(2).mean(axis=0)).ravel()-mean**2,0)
    allowed=(~gene.symbol.str.match(r"^(MT-|RPS[0-9]|RPL[0-9])")).to_numpy()&(mean>0)&(var>0)
    # Log dispersion = ln(var/mean); z-score within mean-expression quantile bins.
    d=np.log(np.maximum(var,1e-12)/np.maximum(mean,1e-12))
    indices=np.flatnonzero(allowed)
    bins=pd.qcut(mean[indices],20,duplicates="drop",labels=False)
    z=np.full(len(gene),-np.inf)
    for b in np.unique(bins):
        ix=indices[bins==b];v=d[ix]
        z[ix]=(v-v.mean())/max(v.std(),1e-8)
    hvg=np.argsort(-z,kind="stable")[:min(1500,len(indices))]
    assert np.isfinite(z[hvg]).all()
    a=log[:,hvg].toarray()
    a=np.clip((a-a.mean(axis=0))/np.maximum(a.std(axis=0),1e-8),-10,10)
    pca=PCA(n_components=30,svd_solver="randomized",random_state=SEED)
    coords=pca.fit_transform(a)
    return cp,log,gene,hvg,coords,pca.explained_variance_ratio_

def cluster(coords,k=20,resolution=1.0,seed=SEED):
    distances,neighbors=NearestNeighbors(n_neighbors=k+1).fit(coords).kneighbors(coords)
    # Explicitly drop self, even for exact ties.
    rows=[];cols=[];weights=[]
    for i in range(len(coords)):
        take=neighbors[i]!=i
        ix=neighbors[i][take][:k];d=distances[i][take][:k]
        scale=max(float(d[-1]),1e-8)
        rows.extend([i]*len(ix));cols.extend(ix);weights.extend(np.exp(-(d/scale)**2))
    graph=sparse.csr_matrix((weights,(rows,cols)),shape=(len(coords),len(coords)))
    graph=graph.maximum(graph.T)
    g=nx.from_scipy_sparse_array(graph,edge_attribute="weight")
    communities=nx.community.louvain_communities(g,resolution=resolution,weight="weight",seed=seed)
    communities=sorted(communities,key=lambda c:(-len(c),min(c)))
    labels=np.full(len(coords),-1)
    for c,members in enumerate(communities):labels[list(members)]=c+1
    assert (labels>0).all()
    return labels

def annotate(log,genes,labels):
    # A symbol must map to exactly one retained feature to enter a panel.
    wanted={g for v in PANELS.values() for g in v}
    unique=~genes.symbol.duplicated(keep=False)
    index={s:int(i) for i,s in genes.loc[unique & genes.symbol.isin(wanted),"symbol"].items()}
    available={p:[g for g in gs if g in index] for p,gs in PANELS.items()}
    usable=[g for gs in available.values() for g in gs]
    m=log[:,[index[g] for g in usable]].toarray()
    z=(m-m.mean(axis=0))/np.maximum(m.std(axis=0),1e-8)
    ev=[];details=[];cell_label=np.full(len(labels),"Unresolved",dtype=object)
    for c in sorted(set(labels)):
        hit=labels==c
        av=z[hit].mean(axis=0);det=(m[hit]>0).mean(axis=0)
        scores={p:float(np.mean([av[usable.index(g)] for g in gs])) for p,gs in available.items() if len(gs)>=2}
        support={p:int(sum(det[usable.index(g)]>=.2 for g in gs)) for p,gs in available.items()}
        ranked=sorted(scores,key=lambda p:-scores[p])
        best,second=ranked[:2];margin=scores[best]-scores[second]
        accepted=scores[best]>=.25 and margin>=.15 and support[best]>=2
        name=best if accepted else "Unresolved"
        cell_label[hit]=name
        details.append({"cluster":int(c),"cells":int(hit.sum()),"putative_label":name,"best_panel":best,
                        "panel_score":scores[best],"runner_up":second,"score_margin":margin,"supporting_markers":support[best]})
        for p,gs in available.items():
            for gene in gs:
                j=usable.index(gene)
                ev.append({"cluster":int(c),"panel":p,"gene":gene,"mean_log1p":float(m[hit,j].mean()),
                           "detected_fraction":float(det[j]),"mean_z":float(av[j])})
    return pd.DataFrame(details),pd.DataFrame(ev),cell_label,available

def markers(cp,genes,labels):
    """Descriptive effect ranking only, not cluster-discovery p-values."""
    rows=[]
    for c in sorted(set(labels)):
        a=cp[labels==c];b=cp[labels!=c]
        ma=np.asarray(a.mean(axis=0)).ravel();mb=np.asarray(b.mean(axis=0)).ravel()
        da=a.getnnz(axis=0)/a.shape[0];db=b.getnnz(axis=0)/b.shape[0]
        fold=np.log2((ma+.1)/(mb+.1))
        delta=da-db
        rank=delta*np.maximum(fold,0)
        eligible=(da>=.2)&(delta>0)&(fold>0)&(~genes.symbol.str.match(r"^(MT-|RPS[0-9]|RPL[0-9])").to_numpy())
        idx=np.flatnonzero(eligible)
        top=idx[np.argsort(-rank[idx],kind="stable")[:15]]
        for i in top:
            rows.append(dict(cluster=int(c),gene_id=genes.gene_id.iloc[i],gene_symbol=genes.symbol.iloc[i],
                             mean_cp10k_cluster=float(ma[i]),mean_cp10k_rest=float(mb[i]),
                             log2_ratio=float(fold[i]),detected_cluster=float(da[i]),detected_rest=float(db[i]),
                             prevalence_difference=float(delta[i]),rank_score=float(rank[i])))
    return pd.DataFrame(rows)

def composition(names):
    return pd.Series(names).value_counts().reindex(list(COLORS),fill_value=0)

def run_variant(raw,genes,q,mask,k,res):
    cp,log,gene,hvg,coords,ev=prepare(raw,genes,q,mask)
    cl=cluster(coords,k,res)
    details,evidence,names,available=annotate(log,gene,cl)
    return dict(cp=cp,log=log,genes=gene,hvg=hvg,coords=coords,ev=ev,clusters=cl,details=details,
                evidence=evidence,names=names,available=available,mask=mask)

def figures(q,main,comps):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titlesize":12,"axes.titleweight":"bold","text.color":"#192e42","axes.labelcolor":"#192e42"})
    fig,ax=plt.subplots(2,2,figsize=(13,9),layout="constrained")
    fig.suptitle("PBMC3k • Single-cell immune composition",fontweight="bold",fontsize=21)
    passed=main["mask"]
    for hit,color,label in [(~passed,"#d77c51","Excluded"),(passed,"#3274a1","Retained")]:
        ax[0,0].scatter(q.detected_genes[hit],q.mito_percent[hit],s=11,alpha=.65,color=color,label=label)
    ax[0,0].axhline(5,color="#617583",ls="--");ax[0,0].axvline(2500,color="#617583",ls="--")
    ax[0,0].set(title="A  |  Cell QC",xlabel="Detected genes per cell",ylabel="Mitochondrial UMI (%)");ax[0,0].legend(frameon=False)
    p=main["coords"]
    for name,color in COLORS.items():
        hit=main["names"]==name
        if hit.any():ax[0,1].scatter(p[hit,0],p[hit,1],s=13,alpha=.6,color=color,label=name)
    ax[0,1].set(title="B  |  PCA and putative lineage labels",xlabel=f"PC1 ({main['ev'][0]*100:.1f}%)",ylabel=f"PC2 ({main['ev'][1]*100:.1f}%)")
    ax[0,1].legend(frameon=False,fontsize=8,loc="best")
    composition_order=composition(main["names"]).sort_values()
    order=composition_order.index
    types=[v for v in order if comps.loc[comps.putative_label.eq(v),"cells"].max()>0]
    vals=composition_order.loc[types]
    ax[1,0].barh(types,vals,color=[COLORS[c] for c in types])
    for y,n in enumerate(vals):ax[1,0].text(n+12,y,f"{n} ({n/len(p):.1%})",va="center",fontsize=9)
    ax[1,0].set_xlim(0,max(vals)*1.25);ax[1,0].set(title="C  |  Retained-cell composition",xlabel="Cells (one donor)")
    names=["Main","30-neighbor","Relaxed QC"]
    cols=["#285a76","#72b5a8","#d2a35f"]
    yy=np.arange(len(types))
    for k,(name,col) in enumerate(zip(names,cols)):
        s=comps[comps.variant.eq(name)].set_index("putative_label").reindex(types)
        ax[1,1].barh(yy+(k-1)*.24,s.percent,height=.23,color=col,label=name)
    ax[1,1].set_yticks(yy,types)
    ax[1,1].set(title="D  |  Composition sensitivity",xlabel="Percent of retained cells")
    ax[1,1].legend(frameon=False,fontsize=8)
    for a in ax.ravel():a.grid(alpha=.12)
    fig.savefig(ROOT/"overview.png",dpi=150,bbox_inches="tight");plt.close(fig)

    ev=main["evidence"];gene_order=[g for gs in main["available"].values() for g in gs]
    clusters=main["details"].cluster.tolist()
    z=ev.pivot(index="cluster",columns="gene",values="mean_z").loc[clusters,gene_order].to_numpy()
    det=ev.pivot(index="cluster",columns="gene",values="detected_fraction").loc[clusters,gene_order].to_numpy()
    xx,yy=np.meshgrid(np.arange(len(gene_order)),np.arange(len(clusters)))
    fig,ax=plt.subplots(figsize=(15,max(5,0.49*len(clusters)+2.8)),layout="constrained")
    sc=ax.scatter(xx.ravel(),yy.ravel(),s=(12+180*det).ravel(),c=np.clip(z,-1.5,1.5).ravel(),cmap="coolwarm",vmin=-1.5,vmax=1.5,edgecolors="#ffffff",linewidths=.35)
    ax.set_xticks(range(len(gene_order)),gene_order,rotation=60,ha="right")
    ax.set_yticks(range(len(clusters)),[f"C{r.cluster} · {r.putative_label} ({r.cells})" for r in main["details"].itertuples()])
    ax.invert_yaxis();ax.set(title="Canonical marker evidence by graph cluster",xlabel="Marker gene (grouped by lineage panel)")
    ax.grid(alpha=.13)
    fig.colorbar(sc,ax=ax,label="Mean per-cell standardized log expression (clipped ±1.5)",shrink=.65)
    for n in [.2,.5,1.0]:ax.scatter([],[],s=12+180*n,c="#7b8792",label=f"{n:.0%}")
    ax.legend(title="Detected cells",frameon=False,bbox_to_anchor=(1,1.15),loc="upper right",ncol=3)
    offset=0
    for gs in main["available"].values():
        offset+=len(gs)
        if offset<len(gene_order):ax.axvline(offset-.5,color="#bac5ca",lw=1)
    fig.savefig(ROOT/"marker_evidence.png",dpi=145,bbox_inches="tight");plt.close(fig)

def report(summary,clusters,ranked):
    def image(name):return "data:image/png;base64,"+base64.b64encode((ROOT/name).read_bytes()).decode()
    def esc(s):return html.escape(str(s))
    rows="".join(f"<tr data-cluster='{r.cluster}'><td>C{r.cluster}</td><td>{esc(r.putative_label)}</td><td>{r.cells}</td><td>{r.panel_score:.2f}</td><td>{r.score_margin:.2f}</td><td>{r.supporting_markers}</td></tr>" for r in clusters.itertuples())
    mark="".join(f"<tr data-cluster='{r.cluster}'><td>C{r.cluster}</td><td>{esc(r.gene_symbol)}</td><td>{esc(r.gene_id)}</td><td>{r.log2_ratio:.2f}</td><td>{100*r.detected_cluster:.1f}%</td><td>{100*r.detected_rest:.1f}%</td></tr>" for r in ranked.itertuples())
    opts="".join(f"<option value='{r.cluster}'>C{r.cluster} · {esc(r.putative_label)}</option>" for r in clusters.itertuples())
    page=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>PBMC3k immune cell composition</title><style>
*{{box-sizing:border-box}}body{{margin:0;background:#eef2f4;font:16px system-ui,sans-serif;color:#1e3447}}main{{max-width:1280px;margin:auto;padding:26px}}header{{padding:32px;background:#193b50;color:white;border-radius:16px}}h1{{font-size:clamp(25px,4vw,42px);margin:8px 0}}header p{{max-width:780px}}.kpis{{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin:20px 0}}.kpi,section{{border:1px solid #cbd8dd;background:white;border-radius:13px;padding:17px}}.kpi strong{{display:block;font-size:32px;color:#087e83}}section{{margin-top:14px}}img{{width:100%;height:auto;display:block}}.table{{overflow:auto;max-height:500px}}table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{padding:9px;text-align:left;border-bottom:1px solid #dce5e9;white-space:nowrap}}th{{position:sticky;top:0;background:#193b50;color:white}}input,select{{font:inherit;border:1px solid #9aadb3;border-radius:6px;padding:8px;margin:5px}}a{{color:#087e83}}footer{{padding:18px 0;font-size:14px}}@media(max-width:600px){{main{{padding:12px}}header{{padding:20px}}}}
</style><main><header><small>MOHD EHTESHAM · BIOINFORMATICS PORTFOLIO</small><h1>Single-cell immune composition</h1><p>Graph clustering and evidence-based lineage annotation of human PBMC3k. One donor, research-only descriptive results.</p></header><div class="kpis"><div class="kpi"><strong>{summary['raw_cells']:,}</strong>Cell Ranger cells</div><div class="kpi"><strong>{summary['retained_cells']:,}</strong>QC-retained cells</div><div class="kpi"><strong>{summary['n_clusters']}</strong>Graph clusters</div><div class="kpi"><strong>{summary['annotated_cells']:,}</strong>Putatively annotated</div></div>
<section><h2>QC, composition and sensitivity</h2><img alt="QC scatterplot, PCA, lineage composition and parameter sensitivity" src="{image('overview.png')}"></section><section><h2>Marker evidence</h2><img alt="Dot plot of canonical marker expression and detection by graph cluster" src="{image('marker_evidence.png')}"></section>
<section><h2>Explore clusters and descriptive markers</h2><label>Cluster <select id="cluster"><option value="">All</option>{opts}</select></label><label>Marker search <input id="find" placeholder="Gene symbol or ID"></label><div class="table"><table id="clusters"><thead><tr><th>Cluster</th><th>Putative lineage</th><th>Cells</th><th>Best score</th><th>Panel margin</th><th>Supported genes</th></tr></thead><tbody>{rows}</tbody></table></div><h3>Cluster vs rest: top descriptive marker contrasts</h3><p id="count" aria-live="polite"></p><div class="table"><table id="markers"><thead><tr><th>Cluster</th><th>Gene</th><th>Ensembl ID</th><th>Log2 ratio</th><th>Detected in cluster</th><th>Detected in rest</th></tr></thead><tbody>{mark}</tbody></table></div></section>
<footer>Dataset: <a href="{SOURCE}">10x Genomics PBMC3k (CC BY 4.0)</a>. Labels are provisional; cells from one donor are not independent biological replicates. No clinical prediction or inferential p-values.</footer></main><script>
const c=document.getElementById('cluster'),f=document.getElementById('find'),clusters=[...document.querySelectorAll('#clusters tbody tr')],markers=[...document.querySelectorAll('#markers tbody tr')];function update(){{let n=0;for(const r of clusters)r.hidden=!!c.value&&r.dataset.cluster!==c.value;for(const r of markers){{const match=(!c.value||r.dataset.cluster===c.value)&&(r.cells[1].textContent+' '+r.cells[2].textContent).toLowerCase().includes(f.value.trim().toLowerCase());r.hidden=!match;n+=Number(match)}}document.getElementById('count').textContent=n+' of '+markers.length+' markers'}}c.onchange=update;f.oninput=update;update();
</script></html>"""
    (ROOT/"report.html").write_text(page,encoding="utf-8")

def main():
    raw,genes=load(acquire());q=quality(raw,genes)
    mask=keep_cells(q);relaxed=keep_cells(q,3000,10)
    with threadpool_limits(limits=2):
        main=run_variant(raw,genes,q,mask,20,1.0)
        alt_labels=cluster(main["coords"],30,1.0)
        alt_details,_,alt_names,_=annotate(main["log"],main["genes"],alt_labels)
        alt=run_variant(raw,genes,q,relaxed,20,1.0)
    m=markers(main["cp"],main["genes"],main["clusters"])
    variants=[("Main",main["names"]),("30-neighbor",alt_names),("Relaxed QC",alt["names"])]
    comps=pd.concat([pd.DataFrame({"variant":name,"putative_label":composition(n).index,
                            "cells":composition(n).values,"percent":composition(n).values/len(n)*100}) for name,n in variants],ignore_index=True)
    # All main cells pass relaxed QC. Align through original row indices, never through output barcodes.
    ix=np.flatnonzero(relaxed); positions=np.searchsorted(ix,np.flatnonzero(mask))
    assert np.array_equal(ix[positions],np.flatnonzero(mask))
    primary=main["details"].copy()
    primary["percent"]=primary.cells/len(main["names"])*100
    for c in primary.cluster:
        qc=q.loc[mask].reset_index(drop=True).loc[main["clusters"]==c]
        primary.loc[primary.cluster.eq(c),"median_umis"]=qc.umis.median()
        primary.loc[primary.cluster.eq(c),"median_genes"]=qc.detected_genes.median()
        primary.loc[primary.cluster.eq(c),"median_mito_percent"]=qc.mito_percent.median()
    summary=dict(raw_cells=raw.shape[0],raw_features=raw.shape[1],nonzero_entries=raw.nnz,
        duplicate_gene_symbols=int(genes.symbol.duplicated().sum()),retained_cells=int(mask.sum()),excluded_cells=int((~mask).sum()),
        low_genes=int((q.detected_genes<200).sum()),high_genes=int((q.detected_genes>2500).sum()),
        low_umi=int((q.umis<500).sum()),high_mito=int((q.mito_percent>5).sum()),
        raw_median_umis=float(q.umis.median()),raw_median_genes=float(q.detected_genes.median()),
        raw_median_mito_percent=float(q.mito_percent.median()),retained_features=len(main["genes"]),
        hvg=len(main["hvg"]),n_clusters=len(primary),annotated_cells=int((main["names"]!="Unresolved").sum()),
        primary_composition={k:int(v) for k,v in composition(main["names"]).items()},
        pca_pc1_percent=float(main["ev"][0]*100),pca_pc2_percent=float(main["ev"][1]*100),
        alt_neighbor_clusters=len(alt_details),alt_neighbor_ari=float(adjusted_rand_score(main["clusters"],alt_labels)),
        alt_neighbor_label_agreement=float(np.mean(main["names"]==alt_names)),
        relaxed_cells=int(relaxed.sum()),relaxed_clusters=len(alt["details"]),
        relaxed_ari=float(adjusted_rand_score(main["clusters"],alt["clusters"][positions])),
        relaxed_label_agreement=float(np.mean(main["names"]==alt["names"][positions])), available_panels=main["available"])
    primary.to_csv(ROOT/"cluster_summary.csv",index=False,float_format="%.6g")
    main["evidence"].to_csv(ROOT/"marker_panel_evidence.csv",index=False,float_format="%.6g")
    m.to_csv(ROOT/"top_cluster_markers.csv",index=False,float_format="%.6g")
    comps.to_csv(ROOT/"composition_sensitivity.csv",index=False,float_format="%.6g")
    (ROOT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    figures(q,main,comps);report(summary,primary,m)
    print(json.dumps(summary,indent=2));print(primary.to_string(index=False));print(comps.to_string(index=False))

if __name__=="__main__":
    main()

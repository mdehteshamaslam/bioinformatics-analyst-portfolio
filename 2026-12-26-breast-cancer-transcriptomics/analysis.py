"""Reproducible, exploratory gene-level differential expression for GSE42568."""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import urllib.request
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import html

ROOT = Path(__file__).resolve().parent
DATA, RESULTS, FIGURES = ROOT / "data", ROOT, ROOT
SOURCES = {
    "GSE42568_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42568/matrix/GSE42568_series_matrix.txt.gz",
        "43b93f72f1d81838dcd2a5b6ccc3bc1875e46230dad0d7346236773a99e32b76"),
    "GPL570.annot.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
        "d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394"),
}
FDR, EFFECT = 0.05, 1.0
NORMAL, TUMOR = "Normal", "Tumor"
COLORS = {NORMAL: "#087e83", TUMOR: "#b14d70"}

def acquire():
    for directory in (DATA, RESULTS, FIGURES):
        directory.mkdir(exist_ok=True)
    for name, (url, expected) in SOURCES.items():
        path = DATA / name
        if not path.exists():
            tmp = path.with_suffix(".part")
            urllib.request.urlretrieve(url, tmp)
            tmp.replace(path)
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Unexpected SHA-256 for {name}: {actual}. Review data revision before proceeding.")

def load():
    meta = {}
    with gzip.open(DATA / "GSE42568_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            row = next(csv.reader([line], delimiter="\t"))
            if row and row[0] in {"!Sample_geo_accession", "!Sample_source_name_ch1", "!Sample_data_processing"}:
                meta[row[0]] = row[1:]
        expr = pd.read_csv(f, sep="\t", comment="!", index_col=0)
    assert expr.index.is_unique and expr.columns.is_unique
    labels = pd.Series(meta["!Sample_source_name_ch1"], index=meta["!Sample_geo_accession"]).map(
        {"Breast tissue, normal": NORMAL, "Breast tissue, cancer": TUMOR})
    assert labels.index.is_unique and set(labels.index) == set(expr.columns)
    labels = labels.loc[expr.columns]
    assert not labels.isna().any() and labels.value_counts().to_dict() == {TUMOR: 104, NORMAL: 17}
    assert all("GC-RMA" in x for x in meta["!Sample_data_processing"])
    # Values are already log2 GC-RMA expression. No re-log or re-normalization.
    with gzip.open(DATA / "GPL570.annot.gz", "rt") as f:
        for line in f:
            if line.startswith("ID\t"):
                cols = line.rstrip("\n").split("\t")
                break
        ann = pd.read_csv(f, sep="\t", names=cols, comment="!", usecols=["ID", "Gene ID", "Gene symbol"],
                          dtype=str, keep_default_na=False, on_bad_lines="error").set_index("ID")
    assert ann.index.is_unique
    return expr, labels, ann

def preprocess(expr, ann):
    x = expr.apply(pd.to_numeric, errors="coerce")
    finite = np.isfinite(x.to_numpy()).all(axis=1)
    complete = x.loc[finite].copy()
    # Exclude missing/ambiguous gene IDs and controls. The median over all eligible
    # probe sets avoids choosing probes based on their observed group differences.
    mapping = ann.reindex(complete.index)
    eligible = mapping["Gene ID"].fillna("").str.fullmatch(r"[1-9][0-9]*") & ~complete.index.str.startswith("AFFX")
    mapped = complete.loc[eligible]
    ids = mapping.loc[eligible, "Gene ID"]
    genes = mapped.groupby(ids).median()
    counts = ids.value_counts().reindex(genes.index)
    symbol = mapping.loc[eligible].assign(gene_id=ids)
    symbol["Gene symbol"] = symbol["Gene symbol"].str.strip()
    def consensus(s):
        values = sorted(set(v for v in s if v and "///" not in v))
        return values[0] if len(values) == 1 else ""
    symbols = symbol.groupby("gene_id")["Gene symbol"].agg(consensus).reindex(genes.index)
    qc = dict(raw_probes=len(x), samples=x.shape[1], missing_or_nonfinite_cells=int((~np.isfinite(x.to_numpy())).sum()),
              dropped_incomplete_probes=int((~finite).sum()), dropped_unmapped_ambiguous_controls=int((~eligible).sum()),
              mapped_probes=len(mapped), collapsed_genes=len(genes), min_log2=float(x.min().min()), max_log2=float(x.max().max()))
    return genes, counts, symbols, qc

def compare(genes, labels, counts, symbols):
    a, b = genes.loc[:, labels.eq(TUMOR)].to_numpy(), genes.loc[:, labels.eq(NORMAL)].to_numpy()
    na, nb = a.shape[1], b.shape[1]
    va, vb = a.var(axis=1, ddof=1), b.var(axis=1, ddof=1)
    se2 = va/na + vb/nb
    # Flat profiles or genes with no within-group variation cannot be tested.
    keep = se2 > 1e-14
    ident = genes.index[keep]
    a,b,va,vb,se2 = a[keep],b[keep],va[keep],vb[keep],se2[keep]
    mean_a,mean_b = a.mean(axis=1),b.mean(axis=1)
    delta=mean_a-mean_b
    df = se2**2 / ((va/na)**2/(na-1) + (vb/nb)**2/(nb-1))
    t=delta/np.sqrt(se2)
    p=2*stats.t.sf(np.abs(t),df)
    q=stats.false_discovery_control(p, method="bh")
    ci=stats.t.ppf(.975,df)*np.sqrt(se2)
    rank = stats.mannwhitneyu(a,b,axis=1,alternative="two-sided",method="asymptotic").pvalue
    rank_q=stats.false_discovery_control(rank, method="bh")
    # Sensitivity to the small comparison arm: range of effect estimates after
    # excluding each normal sample in turn, without retesting or claiming validation.
    loo = mean_a[:,None] - (b.sum(axis=1)[:,None]-b)/(nb-1)
    min_abs_loo=np.min(np.abs(loo),axis=1)
    screen=(q<=FDR)&(np.abs(delta)>=EFFECT)
    direction=np.where(screen,np.where(delta>0,"Higher in tumor","Lower in tumor"),"Not passing screen")
    result=pd.DataFrame(dict(gene_id=ident, gene_symbol=symbols.loc[ident].to_numpy(),
        probe_count=counts.loc[ident].to_numpy(), tumor_mean_log2=mean_a,normal_mean_log2=mean_b,
        log2_fold_change=delta, ci95_low=delta-ci,ci95_high=delta+ci,welch_t=t,welch_df=df,
        p_value=p,bh_q=q,mann_whitney_q=rank_q, min_abs_loo_log2fc=min_abs_loo,screen=direction))
    assert np.isfinite(result[["p_value","bh_q","log2_fold_change"]].to_numpy()).all()
    assert result.gene_id.is_unique and result.bh_q.between(0,1).all()
    result=result.sort_values(["bh_q","gene_id"],kind="stable").reset_index(drop=True)
    return result

def make_figures(genes, labels, result, qc):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.labelcolor":"#24374a","text.color":"#172e41",
                         "axes.titleweight":"bold","axes.titlesize":12,"figure.facecolor":"white"})
    fig, axs=plt.subplots(2,2,figsize=(13,9),layout="constrained")
    fig.suptitle("GSE42568 • Breast cancer transcriptomics",fontsize=20,fontweight="bold")
    ax=axs[0,0]
    for group in (NORMAL,TUMOR):
        z=genes.loc[:,labels.eq(group)].to_numpy()
        qs=np.quantile(z,np.linspace(.01,.99,99),axis=0)
        med=np.median(qs,axis=1); lo,hi=np.quantile(qs,[.25,.75],axis=1)
        ax.plot(np.linspace(1,99,99),med,label=f"{group} (n={z.shape[1]})",color=COLORS[group],lw=2)
        ax.fill_between(np.linspace(1,99,99),lo,hi,color=COLORS[group],alpha=.17)
    ax.set(title="A  |  Expression distribution QC",xlabel="Within-sample expression percentile",ylabel="Log2 GC-RMA expression")
    ax.legend(frameon=False);ax.grid(alpha=.15)
    # Centered PCA on 1,000 most variable genes across all 121 samples; no label-driven selection.
    top=genes.var(axis=1).nlargest(min(1000,len(genes))).index
    pca=PCA(n_components=2,svd_solver="full")
    coordinates=pca.fit_transform(genes.loc[top].T)
    ev=pca.explained_variance_ratio_*100
    ax=axs[0,1]
    for group in (NORMAL,TUMOR):
        a=coordinates[labels.eq(group).to_numpy()]
        ax.scatter(a[:,0],a[:,1],s=32,alpha=.75,label=group,color=COLORS[group],edgecolor="white",linewidth=.3)
    ax.set(title="B  |  Unsupervised PCA (1,000 variable genes)",xlabel=f"PC1 ({ev[0]:.1f}%)",ylabel=f"PC2 ({ev[1]:.1f}%)")
    ax.legend(frameon=False);ax.grid(alpha=.15)
    ax=axs[1,0]
    y=-np.log10(np.maximum(result.bh_q,1e-300))
    palette={"Not passing screen":"#aebdc8","Higher in tumor":COLORS[TUMOR],"Lower in tumor":COLORS[NORMAL]}
    for name,col in palette.items():
        mask=result.screen.eq(name)
        ax.scatter(result.loc[mask,"log2_fold_change"],y[mask],s=8,alpha=.55,c=col,label=name,rasterized=True)
    ax.axvline(-EFFECT,color="#526576",ls="--",lw=1)
    ax.axvline(EFFECT,color="#526576",ls="--",lw=1)
    ax.axhline(-np.log10(FDR),color="#526576",ls="--",lw=1)
    ax.set(title="C  |  Differential expression screen",xlabel="Tumor − normal (log2 expression)",ylabel="−log10(BH q)")
    ax.legend(frameon=False,fontsize=8);ax.grid(alpha=.15)
    ax=axs[1,1]
    hit=result[result.screen.ne("Not passing screen")]
    shown=pd.concat([hit[hit.log2_fold_change>0].head(6),hit[hit.log2_fold_change<0].head(6)]).sort_values("log2_fold_change")
    desc=[f"{s or 'Gene'} ({i})" for s,i in zip(shown.gene_symbol,shown.gene_id)]
    for j,(_,r) in enumerate(shown.iterrows()):
        ax.errorbar(r.log2_fold_change,j,xerr=[[r.log2_fold_change-r.ci95_low],[r.ci95_high-r.log2_fold_change]],
                    fmt="o",color=COLORS[TUMOR if r.log2_fold_change>0 else NORMAL],capsize=3)
    ax.set_yticks(range(len(desc)),desc,fontsize=9)
    ax.axvline(0,color="#526576",lw=1);ax.grid(axis="x",alpha=.15)
    ax.set(title="D  |  Top-ranked screened genes by direction",xlabel="Log2 difference (unadjusted 95% CI)")
    fig.savefig(FIGURES/"analysis_overview.png",dpi=150,bbox_inches="tight")
    plt.close(fig)
    qc.update(pca_pc1_percent=float(ev[0]),pca_pc2_percent=float(ev[1]))
    return qc

def dashboard(result,qc):
    # A local, standalone report: no internet dependencies or sample-level values.
    import base64
    image=base64.b64encode((FIGURES/"analysis_overview.png").read_bytes()).decode()
    hits=result[result.screen.ne("Not passing screen")].head(200)
    rows="".join(f'<tr data-direction="{html.escape(r.screen)}"><td>{html.escape(r.gene_symbol or "—")}</td><td>{r.gene_id}</td><td>{r.log2_fold_change:.3f}</td><td>{r.bh_q:.3g}</td><td>{r.mann_whitney_q:.3g}</td><td>{r.min_abs_loo_log2fc:.3f}</td></tr>' for r in hits.itertuples())
    source="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568"
    (ROOT/"report.html").write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Breast cancer transcriptomics | GSE42568</title><style>
*{{box-sizing:border-box}}body{{font:16px system-ui,sans-serif;color:#1b3144;background:#f0f5f5;margin:0}}main{{max-width:1180px;margin:auto;padding:30px}}header{{background:#133648;color:white;padding:32px;border-radius:16px}}header p{{max-width:760px;line-height:1.55}}h1{{margin:6px 0;font-size:clamp(24px,4vw,42px)}}h2{{font-size:23px}}.kpis{{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin:22px 0}}.kpi,section{{background:#fff;border:1px solid #d6e3e3;border-radius:14px;padding:18px}}.kpi strong{{font-size:32px;display:block;color:#087e83}}section{{margin:16px 0}}img{{display:block;width:100%;height:auto}}label{{display:inline-block;margin:8px 12px 8px 0}}input,select{{font:inherit;padding:8px;border:1px solid #97aeb6;border-radius:6px}}.table{{max-height:540px;overflow:auto}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{padding:10px;text-align:left;border-bottom:1px solid #e3eaea;white-space:nowrap}}th{{position:sticky;top:0;background:#133648;color:white}}a{{color:#087e83}}footer{{font-size:14px;line-height:1.6}}@media(max-width:600px){{main{{padding:12px}}header{{padding:20px}}}}
</style><main><header><small>MOHD EHTESHAM · BIOINFORMATICS PORTFOLIO · 01</small><h1>Breast cancer transcriptomics</h1><p>Exploring differences in gene-level expression between primary breast tumor and normal tissue using public GC-RMA microarray data. Research-only, unadjusted observational contrasts.</p></header>
<div class="kpis"><div class="kpi"><strong>{qc['samples']}</strong>Samples (104 tumor / 17 normal)</div><div class="kpi"><strong>{qc['tested_genes']:,}</strong>Genes tested</div><div class="kpi"><strong>{qc['higher']:,}</strong>Higher in tumor</div><div class="kpi"><strong>{qc['lower']:,}</strong>Lower in tumor</div></div>
<section><h2>Analysis overview</h2><p>Screen: BH q ≤ 0.05 and absolute log2 difference ≥ 1. PCA is exploratory.</p><img alt="Four scientific charts: expression QC, PCA, volcano plot and effect estimates" src="data:image/png;base64,{image}"></section>
<section><h2>Explore the top 200 screened genes</h2><label for="gene">Find gene <input id="gene" placeholder="Symbol or Entrez ID"></label><label for="direction">Direction <select id="direction"><option value="">All</option><option>Higher in tumor</option><option>Lower in tumor</option></select></label><p id="count" aria-live="polite"></p><div class="table"><table><thead><tr><th>Symbol</th><th>Entrez ID</th><th>Log2 difference</th><th>BH q</th><th>Rank-test q</th><th>Min |leave-one-out effect|</th></tr></thead><tbody>{rows}</tbody></table></div></section>
<footer><p>Data: <a href="{source}">NCBI GEO GSE42568</a> · <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570">GPL570 annotation</a>. The full gene-level table, calculations, data access instructions and caveats are in this project. No clinical prediction, causal or diagnostic claims.</p></footer></main>
<script>const gene=document.getElementById('gene'),dir=document.getElementById('direction'),rows=[...document.querySelectorAll('tbody tr')];function filter(){{let n=0;for(const row of rows){{const match=(row.cells[0].textContent+' '+row.cells[1].textContent).toLowerCase().includes(gene.value.trim().toLowerCase())&&(!dir.value||row.dataset.direction===dir.value);row.hidden=!match;n+=Number(match)}}document.getElementById('count').textContent=n+' of '+rows.length+' displayed genes'}}gene.addEventListener('input',filter);dir.addEventListener('change',filter);filter();</script></html>""",encoding="utf-8")

def main():
    acquire()
    expr,labels,ann=load()
    genes,counts,symbols,qc=preprocess(expr,ann)
    result=compare(genes,labels,counts,symbols)
    hit=result[result.screen.ne("Not passing screen")]
    qc.update(tested_genes=len(result), untestable_genes=len(genes)-len(result),
        bh_only=int((result.bh_q<=FDR).sum()), screened=len(hit),
        higher=int((hit.log2_fold_change>0).sum()),lower=int((hit.log2_fold_change<0).sum()),
        rank_test_supported=int((hit.mann_whitney_q<=FDR).sum()),
        loo_effect_threshold_retained=int((hit.min_abs_loo_log2fc>=EFFECT).sum()),
        group_counts=labels.value_counts().to_dict(), fdr_threshold=FDR, absolute_log2fc_threshold=EFFECT)
    qc=make_figures(genes,labels,result,qc)
    result.to_csv(RESULTS/"differential_expression.csv",index=False,float_format="%.10g")
    hit.head(50).to_csv(RESULTS/"top_50.csv",index=False,float_format="%.10g")
    (RESULTS/"summary.json").write_text(json.dumps(qc,indent=2)+"\n")
    dashboard(result,qc)
    print(json.dumps(qc,indent=2))
    print(hit.head(12)[["gene_id","gene_symbol","log2_fold_change","bh_q","mann_whitney_q"]].to_string(index=False))

if __name__=="__main__":
    main()

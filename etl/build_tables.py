"""Step 1 of 2: analysis repo -> data/parquet/, the committed tables the portal is built from.

Reads the analysis repo (macrophage-2026) and never writes to it. Needs that repo's conda env,
because the table locations come from its `src.macrophage` module:

    conda run --no-capture-output -n macrophage-2026 python etl/build_tables.py

Run it only when the analysis changes, then commit the parquet. Everything downstream
(build_bundle.py, the site, CI) reads data/parquet/ and nothing else.

Sources
    whole proteome   FIGURE1_PANELS/volcano_plot/2026_ontology/volcano_data_long_format.csv (log2FC, p, Regulation)
                     and the per-channel ratio table under dev/test_data (replicate points)
    RNA-seq          load_deg(condition) for the DESeq2 log2FoldChange, lfcSE, pvalue and padj;
                     rna/counts_27samples.tsv for the replicate points
                     build_rna_seq() of rna/build_data_s1.py (sheet S1-1, for the Excel download)
    reactivity       RC_LONG_FORMAT
    phospho          phosphoproteomics/normalized_phosphorylation_table.csv (sites and their channels)
    metabolomics     build_metabolomics() of metabolomics/build_data_s3.py (the Data S3 sheet)
    IP-MS            build_ipms() of whole_proteome/build_data_s2.py (sheet S2-7)

All fold changes are written as log2 against M0, the units the portal shows.

RNA bars and replicate points follow the T cell portal (etl/build_db.py there): the bar is the
DESeq2 estimate, and the points are raw counts normalized with median-of-ratios size factors,
log2(count + 0.5), minus the mean of the gene's M0 replicates. Never derive the bar from the points.
"""
import importlib
import re
import sys

import numpy as np
import pandas as pd
import polars as pl

from common import COND, CURATED, PARQUET, PH_CHANNELS, PH_DONORS, RC_COND, RNA_DONORS, SETS, TABLES
from src.macrophage import FIGURE1_PANELS, RC_LONG_FORMAT, REPO_ROOT, load_deg

WP_CHANNELS = ("/Users/henrysanford/dev/test_data/macrophage/01_whole_proteome/03_results/3_reps/"
               "03_combined_files/1/03_combfiles_forpca_channelratio_or_rawsignal_wp.csv")
written = {}


def write(name, df):
    assert name in TABLES, name
    PARQUET.mkdir(parents=True, exist_ok=True)
    df.write_parquet(PARQUET / f"{name}.parquet", compression="zstd")
    written[name] = df.height


# ---------------------------------------------------------------- whole proteome
vol = pl.read_csv(FIGURE1_PANELS / "volcano_plot/2026_ontology/volcano_data_long_format.csv",
                  infer_schema_length=40000)
genes = (vol.sort("index").unique("uniprot", keep="first", maintain_order=True)
         .select("uniprot", "protein", "description", *SETS))
dup = genes.filter(pl.col("protein").is_duplicated())["protein"].unique().to_list()
print("proteins", genes.height, "duplicate symbols", len(dup), dup[:10])
# one row per symbol: the portal is keyed by gene symbol
genes = genes.unique("protein", keep="first", maintain_order=True).filter(pl.col("protein").is_not_null())
uni = genes["uniprot"].to_list()
write("proteins", genes.with_columns(
    pl.col("description").fill_null("").str.replace(r"\s+OS=.*$", "").str.strip_chars(),
    *[pl.col(s).cast(pl.Boolean) for s in SETS]))

wp = (vol.filter(pl.col("uniprot").is_in(uni), pl.col("condition").is_in(COND))
      .select("uniprot", "condition", pl.col("log2_FC").alias("log2_fc"),
              pl.col("-log10_pval").alias("neg_log10_p"), pl.col("Regulation").alias("regulation")))
write("whole_proteome", wp)
for c in COND:
    r = wp.filter(pl.col("condition") == c)["regulation"]
    print(c, "WP sig up", int((r == "Significant Up").sum()), "down", int((r == "Significant Down").sum()))

# replicate channels -> per-donor log2(channel / donor M0 mean)
ab = pd.read_csv(WP_CHANNELS, index_col=0)
ab = ab.rename(columns={c: re.sub(r"_processed.*", "", c) for c in ab.columns})
ab = ab.drop_duplicates("uniprot").set_index("uniprot").reindex(uni)
donors = sorted({m.group(1) for c in ab.columns if (m := re.match(r"M0_(D\d+)_\d", c))})
parts = []
for d in donors:
    m0 = ab[[f"M0_{d}_1", f"M0_{d}_2"]].replace(0, np.nan).mean(axis=1)
    for c in COND:
        for t in (1, 2):
            col = f"{c}_{d}_{t}"
            if col not in ab.columns:
                continue
            with np.errstate(divide="ignore", invalid="ignore"):
                v = np.log2(ab[col].replace(0, np.nan) / m0)
            v = v[np.isfinite(v)]
            parts.append(pl.DataFrame({"uniprot": v.index.to_list(), "condition": c, "donor": d,
                                       "channel": t, "log2_fc": v.to_numpy()}))
write("whole_proteome_replicates", pl.concat(parts).with_columns(pl.col("channel").cast(pl.Int8)))
print("donors", donors)

# ---------------------------------------------------------------- RNA (DESeq2)
# Genes are chosen as in the published table, Data S1 (rna/build_data_s1.py, whose constants are used here).
# DESeq2 was run on an annotation that repeats some genes on alternate contigs, and its coding tables hold one
# copy per symbol and comparison, not always the same one. Only primary-assembly genes are kept, so a symbol
# whose copy in a comparison was an alternate one has no fold change there, as in Data S1.
# The two copies of a pseudoautosomal gene are interchangeable; both go under the id of the X copy.
sys.path.insert(0, str(REPO_ROOT / "rna"))
s1 = importlib.import_module("build_data_s1")
parts = []
for j, c in enumerate(COND):
    d = load_deg(c)
    primary = d["chr"].astype(str).isin(s1.PRIMARY_CONTIGS)
    print(c, "RNA rows off the primary assembly, dropped:", int((~primary).sum()))
    d = d[primary].copy()
    d["gene.id"] = d["gene.id"].str.removesuffix(s1.PAR_Y_SUFFIX)
    if j == 0:
        print("is.significant rule check:",
              pd.crosstab(d["is.significant"], (d["padj"] < 0.05) & (d["log2FoldChange"].abs() >= 1)).to_dict())
    parts.append(pl.DataFrame({
        "condition": c,
        "gene_symbol": pl.Series([s if isinstance(s, str) else None for s in d["gene.symbol"]], dtype=pl.Utf8),
        "gene_id": pl.Series([e if isinstance(e, str) else None for e in d["gene.id"]], dtype=pl.Utf8),
        "log2_fc": d["log2FoldChange"].to_numpy(dtype=float),
        "lfc_se": d["lfcSE"].to_numpy(dtype=float),
        "pvalue": d["pvalue"].to_numpy(dtype=float),
        "padj": d["padj"].to_numpy(dtype=float),
    }))
rna = pl.concat(parts)
assert not rna.select("gene_id", "condition").is_duplicated().any(), "a gene has two rows in one comparison"
write("rna", rna)
print("RNA genes", rna["gene_id"].n_unique())

# the published sheet itself, for the Excel download
sheet = s1.build_rna_seq()
write("rna_s1", pl.from_pandas(sheet.assign(chr=sheet["chr"].astype(str))))

# Replicate points, following the T cell portal (etl/build_db.py: build_rna_replicates): raw counts,
# DESeq2 median-of-ratios size factors, log2(count + 0.5), minus the mean of the gene's M0 replicates.
# The bar stays the DESeq2 log2FoldChange; these points are supporting evidence only.
cnt = pd.read_csv(REPO_ROOT / "rna/counts_27samples.tsv", sep="\t", index_col=0).astype(float)
labels = "M0 TLR1-2 TLR3 TLR4 TLR7 TLR8 TLR9 STING M0-High".split()
positive = cnt[(cnt > 0).all(axis=1)]
logc = np.log(positive)
size_factors = np.exp(logc.sub(logc.mean(axis=1), axis=0).median(axis=0))
print("size factors", size_factors.round(2).to_dict())
lognorm = np.log2(cnt.div(size_factors, axis=1) + 0.5)
known = set(rna["gene_id"].to_list())
sub = lognorm.loc[[e for e in lognorm.index if e in known]]
m0 = sub[[f"{d}_1" for d in RNA_DONORS]].mean(axis=1).to_numpy()
parts = []
for c in COND:
    k = labels.index(c) + 1
    for d in RNA_DONORS:
        parts.append(pl.DataFrame({"gene_id": sub.index.to_list(), "condition": c, "donor": d,
                                   "log2_fc": sub[f"{d}_{k}"].to_numpy() - m0}))
reps = pl.concat(parts)
write("rna_replicates", reps)
# agreement between the mean of the replicate points and the DESeq2 estimate
chk = (reps.group_by("gene_id", "condition").agg(pl.col("log2_fc").mean().alias("rep_mean"))
       .join(rna.unique(["gene_id", "condition"], keep="last"), on=["gene_id", "condition"]))
print("replicate mean vs DESeq2 log2FC: median |diff|",
      round(float((chk["rep_mean"] - chk["log2_fc"]).abs().median()), 3))

# ---------------------------------------------------------------- reactivity
rc = pl.read_csv(RC_LONG_FORMAT, infer_schema_length=50000)
rc = rc.filter(pl.col("protein").is_not_null() & pl.col("residue").is_not_null()).sort("protein", "pos", maintain_order=True)


def log2pc(col):
    """Percent of control -> log2 fold change; a zero or missing percentage has no log."""
    x = rc[col].cast(pl.Float64).to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        return pl.Series(np.where(x > 0, np.log2(x / 100), np.nan)).fill_nan(None)


write("reactivity", rc.select(
    "protein", "residue", "pos", "condition",
    log2pc("rc_percent_control").alias("rc_log2_fc"),
    pl.col("direction_of_reactivity_change").alias("direction"),
    log2pc("wp_percent_control").alias("protein_log2_fc")))
print("rc proteins", rc["protein"].n_unique(), "residues", rc.select("protein", "residue").n_unique(),
      "conditions", sorted(set(rc["condition"].to_list()) & set(RC_COND)))

# ---------------------------------------------------------------- phospho (TLR4 vs M0)
ph = pd.read_csv(REPO_ROOT / "phosphoproteomics/normalized_phosphorylation_table.csv")
pc = {c.split("_phospho")[0]: c for c in ph.columns if "_phospho" in c}
ph = ph.dropna(subset=["protein", pc["log2_FC"]])
write("phospho", pl.DataFrame({
    "protein": ph["protein"].astype(str).to_list(),
    "residue": ph["residue"].astype(str).to_list(),
    "log2_fc": ph[pc["log2_FC"]].to_numpy(dtype=float),
    "neg_log10_p": ph[pc["-log10_pval"]].to_numpy(dtype=float),
    "regulation": pl.Series([r if isinstance(r, str) else None for r in ph[pc["Regulation"]]], dtype=pl.Utf8),
}))
print("phospho sites", len(ph), "proteins", ph["protein"].nunique(), ph[pc["Regulation"]].value_counts().to_dict())

# Replicate level: each TLR4 channel over the mean of the same donor's M0 channels, the way the proteome
# replicates are expressed. The site's own log2_fc is the ratio of the two pooled means, so it sits among
# these points. A channel with no signal, or a donor with no M0 signal, has no log ratio and is left out.
parts = []
with np.errstate(divide="ignore", invalid="ignore"):
    for donor in PH_DONORS:
        m0 = ph[[f"M0_{donor}_{i}" for i in PH_CHANNELS]].mean(axis=1).to_numpy(dtype=float)
        for i in PH_CHANNELS:
            parts.append(pd.DataFrame({
                "site": np.arange(len(ph)), "protein": ph["protein"].astype(str).to_numpy(),
                "residue": ph["residue"].astype(str).to_numpy(), "donor": donor, "channel": i,
                "log2_fc": np.log2(ph[f"TLR4_{donor}_{i}"].to_numpy(dtype=float) / m0)}))
ph_rep = pd.concat(parts, ignore_index=True)
measured = int(ph_rep["log2_fc"].notna().sum())
ph_rep = ph_rep[np.isfinite(ph_rep["log2_fc"])].sort_values(["site", "donor", "channel"], kind="stable")
write("phospho_replicates", pl.DataFrame({
    "protein": ph_rep["protein"].to_list(), "residue": ph_rep["residue"].to_list(), "donor": ph_rep["donor"].to_list(),
    "channel": pl.Series(ph_rep["channel"].to_list(), dtype=pl.Int8), "log2_fc": ph_rep["log2_fc"].to_numpy(dtype=float)}))
site_mean = ph_rep.groupby("site")["log2_fc"].mean().reindex(range(len(ph))).to_numpy()
site_fc = ph[pc["log2_FC"]].to_numpy(dtype=float)
both = np.isfinite(site_mean) & np.isfinite(site_fc)
print(f"phospho replicate points {len(ph_rep):,} ({measured - len(ph_rep)} with zero signal left out); "
      f"mean of points vs site log2FC: median |diff| {np.median(np.abs(site_mean[both] - site_fc[both])):.3f}")

# ---------------------------------------------------------------- UniProt function, curated proteins only
fn_text = {}
for (prot,), g in rc.filter(pl.col("protein").is_in(CURATED)).group_by(["protein"], maintain_order=True):
    f = g["uniprot_function"][0]
    if f:
        fn_text[prot] = f
for s in CURATED:
    if s not in fn_text:
        hit = ph.loc[ph["protein"] == s, "uniprot_function"].dropna()
        if len(hit):
            fn_text[s] = hit.iloc[0]
write("protein_function", pl.DataFrame({"protein": list(fn_text), "function": list(fn_text.values())}))

# ---------------------------------------------------------------- download-only tables
# Metabolomics and IP-MS are not plotted by the portal. They are offered as downloads, exactly as the
# analysis repo builds them for the supplementary workbooks, so the two cannot drift apart.
for folder in ("", "whole_proteome", "metabolomics"):
    sys.path.insert(0, str(REPO_ROOT / folder))
write("metabolomics", pl.from_pandas(importlib.import_module("metabolomics.build_data_s3").build_metabolomics()))
write("ipms", pl.from_pandas(importlib.import_module("whole_proteome.build_data_s2").build_ipms()))

assert set(written) == set(TABLES), set(TABLES) - set(written)
for name, rows in written.items():
    size = (PARQUET / f"{name}.parquet").stat().st_size
    print(f"{name:28s}{rows:>9,} rows {size / 1e6:6.2f} MB")

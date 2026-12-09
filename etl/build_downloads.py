"""data/parquet/ -> the files behind the Bulk download table.

    python etl/build_downloads.py

Writes site/downloads/ (one CSV per table, README.txt, and a zip of them all) and
site/data/downloads.js, the list the page reads to draw the table with row counts and sizes.
Needs only this repo and requirements.txt, so CI runs it next to build_bundle.py.

The CSVs are the parquet tables in long form, with the protein or gene symbol joined on. Fold
changes and -log10 p-values are rounded to four decimals; adjusted p-values are left as they are.
Metabolomics and IP-MS are written unchanged, as the supplementary sheets they come from.
"""
import json
import zipfile

import polars as pl

from common import DOWNLOADS, DOWNLOADS_MANIFEST, PARQUET

ZIP_NAME = "macrophage_activation_data.zip"
MANUSCRIPT = "https://www.biorxiv.org/content/10.64898/2026.09.25.754469v1"


def table(name):
    return pl.read_parquet(PARQUET / f"{name}.parquet")


def r4(*cols):
    return [pl.col(c).round(4) for c in cols]


proteins = table("proteins").select("uniprot", "protein", "description")
rna = table("rna")
# one symbol per gene id, for the replicate table
symbol_of = rna.select("gene_id", "gene_symbol").unique("gene_id", keep="first", maintain_order=True)

# file name -> (label, what the page says about it, table, column notes for the README)
FILES = {
    "whole_proteome.csv": (
        "Whole proteome", "log₂ fold change vs M0, −log₁₀ p and regulation call, per protein and stimulus",
        table("whole_proteome").join(proteins, on="uniprot", how="left")
        .select("uniprot", "protein", "description", "condition", *r4("log2_fc", "neg_log10_p"), "regulation"),
        ["uniprot, protein, description: UniProt accession, gene symbol, protein name",
         "condition: the stimulus; every value is against M0, the unstimulated macrophages",
         "log2_fc: log2 fold change in protein abundance (TMT), 3 donors",
         "neg_log10_p: -log10 of the p-value",
         "regulation: the call used in the manuscript (p < 0.05 and 1.5-fold for Significant Up / Down)"]),
    "whole_proteome_replicates.csv": (
        "Whole proteome replicates", "each TMT channel as a log₂ ratio to that donor’s mean M0",
        table("whole_proteome_replicates").join(proteins.select("uniprot", "protein"), on="uniprot", how="left")
        .select("uniprot", "protein", "condition", "donor", "channel", *r4("log2_fc")),
        ["donor, channel: 3 donors, two TMT channels each",
         "log2_fc: log2 of the channel over the mean of that donor's two M0 channels",
         "These are the points drawn over the bars; the bar itself is log2_fc in whole_proteome.csv."]),
    "rna.csv": (
        "Bulk RNA-seq", "DESeq2 log₂ fold change, its standard error and adjusted p, per gene and stimulus",
        rna.select("gene_symbol", "gene_id", "condition", *r4("log2_fc", "lfc_se"), "padj"),
        ["gene_symbol, gene_id: gene symbol and Ensembl gene id (all coding genes DESeq2 tested)",
         "log2_fc, lfc_se: DESeq2 log2FoldChange vs M0 and its standard error (lfcSE), 3 donors",
         "padj: DESeq2 adjusted p-value, unrounded"]),
    "rna_replicates.csv": (
        "RNA-seq replicates", "each donor as a log₂ normalised count over the gene’s mean M0",
        table("rna_replicates").join(symbol_of, on="gene_id", how="left")
        .select("gene_symbol", "gene_id", "condition", "donor", *r4("log2_fc")),
        ["log2_fc: log2(normalised count + 0.5) minus the mean of the gene's three M0 values;",
         "  counts are normalised with DESeq2 median-of-ratios size factors",
         "These are the points drawn over the bars; the bar itself is log2_fc in rna.csv."]),
    "reactivity.csv": (
        "Cysteine reactivity", "log₂ reactivity change, the reactivity-change call and the protein’s log₂ fold change, per cysteine and stimulus",
        table("reactivity").select("protein", "residue", "pos", "condition", *r4("rc_log2_fc"), "direction", *r4("protein_log2_fc")),
        ["protein, residue, pos: gene symbol, cysteine (e.g. C123) and its position",
         "rc_log2_fc: log2 of cysteine reactivity (IA-DTB TMT-ABPP) over M0; inf where M0 had no signal",
         "direction: Higher / Lower / unchanged, the manuscript's reactivity-change call. It compares a cysteine",
         "  with the protein's other cysteines and with its expression, so it is not a threshold on rc_log2_fc.",
         "protein_log2_fc: the protein's expression change in the same experiment",
         "Not profiled for TLR9."]),
    "phospho.csv": (
        "Phosphoproteomics", "TLR4 vs M0 per phosphosite, normalised to protein expression",
        table("phospho").select("protein", "residue", *r4("log2_fc", "neg_log10_p"), "regulation"),
        ["protein, residue: gene symbol and phosphosite",
         "log2_fc, neg_log10_p: TLR4 (LPS) vs M0 after normalising to whole-proteome expression",
         "regulation: Significant Up / Down = p < 0.05 and more than 2-fold"]),
    "phospho_replicates.csv": (
        "Phosphoproteomics replicates", "each TLR4 TMT channel as a log₂ ratio to that donor’s mean M0",
        table("phospho_replicates").select("protein", "residue", "donor", "channel", *r4("log2_fc")),
        ["donor, channel: 4 donors, three TMT channels each; a site is quantified in two to four donors",
         "log2_fc: log2 of the TLR4 channel over the mean of that donor's M0 channels",
         "These are the points drawn over the bars; the bar itself is log2_fc in phospho.csv,",
         "  the ratio of the pooled TLR4 and M0 means."]),
    "metabolomics.csv": (
        "Polar metabolomics", "TLR4 vs M0 for 179 metabolites: annotations, per-sample intensities and statistics (the Data S3 sheet)",
        table("metabolomics"),
        ["One row per metabolite, as in Data S3 of the manuscript: identifiers and classes, then per-sample",
         "cell-volume-normalised (QRILC-imputed) and raw intensities, then the TLR4 vs M0 statistics.",
         "Not plotted in the portal."]),
    "ipms.csv": (
        "FERRY IP-MS", "Fy2 and Tbck pulldowns in M0 and LPS with IgG controls (sheet S2-7 of Data S2)",
        table("ipms"),
        ["One row per protein, as in sheet S2-7 of Data S2: annotations, per-sample signal for each bait and",
         "its IgG control, the three comparisons per bait, then the CRAPome columns.",
         "Not plotted in the portal."]),
}

DOWNLOADS.mkdir(parents=True, exist_ok=True)
for old in DOWNLOADS.iterdir():
    old.unlink()

readme = ["Macrophage activation data portal: processed data", "",
          "Primary human macrophages stimulated through one Toll-like receptor or STING at a time",
          "(TLR1-2, TLR3, TLR4, TLR7, TLR8, TLR9, STING), compared with unstimulated macrophages (M0).",
          f"Manuscript: {MANUSCRIPT}", "",
          "All fold changes are log2 of stimulus over M0. Fold changes and -log10 p-values are rounded to",
          "four decimals. Files are comma-separated with a header row; empty cells are missing values.", ""]
manifest = []
for name, (label, note, df, columns) in FILES.items():
    path = DOWNLOADS / name
    df.write_csv(path)
    manifest.append(dict(file=name, label=label, note=note, rows=df.height, bytes=path.stat().st_size))
    readme += [f"{name}  ({df.height:,} rows)", *[f"  {line}" for line in columns], ""]
    print(f"{name:32s}{df.height:>9,} rows {path.stat().st_size / 1e6:6.2f} MB")
(DOWNLOADS / "README.txt").write_text("\n".join(readme))

zip_path = DOWNLOADS / ZIP_NAME
with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for name in [*FILES, "README.txt"]:
        z.write(DOWNLOADS / name, name)
manifest.append(dict(file=ZIP_NAME, label="All processed data", note="every table above, with a README describing the columns",
                     rows=None, bytes=zip_path.stat().st_size))
print(f"{ZIP_NAME:32s}{'':>14} {zip_path.stat().st_size / 1e6:6.2f} MB")

DOWNLOADS_MANIFEST.write_text("const DOWNLOADS = " + json.dumps(manifest, ensure_ascii=False, indent=1) + ";\n")

"""data/parquet/ -> the files behind the Bulk download table.

    python etl/build_downloads.py

Writes site/downloads/ (one CSV per table, README.txt, a zip of them all, and one Excel workbook of
the summary tables) and
site/data/downloads.js, the list the page reads to draw the table with row counts and sizes.
Needs only this repo and requirements.txt, so CI runs it next to build_bundle.py.

The CSVs are the parquet tables in long form, with the protein or gene symbol joined on. Fold
changes and -log10 p-values are rounded to four decimals; DESeq2 p-values and adjusted p-values are left as they are.
Metabolomics and IP-MS are written unchanged, as the supplementary sheets they come from.
The workbook holds the same values unrounded, in the wide layout of the supplementary data files; its
RNA sheet is sheet S1-1 of Data S1.
"""
import datetime
import json
import zipfile

import polars as pl
import polars.selectors as cs
import xlsxwriter

from common import DOWNLOADS, DOWNLOADS_MANIFEST, PARQUET, SETS

ZIP_NAME = "macrophage_activation_data.zip"
# For readers who work in Excel, where opening a CSV can turn gene symbols such as SEPT1 into dates.
# Laid out like the manuscript's supplementary workbooks; the replicate points are left as CSV.
XLSX_NAME = "macrophage_activation_summary.xlsx"
# the order of the stimulus blocks in Data S1 and S2
XLSX_COND = ["TLR1-2", "STING", "TLR3", "TLR4", "TLR7", "TLR8", "TLR9"]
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
        "Bulk RNA-seq", "DESeq2 log₂ fold change, its standard error, p and adjusted p, per gene and stimulus",
        rna.select("gene_symbol", "gene_id", "condition", *r4("log2_fc", "lfc_se"), "pvalue", "padj"),
        ["gene_symbol, gene_id: gene symbol and Ensembl gene id; coding genes on the primary assembly, as in Data S1",
         "  A gene has no row for a stimulus where DESeq2 gave no estimate for it, or gave one only for a duplicate",
         "  copy of the gene on an alternate contig, which Data S1 leaves out.",
         "log2_fc, lfc_se: DESeq2 log2FoldChange vs M0 and its standard error (lfcSE), 3 donors",
         "pvalue: DESeq2 p-value, unrounded; the portal and Fig. 1d call a gene changed at pvalue < 0.05 and more than 1.5-fold",
         "padj: DESeq2 Benjamini-Hochberg adjusted p-value, unrounded"]),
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
manifest.append(dict(file=ZIP_NAME, label="All processed data", note="every CSV above, with a README describing the columns",
                     rows=None, bytes=zip_path.stat().st_size))
print(f"{ZIP_NAME:32s}{'':>14} {zip_path.stat().st_size / 1e6:6.2f} MB")

# ---------------------------------------------------------------- the workbook
# The house style of the supplementary data files (src/supp_data.py in the analysis repo): a contents tab, then per
# sheet a bold title, a methods sentence, the header on row 3 and a striped table, one row per gene, protein or site
# with a block of columns per stimulus. The tabs carry no S1-1 style numbers, as this is not the supplementary file.


def blocks(df, ids, metrics):
    """Long table -> one row per `ids`, in order of first appearance, with "<stimulus> vs M0 <metric>" columns."""
    wide = df.select(ids).unique(maintain_order=True)
    for c in [c for c in XLSX_COND if c in df["condition"]]:
        block = df.filter(pl.col("condition") == c).select(*ids, *[pl.col(k).alias(f"{c} vs M0 {v}") for k, v in metrics.items()])
        wide = wide.join(block, on=ids, how="left", validate="1:1", maintain_order="left")
    return wide


# tab -> (title, methods sentence, identifier columns kept in view, table)
SHEETS = {
    "Bulk RNA Sequencing Data": (
        "Differential gene expression analysis of bulk RNA-Seq data from M0 and TLR/STING stimulated macrophages (Data S1 of the manuscript).",
        "Differential gene expression analysis was performed with DESeq2, using its median-of-ratios method to normalize RNA counts. "
        "Genes with zero mapped reads were excluded from display. Each stimulus was compared against M0 (denoted M0_Low in the "
        "corresponding GEO submission). Normalized counts for each stimulus and donor are shown to the right of the differential "
        "expression statistics. Genes are the union across the seven comparisons. Genes are restricted to the primary assembly. "
        "Data are from n = 3 donors.",
        6, table("rna_s1")),
    "Unenriched proteomics": (
        "Whole proteome data from M0 and TLR/STING-stimulated macrophages.",
        "TMT-exp data showing protein expression changes in macrophages stimulated with TLR/STING agonists compared to M0 macrophages. "
        "Regulation marks a protein Significant Up or Significant Down at p < 0.05 and a fold change greater than 1.5. "
        "Data are from n = 3 donors.",
        3, blocks(table("whole_proteome").join(proteins, on="uniprot", how="left", maintain_order="left"), ["uniprot", "protein", "description"],
                  {"log2_fc": "log2_FC", "neg_log10_p": "-log10_pval", "regulation": "Regulation"})
        .join(table("proteins").select("uniprot", *SETS), on="uniprot", how="left", maintain_order="left")),
    "Cysteine reactivity": (
        "Cysteine reactivity from IA-DTB reactivity TMT-ABPP data, for every quantified cysteine.",
        "Reactivity of each cysteine and expression of its protein in stimulated compared to M0 macrophages, as log2 fold changes. "
        "Direction (Higher, Lower or unchanged) is the manuscript's reactivity-change call, which compares a cysteine with the "
        "protein's other cysteines and with its expression, so it is not a cutoff on the fold change. A fold change is left empty "
        "where M0 had no signal. Not profiled for TLR9. Data are from n = 3 donors.",
        3, blocks(table("reactivity"), ["protein", "residue", "pos"],
                  {"rc_log2_fc": "reactivity log2_FC", "direction": "direction", "protein_log2_fc": "protein log2_FC"})),
    "Phosphoproteomics": (
        "Expression-normalized phosphoproteomics data from M0 and LPS-stimulated macrophages.",
        "Phosphosite quantification in macrophages stimulated with LPS (TLR4) compared to M0 macrophages, normalized to protein "
        "expression. P-values are raw and are not corrected for multiple testing. Regulation marks a phosphosite Significant Up or "
        "Significant Down at p < 0.05 and a fold change greater than 2. Data are from n = 4 donors x 3 technical replicates.",
        2, table("phospho").rename({"log2_fc": "TLR4 vs M0 log2_FC", "neg_log10_p": "TLR4 vs M0 -log10_pval", "regulation": "TLR4 vs M0 Regulation"})),
    "Polar metabolites": (
        "Abundance of polar metabolites in M0 and TLR4 stimulated macrophages (Data S3 of the manuscript).",
        "Polar metabolite abundance values in TLR4 stimulated macrophages compared to M0 macrophages as determined by LC-MS/MS "
        "analysis. The channel ratio values after quantile regression imputation of left censored data (QRILC) are shown alongside "
        "raw signal intensity values and differential abundance calculations. Data are from n = 4 donors.",
        4, table("metabolomics")),
    "Immunoprecipitation MS": (
        "Immunoprecipitation-mass spectrometry data (sheet S2-7 of Data S2 of the manuscript).",
        "Immunoprecipitation-mass spectrometry showing proteins co-enriched with TBCK or PPP1R21 in LPS stimulated macrophages (TLR4) "
        "or unstimulated (M0) macrophages. Data are from n = 3 donors (different donors for each immunoprecipitation assay).",
        3, table("ipms")),
}

xlsx_path = DOWNLOADS / XLSX_NAME
# text stays text: no formulas or links made from what a cell looks like
book = xlsxwriter.Workbook(xlsx_path, {"strings_to_formulas": False, "strings_to_urls": False})
book.set_properties({"title": "Macrophage activation data portal: summary tables", "created": datetime.datetime(2026, 1, 1)})
title_font, methods_font, contents_font = (book.add_format({"font_name": "Arial", "font_size": size, "bold": bold})
                                           for size, bold in ((14, True), (12, False), (14, False)))
contents = book.add_worksheet("contents")
contents.set_column(1, 1, 43.8)
contents.write_row(0, 0, ["#", "Title", "Description"], title_font)
for k, (tab, (title, methods, frozen, df)) in enumerate(SHEETS.items(), start=1):
    contents.write_row(k, 0, [k, tab, title], contents_font)
    sheet = book.add_worksheet(tab)
    sheet.write_string(0, 0, title, title_font)
    sheet.write_string(1, 0, methods, methods_font)
    # Excel has no infinity or NaN
    df = df.with_columns(pl.when(cs.float().is_finite()).then(cs.float()))
    df.write_excel(workbook=book, worksheet=sheet, position=(2, 0), table_name=f"Frame{k:02d}", table_style="Table Style Light 8",
                   column_formats={cs.numeric(): "General"}, autofit=False, freeze_panes=(3, frozen))
book.close()
# the workbook heads the download list
manifest.insert(0, dict(file=XLSX_NAME, label="Summary tables for Excel",
                     note="one workbook laid out like the supplementary data files, with a sheet each for RNA-seq (Data S1), whole proteome, reactivity, phospho, metabolomics and IP-MS; "
                          "gene symbols stay text. Replicate points are CSV only",
                     rows=None, bytes=xlsx_path.stat().st_size))
print(f"{XLSX_NAME:32s}{'':>14} {xlsx_path.stat().st_size / 1e6:6.2f} MB")

DOWNLOADS_MANIFEST.write_text("const DOWNLOADS = " + json.dumps(manifest, ensure_ascii=False, indent=1) + ";\n")

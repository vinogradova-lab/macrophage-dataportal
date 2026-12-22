"""Names shared by the two ETL steps.

    build_tables.py   analysis repo -> data/parquet/   (run locally; needs the analysis repo)
    build_bundle.py   data/parquet/ -> site/data/bundle.js   (needs only this repo; what CI runs)
    build_downloads.py  data/parquet/ -> site/downloads/*.csv + zip, site/data/downloads.js   (same)
"""
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PARQUET = REPO / "data/parquet"
BUNDLE = REPO / "site/data/bundle.js"
DOWNLOADS = REPO / "site/downloads"
DOWNLOADS_MANIFEST = REPO / "site/data/downloads.js"

# stimuli, in display order; M0 is the reference for every fold change
COND = ["TLR1-2", "TLR3", "TLR4", "TLR7", "TLR8", "TLR9", "STING"]
# cysteine reactivity was not profiled for TLR9
RC_COND = ["TLR1-2", "TLR3", "TLR4", "TLR7", "TLR8", "STING"]
RNA_DONORS = ["TZ10", "TZ11", "TZ12"]
# phosphoproteomics: four donors, three TMT channels per condition each (a site is seen in two to four donors)
PH_DONORS = ["d1", "d2", "d3", "d5"]
PH_CHANNELS = [1, 2, 3]
# gene sets carried as true/false columns of proteins.parquet
SETS = ["Electron transport chain", "Mitochondrial", "Mitochondrial translation",
        "Vesicle-mediated transport", "GTPase activity", "Glycolysis"]
# whole-proteome regulation classes; the bundle stores the index
REG = ["Not Significant", "Not Significant Up", "Not Significant Down",
       "Significant but <1.5 FC", "Significant Down", "Significant Up"]
# proteins whose UniProt function text is carried
CURATED = ["TBCK", "PPP1R21", "C12orf4", "FERRY3", "CRYZL1", "GATD1", "CDC42", "STAT4", "SCO2",
           "CAMK1", "S100A4", "RAB5A", "SOD2", "IRF7", "ISG15", "MX1", "IL1B", "NFKB2"]

# The tables in data/parquet/. Row order is part of the contract: build_bundle.py resolves duplicate
# keys by "last row wins", exactly as the analysis tables were read before the split.
TABLES = {
    "proteins": "one row per protein: uniprot, protein (symbol), description, one true/false column per gene set",
    "whole_proteome": "uniprot, condition, log2_fc, neg_log10_p, regulation",
    "whole_proteome_replicates": "uniprot, condition, donor, channel, log2_fc (channel over that donor's mean M0)",
    "rna": "DESeq2 per gene and condition: gene_symbol, gene_id, log2_fc, lfc_se, pvalue, padj (coding genes on the primary assembly, as in Data S1)",
    "rna_replicates": "gene_id, condition, donor, log2_fc (normalised count over the gene's mean M0)",
    "rna_s1": "sheet S1-1 of Data S1: one row per gene, DESeq2 statistics per condition, normalised counts per sample",
    "reactivity": "protein, residue, pos, condition, rc_log2_fc, direction, protein_log2_fc",
    "phospho": "TLR4 vs M0 per phosphosite: protein, residue, log2_fc, neg_log10_p, regulation",
    "phospho_replicates": "protein, residue, donor, channel, log2_fc (TLR4 channel over that donor's mean M0)",
    "protein_function": "protein, function (UniProt text, curated proteins only)",
    # offered as downloads only; the page does not plot them
    "metabolomics": "polar metabolomics, TLR4 vs M0, one row per metabolite (the sheet of Data S3)",
    "ipms": "FERRY IP-MS, Fy2 and Tbck pulldowns, one row per protein (sheet S2-7 of Data S2)",
}

"""Step 2 of 2: data/parquet/ -> site/data/bundle.js, the compact data bundle the page loads.

Needs only this repo and requirements.txt, so CI can run it:

    python etl/build_bundle.py

(On this lab Mac, run it in the conda env, whose polars build works under Rosetta:
`conda run -n macrophage-2026 python etl/build_bundle.py`.)

The browser cannot read parquet without a reader library and a fetch, and a fetch does not work
when the page is opened from disk. So the tables are packed into one script: values are rounded to
0.01 and stored as base64 int16 arrays (missing = -32768), which charts.js decodes.

Where several rows share a key, the last row wins; build_tables.py keeps the source row order.
"""
import base64
import json

import numpy as np
import polars as pl

from common import BUNDLE, COND, PARQUET, PH_CHANNELS, PH_DONORS, RC_COND, REG, RNA_DONORS, SETS


def table(name):
    return pl.read_parquet(PARQUET / f"{name}.parquet")


def b64(arr, dtype):
    return base64.b64encode(np.ascontiguousarray(arr, dtype=dtype).tobytes()).decode()


def q16(a, scale=100):
    a = np.asarray(a, dtype=float)
    out = np.where(np.isfinite(a), np.clip(np.round(a * scale), -32767, 32767), -32768)
    return b64(out, "<i2")


def nan(v):
    return np.nan if v is None else v


# ---------------------------------------------------------------- proteins and whole proteome
genes = table("proteins")
sym = genes["protein"].to_list()
uni = genes["uniprot"].to_list()
n = len(sym)
uidx = {u: i for i, u in enumerate(uni)}
sidx = {s: i for i, s in enumerate(sym)}
setmask = np.zeros(n, dtype=int)
for b, s in enumerate(SETS):
    setmask |= (genes[s].to_numpy().astype(int) << b)

fc = np.full((n, len(COND)), np.nan)
lp = np.full((n, len(COND)), np.nan)
reg = np.zeros((n, len(COND)), dtype=int)
for u, c, f, p, r in table("whole_proteome").iter_rows():
    i, j = uidx[u], COND.index(c)
    fc[i, j] = nan(f)
    lp[i, j] = nan(p)
    reg[i, j] = REG.index(r) if r in REG else 0

# replicate points: two TMT channels per donor
wr = table("whole_proteome_replicates")
donors = sorted(wr["donor"].unique().to_list())
rep_labels = [f"{d} ch{t}" for d in donors for t in (1, 2)]
wprep = np.full((n, len(COND), len(rep_labels)), np.nan)
for u, c, d, t, v in wr.iter_rows():
    wprep[uidx[u], COND.index(c), donors.index(d) * 2 + (t - 1)] = v

# ---------------------------------------------------------------- RNA: only genes matched to a protein, by symbol
rfc = np.full((n, len(COND)), np.nan)
rse = np.full((n, len(COND)), np.nan)
rlp = np.full((n, len(COND)), np.nan)
# Changed or not is decided here, on the unrounded DESeq2 values (p < 0.05, more than 1.5-fold, as in Fig. 1d):
# the bundle keeps -log10 p to 0.01, which would move genes with p just under 0.05 across the line.
# 2 up, 1 down, 0 neither, as regCls in site/js/charts.js returns for the proteome.
rcls = np.zeros((n, len(COND)), dtype=np.int8)
RNA_FC_CUT = np.log2(1.5)
gene_at = {}   # (protein, condition) -> the gene its bar comes from
for c, s, e, f, se, p in table("rna").select("condition", "gene_symbol", "gene_id", "log2_fc", "lfc_se", "pvalue").iter_rows():
    i = sidx.get(s)
    if i is None:
        continue
    j = COND.index(c)
    gene_at[i, j] = e
    rfc[i, j] = nan(f)
    rse[i, j] = nan(se)
    rlp[i, j] = -np.log10(max(p, 1e-300)) if p is not None and p == p else np.nan
    if p is not None and p == p and f is not None and f == f and p < 0.05 and abs(f) > RNA_FC_CUT:
        rcls[i, j] = 2 if f > 0 else 1

# The points of a bar come from the same gene as the bar. Where DESeq2 gives no estimate there is no bar, and the
# points are those of the gene the symbol has in the other conditions.
gene_of = {i: e for (i, _), e in gene_at.items()}
rows_of = {}
for (i, e) in gene_of.items():
    for j in range(len(COND)):
        rows_of.setdefault((gene_at.get((i, j), e), j), []).append(i)
rnarep = np.full((n, len(COND), len(RNA_DONORS)), np.nan)
for e, c, d, v in table("rna_replicates").select("gene_id", "condition", "donor", "log2_fc").iter_rows():
    for i in rows_of.get((e, COND.index(c)), ()):
        rnarep[i, COND.index(c), RNA_DONORS.index(d)] = nan(v)

# ---------------------------------------------------------------- reactivity: residues grouped under their protein
DIR = {"unchanged": 0, "Higher": 1, "Lower": 2}
rc_sym, rc_start, rc_res, rc_v, rc_dir, rc_wp = [], [], [], [], [], []
for (prot,), g in table("reactivity").group_by(["protein"], maintain_order=True):
    rc_sym.append(prot)
    rc_start.append(len(rc_res))
    wp_row = [np.nan] * len(RC_COND)
    for (res,), rg in g.group_by(["residue"], maintain_order=True):
        v = [np.nan] * len(RC_COND)
        dcode = [0] * len(RC_COND)
        for c, r, direction, w in rg.select("condition", "rc_log2_fc", "direction", "protein_log2_fc").iter_rows():
            if c not in RC_COND:
                continue
            j = RC_COND.index(c)
            if r is not None:
                v[j] = r
            dcode[j] = DIR.get(direction, 0)
            if w is not None:
                wp_row[j] = w
        rc_res.append(res)
        rc_v.append(v)
        rc_dir.append("".join(map(str, dcode)))
    rc_wp.append(wp_row)
rc_start.append(len(rc_res))

# ---------------------------------------------------------------- phospho (TLR4 vs M0)
ph = table("phospho")
ph_syms = sorted(ph["protein"].unique().to_list())
pidx = {s: i for i, s in enumerate(ph_syms)}
# replicate points, one row per site in the order of the phospho table: donor by donor, channel by channel
ph_rep_labels = [f"{d} ch{i}" for d in PH_DONORS for i in PH_CHANNELS]
site_of = {key: k for k, key in enumerate(zip(ph["protein"].to_list(), ph["residue"].to_list()))}
assert len(site_of) == ph.height, "phosphosites are not unique by protein and residue"
phrep = np.full((ph.height, len(ph_rep_labels)), np.nan)
for prot, res, donor, channel, v in table("phospho_replicates").select("protein", "residue", "donor", "channel", "log2_fc").iter_rows():
    phrep[site_of[(prot, res)], PH_DONORS.index(donor) * len(PH_CHANNELS) + PH_CHANNELS.index(channel)] = v

fn = table("protein_function")
bundle = dict(
    cond=COND, rcCond=RC_COND, sets=SETS, reg=REG,
    sym=sym, uni=uni, desc=genes["description"].to_list(), setmask=setmask.tolist(),
    wpFc=q16(fc), wpLp=q16(lp), wpReg=b64(reg, "i1"),
    wpRep=q16(wprep), wpRepLabels=rep_labels,
    rnaFc=q16(rfc), rnaSe=q16(rse), rnaLp=q16(rlp), rnaCls=b64(rcls, "i1"), rnaRep=q16(rnarep), rnaRepLabels=RNA_DONORS,
    rcSym=rc_sym, rcStart=rc_start, rcRes=rc_res, rcV=q16(np.array(rc_v)), rcDir="".join(rc_dir),
    rcWp=q16(np.array(rc_wp)),
    phSym=ph_syms, phGene=[pidx[s] for s in ph["protein"].to_list()], phRes=ph["residue"].to_list(),
    phFc=q16(ph["log2_fc"].to_numpy()), phLp=q16(ph["neg_log10_p"].to_numpy()),
    phRep=q16(phrep), phRepLabels=ph_rep_labels,
    fn=dict(zip(fn["protein"].to_list(), fn["function"].to_list())),
)
js = "const BUNDLE = " + json.dumps(bundle, separators=(",", ":"), ensure_ascii=False) + ";\n"
BUNDLE.parent.mkdir(parents=True, exist_ok=True)
BUNDLE.write_text(js)
print(f"{BUNDLE.relative_to(BUNDLE.parents[2])}: {len(js) / 1e6:.2f} MB, {n:,} proteins, "
      f"{int(np.isfinite(rfc).any(axis=1).sum()):,} with RNA, {len(rc_res):,} cysteines, {ph.height:,} phosphosites")

# Workflow — ligand–receptor / cell–cell communication

Two tools in this ecosystem infer ligand–receptor interactions; **pick by whether the data is
spatial** before writing any code. They share the database. Path A is executed on the
`e18_v3_nuclei` fixture, Path B on the LARIS Slide-tags tonsil object (see `data.md`).

## Decision rule — read this first

Key off **spatial coordinates**:

- **Coordinates present** (Visium / Visium HD / Xenium / MERFISH / Stereo-seq / Slide-tags;
  `adata.obsm['spatial']` or `['X_spatial']`; the request mentions neighbourhoods, tissue,
  where) → **LARIS**. Interaction is scored **per cell against its spatial neighbours**, so a pair
  only scores where the partners are adjacent; the sender→receiver summary is derived from that
  and can be drawn on the section.
- **No coordinates — dissociated scRNA / snRNA-seq** (expression + cell-type labels) → **SCALAR**
  (`piaso.tl.runSCALAR`). Every ordered cell-type pair is scored as if contact were possible.
- **Same database**: CellChatDB via `piaso.data.load_lr_database(species)` or
  `laris.datasets.lrDatabase(species)` (human 2951 / mouse 3105 pairs, `annotation` column =
  mechanism). A pair list curated for one transfers to the other.
- **Natural pairing**: SCALAR on the dissociated reference to find which interactions exist in the
  tissue at all, LARIS on the spatial section to ask where they happen.
- **Targeted panel? Count first**: an LR pair needs *both* genes measured (313-gene Xenium: 11 of
  2951; 5,006-gene: 1,637; whole-transcriptome in situ: 2,831; the tonsil: 1,985).

Routing a dissociated dataset to LARIS (its spatial graph is meaningless without coordinates)
or a spatial one to SCALAR is the failure mode to avoid. When both are possible, coordinates win.

## Install

```bash
pip install piaso-tools laris      # SCALAR lives in piaso-tools; laris pulls cosg + scanpy
```

---

## Path A — SCALAR (dissociated single-cell) *(executed)*

`piaso.tl.runSCALAR` scores `interaction = specificity[ligand, sender] × specificity[receptor,
receiver]` against expression-matched control genes: each partner's `n_nearest_neighbors=100`
nearest genes in mean and variance give k × k control products, the p-value is exact over them
(`p = (#{products ≥ observed} + 1) / (k² + 1)`), and BH FDR runs **per sender–receiver pair**;
`n_permutations` is ignored. Both inputs come from the ecosystem: the specificity matrix from
COSG (all genes, detection filter off, so there are no −1 sentinels, which `runSCALAR` refuses;
from 1.2.7 also `piaso.tl.specificity_matrix(adata, groupby=, cosg_mu=10,
cosg_remove_lowly_expressed=False)`, equal to the pivot below on the fixture), the pair list from
CellChatDB via `piaso.data`.

Prerequisites: an AnnData with a normalized layer (`layers["infog"]`), a raw-counts layer (here
`layers["counts"]`; the fixture has counts in `.X`), and a cell-type / cluster column.

```python
import numpy as np, pandas as pd
import piaso, cosg
# adata from end_to_end_scrnaseq.md: layers['infog'], obs['leiden']
adata.layers["counts"] = adata.X.copy()                                   # COSG reads raw counts
cosg.cosg(adata, key_added="cosg", groupby="leiden", layer="counts", n_genes_user=adata.n_vars,
          mu=10, remove_lowly_expressed=False)                            # every gene; no -1 sentinels
names, scores = pd.DataFrame(adata.uns["cosg"]["names"]), pd.DataFrame(adata.uns["cosg"]["scores"])
spec = pd.DataFrame(0.0, index=adata.var_names, columns=names.columns)   # (n_genes, n_groups)
for c in names.columns:
    spec.loc[names[c].values, c] = scores[c].values
# from 1.2.7, one call: spec = piaso.tl.specificity_matrix(adata, groupby="leiden", cosg_mu=10, cosg_remove_lowly_expressed=False)
lr = piaso.data.load_lr_database("mouse")                                 # CellChatDB (3105, 28); "human" -> 2951; annotation= to slice a mechanism
res = piaso.tl.runSCALAR(adata, specificity_matrix=spec, lr_pairs=lr, layer="infog", groupby="leiden",
                         annotation_col="annotation", random_seed=42)
# DataFrame (no adata mutation): ligand, receptor, sender, receiver, interaction_score, p_value, p_value_fdr, nlog10_p_value_fdr, annotation
sig = res[res["p_value_fdr"] < 0.05]
sig.groupby(["sender", "receiver"]).size().sort_values(ascending=False).head()
```
**Out:** a ranked interaction table (1.47 M rows on the fixture: ~3,000 usable pairs × 22² ordered
cluster pairs). With Leiden clusters on 6k nuclei, 423 rows reach FDR < 0.05 in 148 of the 484
sender–receiver pairs, the most from endothelium (cluster 19) to pericytes (cluster 18), led by
Pdgfb → Pdgfrb. SCALAR wants real cell types with sharp markers; on the 20k-nucleus SEA-AD
cortex the tutorial finds VLMC → astrocyte collagen signalling, ICAM2 → ITGAM/ITGB2 endothelium →
microglia, and 1,102 significant interneuron → excitatory interactions. **Counts track
abundance and marker sharpness** — compare pairs of comparable size before saying one type
"talks more".

Plot one pair with the two specificities that produced it, and split by mechanism:

```python
sig = sig.copy()
sig["CellTypeXCellType"] = sig["sender"] + "@" + sig["receiver"]
sig["ligandXreceptor"] = sig["ligand"] + "-->" + sig["receptor"]
sig["ligand_specificity"] = [spec.at[r.ligand, r.sender] for r in sig.itertuples()]
sig["receptor_specificity"] = [spec.at[r.receptor, r.receiver] for r in sig.itertuples()]
piaso.pl.plotLigandReceptorInteraction(interactions_df=sig, specificity_df=spec,
                                       cell_type_pairs=["VLMC@Astrocyte"], ligand_receptor_sep="-->",
                                       top_n=30, y_max=float(np.ceil(sig["interaction_score"].max() * 10) / 10),
                                       heatmap_cmap="Purples", shared_legend=True)
ecm = sig[sig["annotation"] == "ECM-Receptor"]                            # same sender, one mechanism -> a controlled comparison
# piaso.pl.plotLigandReceptorLollipop(sig, cell_type_pairs=[...], col_cell_type_pair="CellTypeXCellType", sort_by_category=True)
```
**Set `y_max` from the data** (default 10; scores top out below 1). The specificity matrix is
the raw COSG λ: scores compare *within* a sender–receiver pair, not across pairs. Use
piaso-tools 1.2.8 or newer for these plots: before it, the horizontal heatmap with one colormap
swapped the ligand and receptor rows and the vertical lollipop mislabelled its rows — redraw
older figures.

---

## Path B — LARIS (spatial) *(executed on the tonsil)*

Two calls: diffuse the pairs over the spatial graph, then score and test. Nothing has to be
prepared for the test.

**Preconditions:** coordinates in `adata.obsm["X_spatial"]` (LARIS's key — copy from `spatial` if
needed), a cell-type column with no missing values, log-normalized `.X`.

```python
import anndata as ad, laris as la
adata = ad.read_h5ad("adata_tonsil.h5ad")                                 # 5,695 cells, obsm['X_spatial'], obs['cell_type']
# adata.obsm["X_spatial"] = np.asarray(adata.obsm["spatial"], dtype=np.float64)   # when coordinates are under scanpy's key
lr_df = la.datasets.lrDatabase(species="human")                           # 2951 pairs; pairs with absent genes are dropped with a warning
lr_data = la.tl.prepareLRInteraction(adata, lr_df, use_rep_spatial="X_spatial")      # new AnnData (5695 x 1985 LR pairs), var 'ligand::receptor'
laris_lr, res = la.tl.runLARIS(lr_data, adata, use_rep="X_spatial", use_rep_spatial="X_spatial",
                               groupby="cell_type", sort_by="p_value")             # returns a TUPLE; p-values included
calls = res[res.in_family & (res.p_value_fdr < 0.05)]
res.head(5)[["sender", "receiver", "interaction_name", "interaction_score", "p_value_fdr", "ligand_rank", "receptor_rank"]]
```
**Out:** `laris_lr` (the first table: every pair ranked by the spatial specificity of its map) and
`res`, one row per sender–receiver–pair, tested with the weaker-partner test.
- **The test.** Each partner is ranked by its cell type specificity among genes matched in
  detection, mean and variance; for a tested row of two different genes with a positive score,
  p = (larger rank)².
- **The adjustment.** Benjamini-Hochberg runs within each sender–receiver pair over the rows that
  enter it (`in_family`; `test_status` says why a row does not).
- **Executed on the tonsil:** 389,060 rows; **249 calls at FDR < 0.05** in 35 of the 194
  sender–receiver pairs in contact (11 at 0.01, 811 at 0.10).
- **The head of the calls.** `FCER2::CR2` from naive B cells to follicular dendritic cells, both
  genes first among their 506 matched genes.
- **What a call says.** The pair is more specific to its two cell types than random pairs of
  expression-matched genes. It is neither a statement about each partner alone nor about binding.

```python
la.pl.plotCCCHeatmap(res)                                                            # sender x receiver: calls
la.pl.plotCCCSpatial(lr_data, basis="X_spatial", interaction="FCER2::CR2", color_by="score")   # the per-cell score on the section — what LARIS is for
la.pl.plotCCCNetwork(res, cell_type_of_interest="FDC_LZDZ", interaction_direction="sending", data=adata, groupby="cell_type")
la.pl.plotCCCDotPlot(res, interactions_to_plot=["FCER2::CR2", "C3::CR2"], senders=["B_naive", "MRC"], receivers=["FDC_LZDZ", "FDC_LZDZ"])   # senders/receivers paired element-wise
```

Group by **clusters or coarse types** (LARIS tests every sender–receiver pair).
- **Before using a call:** `la.tl.traceLARIS` (which cells carry its spatial evidence) and
  `la.tl.spatialAssociation` (whether the two genes share territory, without labels).
- **Several samples or conditions:** `la.tl.compareLARISCounts` when raw counts are available;
  otherwise per-sample `res` tables → `la.tl.compareLARIS`.
- **Same calls on a `.cytome`.** The default test reads it into memory.
- **More:** the earlier tests (`prepareLRBackground` + `background=`), version notes and the
  cross-condition family are in `components/laris.md`.

---

## Summary

| | SCALAR | LARIS |
|---|---|---|
| Data | dissociated scRNA/snRNA-seq | spatial transcriptomics |
| Coordinates | none | required (`obsm['X_spatial']`) |
| Unit of the answer | (pair, sender, receiver) | per cell **and** (pair, sender, receiver) |
| What constrains a hit | specificity in both partners | specificity **and** physical proximity |
| Inputs | COSG over all genes (`remove_lowly_expressed=False`) + `piaso.data.load_lr_database` | `laris.datasets.lrDatabase` (same CellChatDB) |
| Null | exact over the k × k products of expression-matched control genes (`n_nearest_neighbors=100`) | each partner ranked among genes matched in detection, mean and variance; p = (larger rank)² (weaker-partner test; nothing to prepare) |
| Function | `piaso.tl.runSCALAR` | `laris.tl.prepareLRInteraction` → `runLARIS` |
| Output can be | ranked, filtered, plotted | all of that, plus mapped onto the tissue (`plotCCCSpatial`) |

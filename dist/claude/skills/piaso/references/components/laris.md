# LARIS — component reference (self-sufficient)

LARIS (**L**igand **A**nd **R**eceptor **I**nteraction in **S**patial transcriptomics) infers
ligand–receptor interactions for **spatial** data (Slide-tags, Visium / Visium HD, Xenium, MERFISH,
Stereo-seq, …). Interaction strength is computed **per cell against its spatial neighbours**, so a
pair only scores where the partners are adjacent. From that it derives spatially specific LR
pairs, **sender → receiver cell-type scores** tested by default with the **weaker-partner test**
(nothing to prepare), diagnostics for reading a call, label-free analyses, and cross-condition
comparison. It keys off a spatial kNN graph and is meaningless without coordinates. Standalone
package (pulls `cosg` and scanpy; PIASO is not required, only its figure style is used if present).
Executed against **laris 0.17.1** on the Slide-tags human tonsil (`adata_tonsil.h5ad`, 5,695 cells ×
25,583 genes, Zenodo 10.5281/zenodo.19981287). Executed tutorials live in the repo:
https://github.com/genecell/LARIS/blob/master/tutorials/README.md.

## Install

```bash
pip install laris            # compiled Rust kernels in the wheel since 0.12.0; NumPy fallback for source builds (LARIS_NO_RUST=1)
pip install 'laris[cytome]'  # streaming from a .cytome (already satisfied if piaso-tools is installed)
```

## Import / entry points

`import laris as la`:
- **`la.tl`, the main path:** `prepareLRInteraction` and `runLARIS`.
- **`la.tl`, reading a call:** `traceLARIS` and `spatialAssociation`.
- **`la.tl`, comparing conditions:** `compareLARISCounts`, `rateAccounting`, `compareLARIS`,
  `buildJointEmbedding` and `combineComparisons`.
- **`la.tl`, the matched-gene test of 0.15–0.16:** `prepareLRBackground`.
- **`la.tl`, rewired-database tools:** `permuteLRPairs`, `computeDecoyFDR` and `decoyReport`. They
  measure what the curated pairing adds on these data; they give no error rate and validate no call
  (LARIS tutorial 07).
- **`la.pp`:** `readCytome` and `readLRCytome`.
- **`la.pl`:** `plotCCCHeatmap`, `plotCCCDotPlot`, `plotCCCDotPlotFacet`, `plotCCCNetwork`,
  `plotCCCNetworkCumulative`, `plotCCCSpatial`, `plotLRDotPlot` (with `prepareDotPlotAdata`) and
  `plotCompareLARIS`.
- **Database:** `la.datasets.lrDatabase`.

Every `data` / `lr_data` argument accepts an AnnData, an open cytome Dataset or a `.cytome` path
(`adata=` and `lr_adata=` are deprecated aliases). `compareLARISMatched` is an alias of
`compareLARIS` with an AnnData input, and `la.tl.readCytome` a deprecated alias of
`la.pp.readCytome`.

## Bundled database

`la.datasets.lrDatabase(species="human" | "mouse", pathway=None, annotation=None)` → **CellChatDB**
(human 2951 / mouse 3105 pairs; columns `interaction_name`, `ligand`, `receptor`, `pathway_name`,
`annotation` ∈ {Secreted Signaling, ECM-Receptor, Cell-Cell Contact, Non-protein Signaling}, …).
The same tables `piaso.data.load_lr_database` fetches for SCALAR — a pair list curated for one
transfers to the other. Any DataFrame with `ligand` / `receptor` columns works. **Rows are gene
pairs**: a receptor made of several genes appears once per gene, so read a subunit's row as that
gene's evidence.

## What it computes

1. **`prepareLRInteraction(data, lr_df, use_rep_spatial="X_spatial", number_nearest_neighbors=20,
   sigma="adaptive", unmatched="drop")`**:
   - It diffuses ligand and receptor expression over the spatial kNN graph (adaptive kernel
     bandwidth, so coordinate units do not matter) and multiplies the diffused pair.
   - **It returns a new AnnData** (cells × LR pairs; `var_names = "ligand::receptor"`; `obsm`
     incl. `X_spatial` carried over) and records a fingerprint of the cells.
   - Pairs whose genes are absent are dropped with a warning (`unmatched="error"` for a custom
     database); duplicate cell names are refused.
   - It requires coordinates in **`obsm["X_spatial"]`** (LARIS's key, not scanpy's `spatial`).
2. **`runLARIS(lr_data, data, use_rep="X_spatial", use_rep_spatial="X_spatial", groupby=...,
   n_top_lr=..., by_celltype=True)`** returns a **tuple** `(laris_lr, res)`; with
   `by_celltype=False`, the first table alone.
   - **The first table** (`laris_lr`: `ligand, receptor, score, n_cells_expressed, Rank`) ranks
     every LR pair by `score`, the spatial specificity of its map (closed form, deterministic).
     Pairs carried by at least 100 cells come first. `score` is descriptive, not a test.
   - **The cell type table** (`res`) has one row per sender–receiver–pair. `interaction_score` =
     COSG specificity of the ligand in the sender and of the receptor in the receiver ×
     co-localization of the pair's map with the neighbourhoods the two cell types share. Pairs of
     cell types with fewer than 3 cells in direct contact score 0 (`min_contact_cells=3`).
   - **The weaker-partner test** (default; `test='auto'`). For each row (ligand L from sender A,
     receptor R on receiver B):
     - Each gene is ranked by its specificity among 2% of the genes detected in at least 3 cells
       (at least 20), matched in detection, mean and variance.
     - For a tested row of two different genes with a positive score, p = (larger rank)²: the
       weaker partner decides. That is an upper bound on the chance that two matched genes
       drawn independently both rank as high; the p-value has a floor of 1/(k+1)².
     - Rows of cell-type pairs in contact, whose matched genes are detected often enough
       (`support` ≥ 0.01), enter a Benjamini-Hochberg adjustment **within each sender–receiver
       pair**. A row with score 0 gets p = 1.
     - The test is deterministic, has no seed and needs no background.
   - **The input is checked before anything is computed.** The LR object and the expression data
     must list the same cells in the same order, with the same labels and coordinates. After a new
     annotation, copy it to both: `lr_data.obs[col] = data.obs[col].to_numpy()`. A sparse matrix
     that stores an entry twice is refused (`adata.X.sum_duplicates()`), and so are non-finite
     values.

`res` columns: `sender, receiver, interaction_score, ligand, receptor, interaction_name,
n_sender_expressing, n_receiver_expressing, sender_fraction, receiver_fraction, n_contact_cells,
same_cell_type, p_value, p_value_fdr, nlog10_p_value_fdr, rank_in_class, ligand_rank,
receptor_rank, support, in_family, test_status, family_size, family_calls, pair_breadth`.
- **`test_status`** says what happened to each row:
  - `tested`;
  - `score_zero`: tested, p = 1;
  - `low_support`: not tested; the p-value is shown without an adjusted one;
  - `no_contact`;
  - `no_reference`.
- **The calls** are `res[res.in_family & (res.p_value_fdr < 0.05)]`.
- **The test's report** is in `res.attrs['laris_test']`, and `res.attrs['laris_null']` names the
  test that ran.

**What a call says:** the pair is more specific to its two cell types than random pairs of
expression-matched genes. It does not say:
- that each partner on its own is specific; `ligand_rank` and `receptor_rank` show the weaker one;
- that the proteins bind; the pairing comes from the database;
- anything tissue-wide; the adjustment is within one sender–receiver pair.

## Executed block (tonsil)

```python
import anndata as ad, laris as la
adata = ad.read_h5ad("adata_tonsil.h5ad")                       # obsm['X_spatial'], obs['cell_type'], log-normalized .X
lr_df = la.datasets.lrDatabase(species="human")                   # 2951 pairs
lr_data = la.tl.prepareLRInteraction(adata, lr_df, use_rep_spatial="X_spatial")   # (5695, 1985): 1985 pairs have both genes measured
laris_lr, res = la.tl.runLARIS(lr_data, adata, use_rep="X_spatial", use_rep_spatial="X_spatial",
                               groupby="cell_type", sort_by="p_value")             # p-values included; ~16 s
calls = res[res.in_family & (res.p_value_fdr < 0.05)]
res.head(5)[["sender", "receiver", "interaction_name", "interaction_score", "p_value_fdr", "ligand_rank", "receptor_rank"]]
```

```text
  sender     receiver interaction_name  interaction_score  p_value_fdr  ligand_rank  receptor_rank
 B_naive     FDC_LZDZ       FCER2::CR2           0.016418     0.000778     0.001972       0.001972
FDC_LZDZ          pDC     EFNB2::EPHB1           0.038166     0.020132     0.001972       0.005917
 B_naive          MRC     FCER2::ITGAV           0.002272     0.007353     0.001972       0.005917
B_memory          MRC    COL4A3::ITGAV           0.002260     0.003478     0.005917       0.005917
  plasma T_double_neg      BMP6::ACVR1           0.002178     0.011484     0.003945       0.005917
```

Executed here:
- **389,060** sender–receiver–pair rows; **249 calls at FDR < 0.05** (11 at 0.01, 811 at 0.10), in
  35 of the 194 sender–receiver pairs in contact.
- 25,282 reference genes; 506 matched genes per gene; smallest p-value 1/507².
- `laris_lr` is the (1985 × 5) first table.
- `FCER2::CR2` from naive B cells to follicular dendritic cells heads the calls, both genes ranking
  first among their matched genes.
- The highest *scores* are a different list: `SEMA3C::PLXNA4` pDC → pDC leads, but it is not tested
  (`low_support`).

Group by **clusters or coarse types**: LARIS tests every sender–receiver combination (223 fine types
≈ 50,000 pairs vs 34 clusters ≈ 1,156).

### The earlier tests

| call | test | tonsil calls at FDR < 0.01 / 0.05 / 0.10 |
|---|---|---|
| default | weaker-partner | 11 / 249 / 811 |
| `bg = la.tl.prepareLRBackground(adata, lr_df, use_rep_spatial="X_spatial")`, then `runLARIS(..., background=bg)` (or `test='matched-gene'`) | the matched-gene test of 0.15–0.16 | 3 / 27 / 138 |
| `test='legacy'` | the sampled test of ≤ 0.14 | 0 / 48 / 817 |

The tests ask different questions, so the counts are not a measure of power. The matched-gene test
adds the columns `null_size`, `null_support`, `edge_limited` and `null_matchability`; its background
took 54 s here and is reusable across `groupby` values. To reproduce v0.16.2, pass
`spatial_weight=3, abundance_weight=1, min_contact_cells=0` together with `background=bg`
(8 / 48 / 131 calls).

### Plots

```python
la.pl.plotCCCHeatmap(res)                                                          # sender x receiver counts of calls; no show= kwarg on la.pl functions — use plt.close()
la.pl.plotCCCDotPlot(res, interactions_to_plot=["FCER2::CR2", "C3::CR2"], senders=["B_naive", "MRC"], receivers=["FDC_LZDZ", "FDC_LZDZ"])   # senders and receivers are paired element-wise (equal length); every combination: plotCCCDotPlotFacet
la.pl.plotCCCNetwork(res, cell_type_of_interest="FDC_LZDZ", interaction_direction="sending", data=adata, groupby="cell_type")
la.pl.plotCCCSpatial(lr_data, basis="X_spatial", interaction="FCER2::CR2", color_by="score")    # the per-cell score ON the section — what LARIS is for
```

Default colours are distinct up to 102 groups from 0.17.1. Before, `plotCCCSpatial(...,
cell_type=groupby, highlight_all_expressing=True)` repeated a colour beyond ten groups and the
network plots beyond twenty. Colours in `uns[f"{groupby}_colors"]` are used when they are set.

### Reading a call (0.17)

- **`traceLARIS(lr_data, data, rows, groupby=)`** sorts the overlap behind a row's spatial factor
  by the cells that supplied the ligand and the receptor.
  - Products from one and the same cell are the same-cell share.
  - For different types A and B, named is L from an A cell with R from a B cell, reverse the
    opposite, and other every remaining pair of distinct cells (both A, both B, or at least one
    of a third type).
  - When A = B, two distinct cells of that type count as named and there is no reverse share.
  - It also reports effective numbers of sender and receiver cells and remarks such as
    `few_senders` and `same_cell_larger`.
  - It describes one part of the calculation and does not split the final score.
  - Over the 249 tonsil calls, the named share has a median of 0.14.
  - Shares are not error rates: never use them as weights, filters or p-values.
- **`spatialAssociation(data, lr_df)`** is a label-free, centred association of each ligand with
  its receptor (no same-cell term, values per depth without the log), with a closed-form noise level
  (`spatial_association_z`).
  - It is not a test between two genes. Read z against random gene pairs of the same tissue. Of 2,000
    random pairs of genes outside the LR database (each gene detected in at least 20 cells), 3.25%
    exceeded 3 in the Slide-tags tonsil; among the 1,018 pairs whose two genes are each detected in at
    least 100 cells, 4.6% did. In a Visium HD section the two shares were 8.9% and 10.1%.
  - Two genes in adjacent compartments that do not overlap score low or negative; the cell type
    test measures a different property, and neither shows that a signal passed.
  - `runLARIS(..., spatial_association=True)` adds the columns to the first table.

### What a rewired database reproduces

```python
set_up = dict(use_rep_spatial="X_spatial")                                         # repeat the target run's settings
run = dict(use_rep="X_spatial", use_rep_spatial="X_spatial", groupby="cell_type")
q, decoy = la.tl.computeDecoyFDR(adata, lr_df, res, prepare_kwargs=set_up, run_kwargs=run)   # the test that made `res`; no background=
la.tl.decoyReport(res, decoy)                                                    # calls of both, and the ratio of their shares
```

- The decoy runs with the target's own test, read from `res.attrs['laris_null']`. A table that lost
  the record (saved as CSV, for example) needs `test='weaker-partner'`, `'matched-gene'` or
  `'legacy'`.
- **`background=` belongs to a matched-gene target only.** It is required there, and with any other
  table it raises an error (from 0.17.1; 0.17.0 ran the matched-gene test for every table).
- On the tonsil the rewired database (seed 0) has 110 calls at FDR < 0.05 beside the 249, and the
  ratio of shares is 0.52. Two genes that mark neighbouring cell types can be called whether or not
  they bind, so choose no threshold from these numbers.

### Without labels

`runLARIS(lr_data, use_rep="X_spatial", by_celltype=False, n_top_lr=lr_data.n_vars)` ranks every
pair without labels or expression data. Modules of LR maps come from Emergene, as in the LARIS
paper's Figure S1: `emergene.tl.identifyGeneModule(lr_log, first_250_pairs, resolution=1.8)` on the
log1p maps, run single-threaded because the step depends on the thread count. Modules are
descriptive; do not rank them by Moran's I, which rewards smooth gradients. LARIS tutorial 11 runs
it on Visium HD and Xenium.

### Cross-condition comparison

- **Raw counts available → `la.tl.compareLARISCounts`** (recommended). It is a quasi-likelihood
  negative-binomial GLM on spatial counts with exact depth normalization, covariates and paired
  subjects. It estimates the total rate `U` and the niche-matched rate `M` on one `log2fc` scale.
  `rateAccounting` splits the difference between `U` and `M` exactly, descriptively.
- **Only scores or `runLARIS` tables → `la.tl.compareLARIS`.** It runs the aggregate estimator on
  per-sample `res` tables with subject-level statistics, or the matched estimator when given an
  AnnData of cell-level LR scores and a joint embedding from `buildJointEmbedding(...,
  method="harmony" | "gdr" | "pca")`.
- **`combineComparisons`** merges the two estimators (Bonferroni by default since 0.16.0;
  `method="cauchy"` gives the 0.15 behaviour).
- **Crossed labels** (cell type × region) come from PIASO's `getCrossCategories`, and
  `section_key=` handles several sections in one object.

### On a `.cytome`

- `prepareLRInteraction("section.cytome", lr_df, output="lr.cytome")` streams.
- `runLARIS(lr_path, "section.cytome", ...)` with the default test **reads the expression cytome
  into memory**, because the test ranks every gene.
  - Through a cytome, its results are bitwise equal to the AnnData path.
  - `cosg_backend='stream'` raises an error with it.
  - `calculate_pvalues=False`, or the matched-gene test, keeps the data on disk (LARIS tutorial
    04).

## Version notes an agent will meet

- **0.10**: defaults `mu 1 → 0.25`, `sigma 100 → 'adaptive'`, neighbourhood sizes `10 → 20`,
  `spatial_weight 1 → 3.0` — scores differ from < 0.10 by design.
- **0.12**: spatial specificity became analytic (deterministic; `n_repeats` ignored); exact
  matched-gene null introduced (`prepareLRBackground`); Rust kernels in the wheel.
- **0.13**: the matched pool covers the whole expression range; p-values for highly expressed genes
  changed.
- **0.15**: the FDR became valid (the tested rows are chosen by the null, not by the observed
  score); call counts fell.
- **0.16**: `compareLARISCounts`; `combineComparisons` defaults to the Bonferroni combination.
- **0.17**:
  - **New score.** The cell type score = specificity × co-localization (`spatial_weight` now 0, new
    `abundance_weight=0`, contact rule `min_contact_cells=3`).
  - **New default test.** The weaker-partner test; `background=` is now optional, and
    `background=None` runs the sampled test with a warning.
  - **Checks.** Cell identity checks between the two objects, and duplicate sparse entries refused.
  - **New functions.** `traceLARIS`, `spatialAssociation`, `rateAccounting`.
  - **Reproducing v0.16.2.** `spatial_weight=3, abundance_weight=1, min_contact_cells=0,
    background=bg`.
- **0.17.1** (scores, tests and call counts as in 0.17.0):
  - `computeDecoyFDR` runs the target's own test, and `background=` raises unless the target is
    matched-gene.
  - `decoyFDR` and `decoyReport` compare only the tested rows (`in_family`) of weaker-partner tables.
  - A pair that a database lists twice is rewired once, so such a database gets another decoy than
    in 0.17.0. The bundled databases have no duplicates.
  - Default plot colours are distinct up to 102 groups.
- **Deprecated aliases still accepted:** `adata=` / `lr_adata=`; `n_permutations` acts only with
  `test='legacy'` and warns otherwise.

## Decision rule — LARIS vs SCALAR

Both answer "which ligand–receptor interactions / cell–cell communications are happening?":
**spatial coordinates present** → LARIS; **dissociated single-cell** → SCALAR (`piaso.tl.runSCALAR`,
`components/piaso.md`). Same CellChatDB either way; SCALAR gives one score per (pair, sender,
receiver), LARIS additionally a score per cell that can be drawn on the tissue. Natural pairing:
SCALAR on the dissociated reference, LARIS on the section. On a targeted panel check how many
pairs have both genes measured before either.

## Citation

LARIS is a **preprint** (bioRxiv, 2025) — a separate publication from the *Nature* (2026) paper.

> M. Dai, T. Török, D. Sun, et al. LARIS enables accurate and efficient ligand and receptor
> interaction analysis in spatial transcriptomics. *bioRxiv* (2025). DOI: 10.1101/2025.11.26.690796

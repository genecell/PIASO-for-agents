# Ecosystem-wide gotchas

A tight reference of traps that span the PIASO ecosystem. Component-specific detail lives in
each `components/*.md`. Every item here either bit a published tutorial or a hub test.

## Install / import

- **Do not pin `matplotlib<3.9`.** piaso-tools ≥ 1.2.0 and cosg ≥ 1.1.2 import on current
  matplotlib (verified on 3.11.2). Only piaso-tools ≤ 1.1.0 had the removed `cm.get_cmap`
  call; if you meet an old environment that fails on `import piaso`, upgrade (`pip install -U
  piaso-tools`) rather than downgrading matplotlib. piaso-tools 1.2.8 and later require
  matplotlib ≥ 3.6.
- **piaso-tools needs Python ≥ 3.10 (from 1.2.8).** PyPI's wheels are for Linux x86_64 on
  CPython 3.10–3.12; elsewhere pip builds from source, which needs Rust and a C compiler.
- **`pip install piaso-tools` is the whole install.** It pulls `cosg` and `cytome` as hard
  dependencies; scanpy is **not** installed and **not** needed (`piaso-tools[scanpy]` is an
  interop extra). `pip install scrublet` and `scanpy[leiden]` are unnecessary: `piaso.pp.scrublet`
  and `piaso.tl.leiden` (PIASO's own Leiden; igraph as `backend="igraph"`) are built in.
- **Conda.** On 2026-12-21 bioconda had the PyPI releases: `bioconda::piaso` 1.2.9 (builds for
  Linux x86_64 and aarch64 and macOS Intel and Apple Silicon — the binary route where PyPI has no
  wheel), `bioconda::cosg` 1.2.1 and `bioconda::cytome` 0.4.0; laris, cytorete and emergene have
  no conda package. Check the conda version before relying on it. R packages come from
  `https://genecell.r-universe.dev` (binaries) or conda-forge `r-cosg`.
- **Minimum versions the hub's blocks assume:** piaso-tools 1.2.8 on Python ≥ 3.10
  (`piaso.tl.kamon`; `ctrl_groupby`, `neighbors(n_threads=)` and `leiden_local(use_rep=)` need
  1.2.9; `getMarkers(as_dict=True)` returns the dict alone from 1.2.5; `predictCellTypeByGDR`
  silently discarded its result on AnnData in 1.2.0–1.2.2), cosg 1.2.1 (required by piaso-tools
  1.2.8 and laris 0.17.0), cytome 0.3.9 (`merge`'s default `batch_key`, `to_anndata(layers=)`;
  `freeze` needs 0.4.0), cytome (R) 0.1.4 (integer counts and PIASO's stores), laris 0.17.0 (cell
  type score and default test).
- **Emergene pins `annoy < 1.17.0`; BBKNN segfaults with newer annoy.** `pip install emergene`
  caps annoy for this reason. PIASO's `stitchSpace` raises `ImportError` before BBKNN runs when
  annoy ≥ 1.17 is installed: pin `annoy==1.16.3`, or pass
  `filter_bbknn_computation="pynndescent"` (honoured from 1.2.8). `stitchSpace` also rejects
  `use_rep` embeddings containing NaN/Inf.

## Deprecated names an agent may meet in old notebooks

| Old (still runs, warns) | Current | Note |
|---|---|---|
| `piaso.tl.runSVDLazy(...)` | `piaso.tl.infog(adata, n_top_genes=)` then `piaso.tl.runSVD(adata, layer="infog")` (or `piaso.tl.infog_svd`) | `runSVDLazy` is a deprecated alias of `infog_svd` |
| `laris.tl.runLARIS(lr_adata, adata=...)` | `laris.tl.runLARIS(lr_data, data, ...)` | `data=` also accepts a cytome Dataset or path |
| `runLARIS(..., n_permutations=, n_repeats=)` | `runLARIS(lr_data, data, groupby=...)` (the weaker-partner test, nothing to prepare); `background=bg` for the matched-gene test of 0.15–0.16 | `n_permutations` acts only with `test='legacy'` and warns otherwise; `n_repeats` is ignored |
| `sc.tl.leiden(adata, key_added="Leiden")` in PIASO tutorials | `piaso.tl.leiden(adata)` → `obs["leiden"]` (lowercase) | old 1.1.0 tutorials used `Leiden`; downstream defaults now assume `leiden` |
| `cosg.run_cosg_cytome_cpu(...)` / `cytome_layer=` | `cosg.cosg(path_or_ds, ...)` or `cosg.run_cosg_cytome(...)` / `layer=` | old names raise `TypeError` with a migration hint |
| `piaso.tl.inferRegulon` / `regulonActivity` / `inferGRN` | `import cytorete; cytorete.inferRegulon(...)` | the `piaso.tl` names are forwarders that raise `ImportError` if cytorete is missing |
| `adata.X = adata.layers["infog"]; cosg.cosg(adata)` | `cosg.cosg(adata, layer="infog")` | every function takes `layer=`; leave `.X` as the author stored it |

## Data / layer contracts

- **INFOG (`piaso.tl.infog`) needs RAW INTEGER counts** (`adata.X` by default, or `layer=`). It
  refuses non-integer input and names the layer to pass (`allow_non_integer=True` overrides).
  Registry datasets may keep counts in a layer — check
  `piaso.data.dataset_info(name)["counts_layer"]` (e.g. `sea_ad_mtg_20k` → `UMIs`,
  `adult_cortex_multiome_rna` → `raw`). Passing the wrong layer to `infog` raises; passing it to
  `score` does **not** — it just resolves worse.
- **`runSVD` defaults to `adata.X`.** Always pass `layer="infog"`, otherwise the SVD runs on raw
  counts and silently ignores the normalization.
- **`piaso.tl.score` defaults to `layer='infog'`** (normalized) and errors if that layer is absent
  — run `infog` first. Single gene set → writes `adata.obs[key_added]` + `adata.uns[key_added]`
  (a DataFrame with 11 score / p-value columns when `compute_pvalues=True`) and returns `None`;
  a dict / DataFrame / list-of-lists → **returns a tuple** `(score_matrix, names, pvals)`.
- **COSG reads normalized values** (`layer="infog"` or log1p in `.X`; non-negative). **COSG
  p-values (`calculate_pvalues=True`) need an integer counts layer** — the saddlepoint null is
  built on raw sums, so pass `layer="counts"` (or wherever the UMIs are) for the p-value run.
  P-values are identical across `mu`; they are **optimistic when `groupby` came from clustering
  the same matrix** (double dipping) — labels from annotation, another modality or a count split
  are the valid cases.
- **`runGDR` defaults changed**: `n_gene=20`, `mu=10.0`, PIASO's own scorer. With `batch_key`,
  pass `infog_layer=<counts layer>` when `.X` is not raw counts (GDR re-runs INFOG per batch;
  pointing it at a scaled `.X` produces NaN and a failed SVD). Output width = number of marker
  groups, not `n_svd_dims`.
- **`getMarkers(..., as_dict=True)` returns the `{cell_type: [genes]}` dict alone** (from
  1.2.5; `as_dict="both"` gives the old `(markers_df, marker_sets)` pair and is deprecated).
  Code that unpacks two names fails — or, with exactly two cell types, quietly gets two cell-type
  names. Cell-type names must match the study's vocabulary exactly (`"319 Astro-TE NN"`, not
  `"Astro-TE"`); use `list_cell_types=True` first.
- **`piaso.tl.kamon(use_rep=)` defaults to `X_gdr`** (KAMON; formerly `predictCellTypeByMarker`,
  the same function). If your pipeline produced only `X_svd`, pass `use_rep="X_svd"`; smoothing
  needs that embedding to exist. Its labels are the **keys** of `marker_gene_set` — cluster IDs
  if that is what you keyed by.
- **Scrublet's unscored cells (from 1.2.8).** A cell `piaso.pp.scrublet` cannot score (a library
  of fewer than 50 cells) gets a NaN score and a missing call, so `adata[~adata.obs["is_doublet"]]`
  and `.astype(bool)` raise: use `.fillna(False).astype(bool)` or
  `filter_cells(mask="~is_doublet")`, which keep those cells.
- **Species-cased QC prefixes.** `calculateCellMetrics(prefix_vars={"mt": "mt-"})` for mouse,
  `"MT-"` for human (`Rps`/`Rpl` vs `RPS`/`RPL`). Matching nothing does not raise — it yields a
  column of zeros that reads like a clean sample.
- **Re-run INFOG → SVD → neighbors → Leiden after removing cells/clusters.** The gene selection
  and SVD were fitted with the removed cells present.

## Results that change on upgrading to 1.2.9

Re-run these when a result made with an older piaso-tools must be compared with a new one; each
has its way back.
- **The neighbour graph, and everything clustered with defaults** (Leiden labels, UMAP,
  `runGDR(groupby=None)`, `leiden_local`, `stitchSpace`): the Rust search is the default from 1.2.9.
  `neighbors(backend="pynndescent", graph_backend="umap-learn")` — or that dict as
  `neighbors_kwargs=` — gives the graphs of 1.2.8, at their `NUMBA_NUM_THREADS`.
- **SVD and UMAP.** `runSVD` stops on the residuals from 1.2.7 (`stop_on="singular_values"` for
  1.2.6's rule) and gives the same bits at any thread count from 1.2.8; `umap` uses the Rust
  layout from 1.2.7 (`backend="umap-learn"` for 1.2.6's).
- **PIASOscore controls** exclude the set's own genes from 1.2.7 (`exclude_set_genes=False` for
  1.2.6's draws), so scores, `kamon` labels and GDR embeddings change.
- **`kamon` or `score` on a cytome with default arguments** score `score_layer` (INFOG) from
  1.2.8; before, raw counts.
- **Batch-aware `runGDR`, `predictCellTypeByGDR`, and `projectGDR`'s novelty test** on a
  reference built with `batch_key` (all 1.2.8).
- **Scrublet calls and the two SCALAR plots** (1.2.8; see above and `components/piaso.md`).
- **`leiden_local` with `dr_method="X_pca"`, `"X_gdr"` or `"X_pca_harmony"`**: up to 1.2.8 every
  group was clustered on the object's own `obsm["X_pca"]`.

## cytome

- **`{modality}_counts` holds raw integers or does not exist** (cytome ≥ 0.3.0). A non-integer
  `adata.X` is stored as `{modality}_data`; `cosg.cosg(path, layer="auto")` reads the recorded
  source layer. Older files written from normalized `.X` had `log1p` applied twice by
  `layer='auto'` before cosg 1.1.3 — re-run those.
- **`layer="auto"` normalizes; a named layer is read as-is.** Comparing a cytome COSG run with an
  in-memory one and seeing different rankings is almost always this — pin `layer=` on both.
- **Embeddings are renamed on conversion**: `obsm['X_umap']` → `RNA_umap`, `obsm['spatial']` →
  `RNA_spatial` (the `X_` / `obsm` tokens are dropped; `to_anndata` restores them). Files written
  before 0.2.6 use `RNA_obsm_X_umap`; both are readable.
- **One writer per file.** Use the Dataset that `from_10x_h5` / `from_anndata` returns; calling
  `cytome.open(path)` on the next line leaves two writers and the next write fails with
  `database is locked`. Call `ds.flush()` after writing columns/embeddings and `ds.close()` when done.
- **Open read-only to leave a file unchanged.** `cytome.open(path, mode="r")` never writes; a plain
  open by cytome 0.4.0 adds its tables to a store written by an older version. A store frozen with
  `cytome.freeze(path, reason=...)` (0.4.0) opens read-only with a `ReadOnlyWarning`, and writes
  raise `cytome.ReadOnlyError` until `cytome.unfreeze(path, reason=...)`.
- **`cytome.merge` records each cell's input in `cells['batch']`** (the default `batch_key` from
  0.3.9). `batch_key="sample_id"` overwrites each cell's own sample.
- **`cosg.cosg(ds)` takes no `key_added`** (there is no `.uns`); it returns a dict whose columns
  are in `groups_order` — re-index any per-cluster table by that order before zipping.
- **Subsetting a cytome is a copy**: `piaso.pp.filter_cells(ds, mask=, inplace=False, output=...)`
  writes a new file; `cell_mask=` on plots/functions selects without writing. Filtering a
  multi-library store with fragments needs cytome ≥ 0.3.9: earlier versions gave each kept cell
  the fragments of every cell sharing its barcode, and dropped `.raw`, recorded categories,
  spatial images and cell sets.
- **`cytome.from_10x_h5` needs `h5py`**, which `pip install cytome` alone does not declare (still
  true in 0.4.0) — install `h5py` (or `cytome[anndata]`) in a cytome-only environment.
- `save_layer=True` on `infog` persists the normalized matrix on the file (costs disk, saves
  recomputation); `save_layer=False` normalizes on the fly.

## LARIS (spatial ligand–receptor)

- **Coordinates key is `X_spatial`** (`use_rep_spatial="X_spatial"`), not scanpy's `spatial` —
  copy or pass the key accordingly.
- **0.17 changed the cell type score and the default test.**
  - The score is specificity × co-localization, and cell types with fewer than 3 cells in direct
    contact score 0.
  - A plain `runLARIS(lr_data, data, groupby=...)` returns p-values from the weaker-partner test;
    nothing has to be prepared.
  - The matched-gene test of 0.15–0.16 needs `bg = prepareLRBackground(...)` and
    `runLARIS(..., background=bg)`.
  - `background=None` runs the old sampled test with a warning.
  - v0.16.2's numbers come back with `spatial_weight=3, abundance_weight=1, min_contact_cells=0,
    background=bg`.
- **The calls are `res[res.in_family & (res.p_value_fdr < 0.05)]`.**
  - `p_value_fdr` is NaN for rows that are not tested (`test_status` says why).
  - The adjustment is within each sender–receiver pair, so a count of calls is a count within
    pairs.
  - A call says the pair is more specific to its two cell types than random pairs of
    expression-matched genes, not that each partner is, and not that the proteins bind.
- **`computeDecoyFDR` takes `background=` only for a matched-gene table.** On a default-test table it
  raises (laris 0.17.1): leave it out, and the decoy runs with the target's own test.
- **The LR object and the expression data must agree.** They need the same cells, order, labels
  and coordinates, and `runLARIS` raises otherwise. After relabelling, copy the column to both
  (`lr_data.obs[col] = data.obs[col].to_numpy()`); a label-shuffle control must shuffle both.
- **A sparse matrix that stores an entry twice is refused**: call `adata.X.sum_duplicates()` first.
- **The default test reads the whole expression matrix.** A cytome is read into memory for it;
  `calculate_pvalues=False` or the matched-gene test stay on disk.
- **`plotCCCDotPlot` pairs `senders` and `receivers` element-wise** (equal length);
  `plotCCCDotPlotFacet` plots every combination.
- **Defaults changed in 0.10**: `mu=0.25`, `sigma='adaptive'`, neighbourhood sizes 20. Results
  differ from < 0.10 by design.
- **Absent LR genes are dropped with a warning** (`unmatched='drop'`); pass `unmatched='error'`
  for a custom database. The `groupby` column must have no missing values.
- **`runLARIS` returns a tuple** `(laris_lr, res)` with `by_celltype=True` (default), and the first
  table alone with `by_celltype=False`.
- **Group by clusters, not by hundreds of fine types**: LARIS tests every sender–receiver pair.

## cytorete

- Needs reference data the package does not ship: `piaso.data.fetch_2bit(genome)` (~800 MB),
  `piaso.data.fetch_genome(genome)` (TSS BED) and `piaso.data.fetch_jaspar()`; `hg38` / `mm10`.
- Only the **RNA regulon chain** ships (`inferRegulon` → `regulonActivity` / `regulonSpecificity`);
  `inferGRN`, `inferTFActivity`, `pp.build_peak_cistrome` raise `ImportError` at call time.
- Per-cell regulon p-values floor at `1/(n_ctrl_set+1)` (−log10 p saturates at 3.0 with the
  default 1,000 control sets) — saturated panels mean "as significant as the test can report".

## PIASOmarkerDB

- **PIASOmarkerDB is a REMOTE REST API — it needs internet.** `piaso.tl.getMarkers` /
  `queryPIASOmarkerDB` / `analyzeMarkers` issue HTTP calls to
  `https://piaso.org/piasomarkerdb/api/v1/`. From 1.2.8 nothing is cached by default
  (`piaso.tl.PIASOmarkerDB(cache_dir=..., cache_ttl=86400)` opts in) and a failed request is
  retried 3 times. Python-only client; R / other agents use the `piaso-mcp` server or the REST
  API directly.
- **Study names.** `AllenWholeMouseBrain2023_isocortex` is the current name of the study older
  notebooks call `AllenWholeMouseBrain_isocortex` (the server answered both on 2026-12-21); list
  the names with `getMarkers(list_studies=True)`.

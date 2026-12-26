# cytome — component reference (Python + R, self-sufficient)

**cytome** is the ecosystem's storage layer: one SQLite-backed **`.cytome` file** per dataset
holding expression matrices (chunked, compressed CSR), cell / gene / peak tables (SQL-queryable),
embeddings, kNN graphs, ATAC fragments (with an R*-tree range index), tissue images with
spatial-coordinate indexing, a JSON metadata store and a provenance log. It is *infrastructure*,
not a method: **every PIASO, COSG, LARIS and cytorete function accepts a `.cytome` path or open
Dataset wherever it accepts an AnnData**, reads it in chunks so peak memory is set by `batch_size`
rather than cell count (validated to 1.5 M cells), and writes results back onto the file. The
**R package** (`cytome`, r-universe) reads, writes and streams the same file into
SingleCellExperiment or Seurat with no Python. Format spec:
https://github.com/genecell/cytome/blob/main/docs/FORMAT_SPEC.md. Tutorials:
https://piaso.org/tutorials/cytome-basics/, `cytome-conversion`, `cytome-in-r`.

## Install

```bash
pip install cytome                 # Python — numpy/scipy/pandas/lz4/zstandard (sqlite3 is stdlib); installed with piaso-tools anyway
pip install 'cytome[anndata]'      # + anndata for from_anndata / to_anndata
```
```r
install.packages("cytome", repos = "https://genecell.r-universe.dev")   # binaries (Windows/macOS); source build needs liblz4, libzstd, zlib
```

Python blocks executed against **cytome 0.4.0**; R blocks checked against the released source of
**cytome (R) 0.1.4**. The R package is MIT; the Python package BSD-3-Clause. No paper yet — cite
the repositories.

**Versions and files.** The file format (1.0.0) is the same from cytome 0.3.6 to 0.4.0, and 0.3.9
reads what 0.4.0 writes. A read-write open by 0.4.0 adds this version's tables to an older store;
`mode="r"` leaves it unchanged. Mixed-dtype merges written by 0.3.8 read correctly from 0.3.9.
In R, stores with integer counts (`from_10x_h5`) and PIASO's stores need cytome (R) 0.1.4 or newer.

## When to use a cytome (decision rule)

- **AnnData**: fits in RAM, one sample, you want scanpy interop.
- **`.cytome`**: more than ~100k cells; several samples in one object; ATAC fragments; a tissue
  image with region-of-interest queries; results that must persist on disk between sessions; or
  an **R collaborator** (Seurat / SCE ↔ Python with no bridge process).
- The analysis code is the same either way — only the object you pass changes.

## Naming contract (the thing to know before anything else)

| AnnData | cytome | note |
|---|---|---|
| `adata.X` (raw integers) / `layers["counts"]` | matrix **`RNA_counts`** | `{modality}_counts` holds **raw integers or does not exist** (≥ 0.3.0) |
| `adata.X` (normalized, non-integer) | matrix `RNA_data` (name recorded in `_anndata_X_layer`) | `cosg.cosg(path, layer="auto")` reads whichever the file records |
| `layers["infog"]` | `RNA_infog` | `piaso.tl.infog(ds, save_layer=True)` writes it |
| `obs` | `ds.cells` (SQL table; `.to_pandas()`, `.query("...")`, `.query_mask("...")`, `ds.cells["col"]`) | metrics, clusters, predictions land here |
| `var` | `ds.genes` (or `ds.peaks`) | |
| `obsm["X_umap"]`, `obsm["spatial"]`, `obsm["X_gdr"]` | embeddings **`RNA_umap`**, **`RNA_spatial`**, `RNA_gdr` | the `X_` / `obsm` tokens are dropped on conversion; `to_anndata` restores them; PIASO writes its own keys as given (`X_umap`, `X_gdr2`) and resolves either form |
| `obsp` graphs | `ds.graphs` | compressed row chunks from Python 0.3.6, read by cytome (R) from 0.1.1 and written by it from 0.1.4; the older `graph_edges` table is read by both, but `to_anndata` does not export it (see below) |
| `uns` | `ds.metadata` (JSON store) | e.g. cytorete's `regulon` entry |
| `uns["spatial"]` images | `ds.spatial_images` | `add_spatial_image`, `crop`, `as_uns` |

Files written before 0.2.6 use `RNA_obsm_X_umap`; both forms are readable
(`list(ds.embeddings.keys())` shows which).

## Python — building a cytome (executed)

```python
import cytome, piaso
# 1. from an AnnData already in memory
ds = cytome.from_anndata(adata, modality="RNA", output="e18.cytome")     # returns the OPEN dataset — keep using it
ds.n_cells, ds.n_genes, ds.list_matrices(), list(ds.embeddings.keys())
# (5858, 32285, ['RNA_counts', 'RNA_infog'], ['RNA_gdr', 'RNA_svd', 'RNA_umap', ...])

# 2. from an .h5ad on disk WITHOUT loading the matrix (the route for data that does not fit)
ds = cytome.from_h5ad("big.h5ad", output="big.cytome", modality="RNA", backed=True,
                      chunk_size=2048, storage_chunk_size=128)   # counts in a layer: counts_layer="counts" (honoured from 0.3.9)

# 3. from Cell Ranger / 10x output — no AnnData in between
ds = cytome.from_10x_h5("filtered_feature_bc_matrix.h5", "sample.cytome", sample_name="S1")   # RNA (+ ATAC for multiome)
# ds = cytome.from_cellranger("outs/", output="sample.cytome"); cytome.from_cellranger_arc("outs/", output=..., import_fragments=True)
# piaso.pp.importCellRanger(path, output=) — PIASO's Rust importer for RNA + ATAC fragments

# 4. several samples -> one file
merged = cytome.merge(["s1.cytome", "s2.cytome"], output="merged.cytome")   # each cell's input in cells['batch']
```

`merge` writes each cell's input to `cells['batch']`, its default `batch_key` from 0.3.9; passing
`batch_key="sample_id"` overwrites each cell's own sample.

**One writer per file.** Use the Dataset the constructor returns; opening the same path a second
time while it is open leaves two writers and the next write fails (`database is locked`). Call
`ds.flush()` after writing columns/embeddings yourself and `ds.close()` when done (`cytome.open(path)`
reopens). `ds.copy()` / `ds.backup()` snapshot safely; `ds.checkpoint()` before `cp`/`rsync`.

**Read-only and frozen.** `cytome.open(path, mode="r")` never changes the file (a downloaded store
keeps its checksum), whereas a plain open adds this version's tables to an older store.
`cytome.freeze(path, reason=...)` (0.4.0; also `ds.freeze(reason)`) records why and takes the
write permission off the file: it then opens read-only with a `cytome.ReadOnlyWarning`, and every
write raises `cytome.ReadOnlyError` until `cytome.unfreeze(path, reason=...)`.

## Python — reading and querying (executed)

```python
ds = cytome.open("e18.cytome")
ds.cells.columns                                   # ['cell_idx', 'barcode', 'sample_id', 'n_counts', 'leiden', 'pred', ...]
sub = ds.cells.query("leiden = '0'")               # SQL WHERE -> DataFrame (608 rows)
mask = ds.cells.query_mask("leiden IN ('0','1')")  # boolean mask for streaming / subsetting
block = ds.RNA.counts[:100, :50]                   # random access -> scipy CSR (reads only the needed chunks)
rows = ds.RNA.counts.rows(np.where(mask)[0])
for start, end, chunk in ds.RNA.counts.iter_rows():  # bounded-memory streaming, one CSR chunk at a time
    ...
umap = ds.embeddings["RNA_umap"]                   # numpy (n_cells, 2)
ds.set_categories("leiden", order=[...], colors={...})   # category order + palette persisted IN the file; every later plot honours it
ds.metadata.keys(); ds.provenance.show()           # JSON store; provenance log (parameters, versions, methods text)
```

Indexing follows numpy's rules from 0.4.0 (negative indices count from the end; boolean masks
select). A read of some rows of a matrix stored by features (PIASO's ATAC peak and tile matrices)
is one pass, in the memory of the result plus one chunk, with a warning; before 0.4.0 it built
the whole matrix.

## Python — analysing a cytome with the ecosystem (executed)

Same calls as on an AnnData; pass `modality="RNA"` on multimodal files.

```python
piaso.pp.calculateCellMetrics(ds, modality="RNA", prefix_vars={"mt": "mt-", "ribo": ["Rps", "Rpl"]})   # -> ds.cells columns
piaso.pp.scrublet(ds, expected_doublet_rate=0.06)
piaso.tl.infog(ds, modality="RNA", n_top_genes=3000, save_layer=True)     # save_layer=True writes RNA_infog (costs disk); False recomputes on the fly
piaso.tl.runSVD(ds, modality="RNA", layer="infog", n_components=50, key_added="X_svd")
piaso.tl.neighbors(ds, use_rep="X_svd"); piaso.tl.leiden(ds, resolution=1.0, key_added="leiden"); piaso.tl.umap(ds, use_rep="X_svd")
res = cosg.cosg(ds, groupby="leiden", modality="RNA", layer="infog", n_genes_user=25)   # RETURNS a dict: names, scores, groups_order
piaso.tl.runGDR(ds, groupby="leiden", layer="infog", modality="RNA", key_added="X_gdr")
piaso.tl.score(ds, gene_list=GABA, key_added="gaba", modality="RNA", layer="infog")    # -> ds.cells['gaba']
piaso.pl.embedding(ds, basis="X_umap", color="leiden"); piaso.pl.dotplot(ds, genes, groupby="leiden", modality="RNA", cytome_layer="infog")
piaso.pp.filter_cells(ds, mask=np.asarray(mask), inplace=False, output="subset.cytome")   # a cytome subset is a COPY; cell_mask= on plots selects without writing
adata_back = ds.to_anndata(modality="RNA")         # obsm keys and layers restored ('X_umap', 'X_gdr', layers['infog'])
adata_x = ds.to_anndata(modality="RNA", layers=["infog"])   # only the layers named (0.3.9); layers=[] reads X alone
```

Filtering a multi-library store with fragments needs 0.3.9 or newer: earlier versions gave each
kept cell the fragments of every cell sharing its barcode, and dropped `.raw`, recorded
categories, spatial images and cell sets. Before 0.3.9, `to_anndata` returned integer or boolean
categoricals as all-NaN, and a full read past 2^31−1 values wrapped its index without an error.

Two things differ from the in-memory path: `cosg.cosg` **returns** its result (no `.uns`), with
columns in `groups_order` — reindex any per-cluster table by that order; and `layer="auto"` in
COSG means "normalize the stored counts as you stream", whereas a named layer is read as-is.
LARIS (`prepareLRInteraction(ds, ...)`, `runLARIS(..., data=ds)`; its default test reads the
expression into memory, `calculate_pvalues=False` stays on disk) and cytorete
(`inferRegulon(ds, ...)`) take the same object. Tissue images and ROI queries:
`workflows/spatial_transcriptomics.md`.

## R — `cytome` (r-universe)

A **reader, writer and streaming interface**, deliberately not an analysis package: build,
merge, subset and filter on the Python side; analyse in Seurat / Bioconductor or hand back to
Python.

```r
library(cytome)
sce <- read_cytome("data.cytome")                      # SingleCellExperiment (default); RNA+ATAC -> ATAC altExp; embeddings -> reducedDims; graphs -> colPairs
so  <- read_cytome("data.cytome", as = "Seurat")       # Seurat (ATAC as a second assay; embeddings -> DimReduc; graphs slot)
x   <- read_cytome("data.cytome", as = "cytome")       # the open handle — look before loading
cytome_matrices(x); cytome_obs(x, "cells"); cytome_var(x, "RNA_counts"); cytome_embeddings(x); cytome_graphs(x)
M   <- read_cytome_matrix(x, "RNA_counts")             # features x cells dgCMatrix
cytome_close(x)

write_cytome(so,  "out.cytome")                        # generic: dispatches on Seurat or SCE; counts + embeddings + graphs by default
write_cytome(sce, "out.cytome", layers = TRUE)         # also carry normalized assays (off by default: recomputable, and floats compress badly)
write_cytome(so,  "out.cytome", graphs = FALSE)
write_cytome(so,  "out.cytome", assay = "RNA")         # when the default assay is SCT, which cannot be the main modality (0.1.4)

# data too large to load
sce <- read_cytome("big.cytome", delayed = TRUE)       # DelayedArray-backed assay, chunk-aligned; scran/scuttle block-process it
x <- read_cytome("big.cytome", as = "cytome")
totals <- unlist(cytome_stream(x, "RNA_counts", function(chunk, i0, i1, k) Matrix::rowSums(chunk)))   # a list, one value per chunk
# a matrix stored by features (PIASO's ATAC peaks and tiles; 0.1.4): cytome_stream(x, name, FUN, along = "features")
cytome_close(x)
```

What travels (measured on the reference file): counts and the other modalities (`RNA` → `genes`,
`ATAC` → `peaks`; `GA` and `tiles` can be written from 0.1.4, while SCT, ADT and ERCC assays are
skipped with a warning), embeddings, **graphs by default**, **normalized layers opt-in**, all cell
annotations; feature annotations beyond id + symbol do **not** travel. ATAC feature ids must look
like `chr1:100-200`. Cross-language conformance is tested in CI in **both** directions on a
Python-written reference file.

**cytome (R) 0.1.4 reads PIASO's stores.** 0.1.3 could not read integer counts (every
`from_10x_h5` or `from_cellranger` store), returned PIASO's ATAC peak and tile matrices (stored by
features) empty without an error, left out int64 embeddings (a Visium `spatial`), and gave
categoricals as character; 0.1.4 reads them all, with categoricals as factors. Writing, 0.1.4
places values by name and leaves out, with a warning, a layer over only some of the genes (a
Seurat `scale.data` over the variable genes) or of the cells; 0.1.3 wrote such a `scale.data`
under the wrong genes, so rewrite files made that way.

**Graphs between Python and R.** Python cytome 0.3.6 stores graphs as compressed row chunks.
**cytome (R) 0.1.1** reads them; **0.1.0** reads only the older per-edge `graph_edges` table, so
on a store whose graphs were written by Python 0.3.6, `cytome_graphs(x)` is empty and
`read_cytome()` returns no graphs, without an error. On 0.1.0, rebuild the neighbour graph in R
after conversion (`Seurat::FindNeighbors`, or `scran::buildSNNGraph` for SingleCellExperiment).
The other way, cytome (R) 0.1.4 writes graphs as Python does, and they reach
`to_anndata().obsp`; graphs written by cytome (R) 0.1.3 or older are in `graph_edges`, which
Python reads with `ds.graphs` but `to_anndata()` does not export.

**Stores written by cytome 0.3.6 or older without `zstandard`.** `zstandard` is a required
dependency from 0.3.7; before, an install without it compressed with zlib but labelled the blobs
`zstd`. Python reads them; cytome (R) before 0.1.2 fails with "zstd frame content size unknown".
Upgrade the R package (0.1.2 decodes by the bytes).

## The Seurat ↔ AnnData bridge (the conversion people actually want)

```r
write_cytome(seurat_obj, "shared.cytome")              # R
```
```python
adata = cytome.open("shared.cytome").to_anndata(modality="RNA")   # Python — or just pass the path to any piaso/cosg call
cytome.from_anndata(adata, output="shared.cytome", force=True)     # back; force=True replaces the existing file
```
```r
so <- read_cytome("shared.cytome", as = "Seurat")      # R
```

No `reticulate`, no HDF5 intermediate; either side can be the one that never opens the other
language. This is also how an R user reaches the Python-only methods (INFOG, GDR, PIASOscore,
SCALAR, LARIS, cytorete, COSG p-values). Re-import an AnnData exported from a subset of the genes
with cytome 0.3.9 or newer; earlier versions re-imported it wrongly.

## CLI

`cytome convert | info | merge | subset | downsample | export-fragments | validate [--quick] |
provenance | copy` — `cytome info file.cytome` is the fastest way to see what a file holds. `info`
and `validate` open the file read-only (0.3.9). From 0.4.0 `validate` fails a store whose
`cell_idx` / `gene_idx` do not run 0..n−1, and `ds.repair()` renumbers them.

## See also

- `workflows/streaming_large_data.md` — the end-to-end pipeline on a file, when to convert, R handoff.
- `workflows/spatial_transcriptomics.md` — `add_spatial_image`, `set_spatial_coords`, `cells_in_region`.
- `components/cosg.md` (dict return, `output_format`), `components/piaso.md` (`data=` contract).
- `gotchas.md` — counts invariant, embedding renames, one writer per file, `layer="auto"`.

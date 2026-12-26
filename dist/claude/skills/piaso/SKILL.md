---
name: piaso
description: PIASO single-cell omics ecosystem (scRNA-seq, spatial; Python + R). Use for: marker gene identification / find markers for clusters; ligand-receptor analysis / cell-cell communication (single-cell or spatial); gene-set / pathway scoring; cell type annotation / label transfer; marker-gene-guided DR (GDR) / reference projection; INFOG normalization / QC / doublets; batch integration across samples; differential expression across conditions; gene regulatory networks / regulons / TF activity; streaming / out-of-core analysis of large data; AnnData / Seurat / SCE <-> .cytome conversion; spatial clustering with tissue-image overlay. Components (each a standalone trigger): PIASO, COSG, COSGR, LARIS, Emergene, SCALAR, PIASOmarkerDB, cytome, cytorete, PIASOscore, INFOG, GDR, KAMON. Fires on .h5ad, AnnData, Seurat, .rds, .cytome, Visium, Visium HD, Xenium, MERFISH, Stereo-seq, spatial, and on any component name even without 'PIASO'. Includes SCALAR-vs-LARIS, AnnData-vs-cytome, COSG-vs-cytorete and Python-vs-R choices.
license: BSD-3-Clause
---

# PIASO ecosystem — overview (tier-1 router)

This file is the routing layer for the PIASO single-cell omics ecosystem. Read it first to
decide **which component answers a request**, then open the matching `components/*.md` (self-
sufficient per-tool reference) or `workflows/*.md` (a multi-step analysis task). If an agent
can read only one file, it should be this one. Executed, human-reviewed tutorials for every
topic below live at **https://piaso.org/tutorials/**; the API reference generated from the
installed package is at **https://piaso.org/api/**.

## What the PIASO ecosystem is

PIASO is a family of **eight installable packages plus one data repository** for single-cell
and spatial omics, from the Gord Fishell Lab (HMS / Broad). Think of it in four layers:

| Layer | Package (import) | Language | What it is |
|---|---|---|---|
| **Analysis** | **PIASO** (`piaso-tools` → `import piaso`) | Python + Rust | The self-contained pipeline: reading 10x data, QC, doublets, **INFOG** normalization, SVD and **GDR** (marker-gene-guided DR), neighbors / Leiden / UMAP, gene-set scoring (**PIASOscore**), cell-type prediction, **SCALAR** single-cell ligand–receptor, the **PIASOmarkerDB** client, plotting, and `piaso.data` (datasets, genomes, motif DBs, CellChatDB). **No scanpy required.** |
| **Storage** | **cytome** (`cytome`) · **cytome (R)** (`library(cytome)`) | Python · R | One SQLite `.cytome` file per dataset: matrices, cell/gene tables (SQL-queryable), embeddings, graphs, ATAC fragments, tissue images, provenance. Every other component reads and writes it, streaming in chunks so memory is set by batch size, not cell count. The R package reads/writes/streams the same file into Seurat or SingleCellExperiment with no Python. |
| **Methods** | **COSG** (`cosg`) · **COSGR** (`library(COSG)`) | Python · R | Marker-gene identification by cosine specificity — fast, specific, with analytic p-values, GPU and batch-aware modes (Python). |
| | **LARIS** (`laris`) | Python | Ligand–receptor interaction in **spatial** transcriptomics: per-cell scores, spatial specificity, sender→receiver cell-type scores tested against expression-matched genes (weaker-partner test), label-free diagnostics, cross-condition comparison. |
| | **Emergene** (`emergene`) | Python | Individual-cell differential transcriptomics **across conditions**. |
| | **cytorete** (`cytorete`) | Python | Cell-type-resolved gene regulatory networks: TF → target **regulons** from RNA (promoter motifs × COSG co-specificity), per-cell activity and specificity. |
| **Data** | **PIASO-data** | — | Tutorial datasets on Zenodo (incl. five `.cytome` atlases) + hg38/mm10 reference files; consumed by `piaso.data`. |

Dependencies run one way: `cytorete → piaso-tools → cosg + cytome`; `laris → cosg` (+ scanpy).
`pip install piaso-tools` therefore already gives you COSG and cytome. COSG is called *inside*
PIASO and LARIS but is **not re-exported** as `piaso.cosg` — you still `import cosg`.

**Three things that are functions, not packages:** **SCALAR** is `piaso.tl.runSCALAR`;
**PIASOscore** is `piaso.tl.score`; marker-based annotation is `piaso.tl.kamon` (KAMON; formerly
`predictCellTypeByMarker`, the same function). Do not look for a `scalar`, `piasoscore` or `kamon`
package.

## Task → component routing table

| The user wants to… | Route to | Where |
|---|---|---|
| Read 10x / Cell Ranger output, QC, doublets, filter | **PIASO** — `piaso.pp.read_10x_h5`, `calculateCellMetrics`, `scrublet`, `filter_cells` | `workflows/end_to_end_scrnaseq.md` |
| Normalize raw UMI counts + select genes | **PIASO** — `piaso.tl.infog` | `components/piaso.md` |
| Embed, cluster, UMAP (no scanpy) | **PIASO** — `piaso.tl.runSVD` / `neighbors` / `leiden` / `umap` | `workflows/end_to_end_scrnaseq.md` |
| Find marker genes for clusters (AnnData / `.cytome`) | **COSG** — `cosg.cosg` | `components/cosg.md` |
| Find marker genes (Seurat / `.rds` / R) | **COSGR** — `cosg()` in R | `components/cosg.md` |
| Marker p-values / markers robust across batches / GPU | **COSG** — `calculate_pvalues=True`, `batch_key=`, `device='gpu'` | `components/cosg.md` |
| Marker-gene-guided DR / integrate batches by identity | **PIASO** — `piaso.tl.runGDR(batch_key=)` | `components/piaso.md` |
| Put new data into a reference's embedding | **PIASO** — `runGDR(save_reference=True)` + `piaso.tl.projectGDR` | `workflows/marker_based_annotation.md` |
| Annotate cell types from marker sets | **PIASO / KAMON** — `piaso.tl.kamon` | `workflows/marker_based_annotation.md` |
| Reference-based label transfer (joint embedding) | **PIASO** — `piaso.tl.predictCellTypeByGDR` (≥1.2.3) | `components/piaso.md` |
| Name a cluster from its gene list / query curated markers | **PIASO + PIASOmarkerDB** — `getMarkers`, `analyzeMarkers` | `workflows/markerdb_annotation.md` |
| Score a gene set / pathway database per cell | **PIASO** — `piaso.tl.score` (PIASOscore) | `components/piaso.md` |
| Ligand–receptor, **dissociated scRNA-seq** | **PIASO / SCALAR** — `piaso.tl.specificity_matrix` + `runSCALAR` | `workflows/ligand_receptor.md` |
| Ligand–receptor, **spatial** | **LARIS** — `prepareLRInteraction` + `runLARIS` | `workflows/ligand_receptor.md` |
| Compare LR interactions across conditions / samples | **LARIS** — `compareLARISCounts` (raw counts), `compareLARIS` (scores) | `components/laris.md` |
| Differential expression **across ≥2 conditions** | **Emergene** — `emergene.tl.runEMERGENE` | `components/emergene.md` |
| Which TFs drive a cell type / regulons / GRN | **cytorete** — `cytorete.inferRegulon` | `workflows/gene_regulatory_networks.md` |
| Data too large for RAM / multi-sample in one file / persist results | **cytome** — `from_h5ad(backed=True)`, `from_10x_h5`, `merge`; then the same PIASO calls | `workflows/streaming_large_data.md` |
| Spatial section (Xenium, Visium HD, MERFISH, Stereo-seq) with tissue image / ROI | **cytome + PIASO** — `add_spatial_image`, `plotEmbedding(image=True)`, `cells_in_region` | `workflows/spatial_transcriptomics.md` |
| Move data between Python and R (AnnData ↔ Seurat / SCE) | **cytome + cytome (R)** — `from_anndata` / `write_cytome` / `read_cytome(as=)` | `components/cytome.md` |
| Full clustering pipeline (load → QC → clusters → markers → annotation → GDR) | end-to-end scRNA-seq | `workflows/end_to_end_scrnaseq.md` |

## Cross-component decision rules — the hub's core value

No single package can state these; they exist because two tools can answer the same request.
Each rule is symmetric — check it in **both directions**.

### 1. Ligand–receptor: SCALAR (single-cell) vs LARIS (spatial)

Key off **spatial coordinates**.
- **Coordinates present** (`adata.obsm['spatial']` / `['X_spatial']`; Visium, Visium HD, Xenium,
  MERFISH, Stereo-seq, Slide-tags) → **LARIS**. Interaction is scored **per cell against its
  spatial neighbours**, so a pair only scores where the partners are adjacent; the sender→receiver
  cell-type summary is computed from that.
- **No coordinates — dissociated scRNA/snRNA-seq** → **SCALAR** (`piaso.tl.runSCALAR`). Every
  ordered cell-type pair is scored as if contact were possible; the score is ligand specificity in
  the sender × receptor specificity in the receiver.
- **Both take the same database**: CellChatDB via `piaso.data.load_lr_database(species)` or
  `laris.datasets.lrDatabase(species)` (human 2951 / mouse 3105 pairs, with a mechanism
  `annotation` column). SCALAR's specificity matrix comes from `piaso.tl.specificity_matrix` (COSG).
- Natural pairing: SCALAR on a dissociated reference to find which interactions exist, LARIS on
  the spatial section to ask where they happen.
- **On a targeted panel, count first**: an LR pair needs *both* genes measured. A 313-gene Xenium
  panel has 11 of 2951 pairs complete; a 5,006-gene panel 1,637; a whole-transcriptome in-situ
  assay 2,831. If coverage is tiny, ligand–receptor analysis is not an option on that panel.

### 2. COSG: Python (`cosg`) vs R (COSGR)

Key off the **object type in session**.
- **AnnData / `.h5ad` / `.cytome` / scanpy** context → Python `cosg.cosg(adata, groupby=...)`. On an
  AnnData it writes `adata.uns[key_added]`; on a `.cytome` path or open Dataset it **returns a
  dict** (`names`, `scores`, `groups_order`, + `pvals` if asked).
- **Seurat object / `.rds` / `library(Seurat)`** context → R `COSG::cosg(object, ...)` (uses the
  active `Idents()`, no `groupby` argument, returns `list(names, scores)`).
- Same method. Since cosg 1.1.0 `remove_lowly_expressed` defaults to `TRUE` in **both**; the one
  default that still differs is `n_genes_user` (50 Python / 100 R). P-values, GPU, `batch_key`
  and cytome streaming are Python-only. Ask when the object type is genuinely ambiguous.

### 3. Emergene: `runEMERGENE` (≥2 conditions) vs `runMarkG` (1 condition)

Key off the **number of experimental conditions**. ≥2 → `emergene.tl.runEMERGENE(condition_key=)`,
best run downstream of a PIASO analysis with `use_rep="X_gdr", layer="infog"`; a single condition →
`emergene.tl.runMarkG`. `runEMERGENE` itself warns and points to `runMarkG` on one condition.

### 4. AnnData vs `.cytome`

Key off **size, sample count and what has to persist**.
- Fits in RAM, one sample, scanpy interop wanted → **AnnData**.
- More than ~100k cells, several samples in one object, ATAC fragments, a tissue image with ROI
  queries, results that should live on disk, or an R collaborator → **`.cytome`**
  (`cytome.from_anndata`, `from_h5ad(backed=True)`, `from_10x_h5`, `merge`).
- **The calls do not change**: every `piaso.pp/tl/pl`, `cosg.cosg`, `laris.tl.*` and `cytorete.*`
  function takes `data=` as an AnnData, an open `CytomeDataset`, or a path, streams in
  `batch_size` chunks, and writes results back onto the file (cells table, embeddings, metadata).
  To read a store without changing it, `cytome.open(path, mode="r")`; a store nothing may write
  is frozen with `cytome.freeze(path, reason=...)` (cytome 0.4.0).

### 5. Annotation: which route

- Marker lists in hand (COSG output, or `piaso.tl.getMarkers(study=..., as_dict=True)` → **the
  dict**) → `piaso.tl.kamon(adata, marker_gene_set=..., score_layer="infog",
  use_rep=<your embedding>)`.
- A labelled reference and you want the query in the reference's coordinates →
  `runGDR(ref, save_reference=True)` + `piaso.tl.projectGDR(query, reference=ref)`, then
  `kamon(use_rep="X_gdr")`. Joint embedding instead → `predictCellTypeByGDR`.
- Only a gene list (a cluster's markers) → `piaso.tl.analyzeMarkers(genes)` names the cell types
  it matches in PIASOmarkerDB (live API; 116 study keys from about 53 atlases, 2026-12-21).

### 6. Markers vs regulons

"Which genes define this type" → **COSG**. "Which transcription factors drive it" → **cytorete**
(`cytorete.inferRegulon`; needs a genome `.2bit`, a TSS BED and a motif DB, all fetched by
`piaso.data`; the RNA-only chain ships today, `inferGRN` / `inferTFActivity` raise `ImportError`).
The `piaso.tl.inferRegulon` / `regulonActivity` names are thin forwarders — new code should
`import cytorete`.

### 7. R users

Markers → **COSGR**. Reading, writing and streaming `.cytome` → **cytome (R)**:
`read_cytome(path, as = "Seurat" | "SingleCellExperiment" | "cytome")`, `write_cytome(obj, path)`
(`assay = "RNA"` when the default assay is SCT; cytome (R) ≥ 0.1.4 to read PIASO's and
`from_10x_h5` stores), `read_cytome(path, delayed = TRUE)` for out-of-core. Everything else —
INFOG, GDR, PIASOscore, SCALAR, LARIS, cytorete — is Python: `write_cytome()` in R, analyse in
Python, `read_cytome()` the results back. PIASOmarkerDB from R: the `piaso-mcp` server's
`query_marker_db`, or the REST API at `https://piaso.org/piasomarkerdb/api/v1/`.

## Every component installs independently

Each package installs and runs on its own — a COSG-only, LARIS-only, cytome-only or
Emergene-only user is **first-class**, and each `components/*.md` assumes nothing else is installed.

```bash
pip install piaso-tools    # PIASO — also installs cosg and cytome (hard deps); NO matplotlib pin needed
pip install cosg           # COSG alone (no scanpy); 'cosg[gpu]' for CuPy
pip install cytome         # the file format alone
pip install laris          # LARIS (pulls cosg + scanpy)
pip install emergene       # Emergene (pins annoy<1.17.0; pulls scanpy + bbknn)
pip install cytorete       # cytorete (pulls piaso-tools, cosg, cytome)
```
```r
install.packages("COSG",   repos = "https://genecell.r-universe.dev")   # COSGR (also conda-forge r-cosg)
install.packages("cytome", repos = "https://genecell.r-universe.dev")   # cytome (R)
```

piaso-tools needs Python 3.10 or newer (from 1.2.8); its pre-compiled wheels are for Linux x86_64
on CPython 3.10–3.12, and elsewhere pip builds it from source (Rust and a C compiler) —
`bioconda::piaso` has builds for Linux (x86_64, aarch64) and macOS (Intel, Apple Silicon).
**Do not pin `matplotlib<3.9`** — that was needed for piaso-tools ≤ 1.1.0 only; 1.2.x imports on
current matplotlib (1.2.8 and later need matplotlib ≥ 3.6). Convention across this hub: the
**short** submodule aliases (`piaso.tl` /
`piaso.pp` / `piaso.pl`; `laris.tl`; `emergene.tl`; `cytorete.tl`), which are runtime-identical to
the long `.tools` / `.preprocessing` / `.plotting` forms. PIASO's Leiden writes `obs['leiden']`
(lowercase) by default; keep that key so downstream defaults (`cospecificity_trans`,
`pl.embedding(color="leiden")`) line up.

## Using scanpy alongside

PIASO is **AnnData-native**, so scanpy interoperates without adapters: `sc.pp.neighbors(adata,
use_rep="X_svd")`, `sc.tl.leiden`, `sc.pl.umap` all work on the same object, and scanpy's
`.obsm` / `.layers` / `.uns` fields are read by PIASO functions (`layer=`, `use_rep=`). scanpy is an
optional extra (`pip install 'piaso-tools[scanpy]'`); nothing in the canonical workflows needs it.
If you mix the two, pin the cluster key explicitly (`key_added="leiden"`) — scanpy's default is
also `leiden`, so the mismatch to watch for is against **old** PIASO tutorials that used `Leiden`.
PIASO is **complementary to scvi-tools, never a competitor**: a user running scVI for probabilistic
integration can still use COSG for markers, PIASOscore for gene sets, SCALAR / LARIS for
communication and cytorete for regulons — none of which scvi-tools provides. Choose per task.

## Related tooling (not part of the ecosystem)

The piaso.org "Agents and project tooling" page lists two independent projects next to this
hub: **stato** (structured expertise management for long computational projects,
https://stato.hiniki.com) and **PlanDrop** (plan-review-execute for Claude Code on remote
machines, https://plandrop.ai). Neither is an analysis package or a dependency.

## Citations (cite the component actually used)

- **PIASO / Emergene** — Wu, S.J., Dai, M. et al. *Pyramidal neurons proportionately alter cortical
  interneuron subtypes.* Nature (2026). DOI 10.1038/s41586-025-09996-8.
- **COSG / COSGR** — Dai M, Pei X, Wang X-J. *Accurate and fast cell marker gene identification with
  COSG.* Briefings in Bioinformatics 23(2):bbab579 (2022). DOI 10.1093/bib/bbab579.
- **LARIS** — M. Dai, T. Török, D. Sun, et al. *LARIS enables accurate and efficient ligand and
  receptor interaction analysis in spatial transcriptomics.* bioRxiv (2025). DOI
  10.1101/2025.11.26.690796 *(preprint — a separate publication from the Nature (2026) paper)*.
- **cytome / cytome (R)** and **cytorete** — no paper yet; cite the repositories
  (https://github.com/genecell/cytome, https://github.com/genecell/cytorete).

All Python packages are BSD-3-Clause; cytome (R) is MIT. PIASO-data tutorial datasets are
redistributed under CC BY 4.0 with attribution to original sources (see `data.md`).

Tested against: piaso-tools 1.2.9 · cosg 1.2.1 · cytome 0.4.0 · laris 0.17.1 · emergene 1.0.2 ·
cytorete 0.1.1 · COSGR 1.0.0 · cytome (R) 0.1.4 (2026-12-22).

## References

Component references (each self-sufficient):
- `references/components/cosg.md`
- `references/components/cytome.md`
- `references/components/cytorete.md`
- `references/components/emergene.md`
- `references/components/laris.md`
- `references/components/piaso.md`

Workflow references (cross-component tasks):
- `references/workflows/end_to_end_scrnaseq.md`
- `references/workflows/gene_regulatory_networks.md`
- `references/workflows/ligand_receptor.md`
- `references/workflows/marker_based_annotation.md`
- `references/workflows/markerdb_annotation.md`
- `references/workflows/spatial_transcriptomics.md`
- `references/workflows/streaming_large_data.md`

Also: `references/gotchas.md` (layer contracts, deprecated names), `references/data.md` (fixtures, registry), `references/tutorials.md` (the piaso.org tutorial index — point the user at the executed tutorial for their platform).

Tested against: piaso-tools 1.2.9 · cosg 1.2.1 · COSGR 1.0.0 · cytome 0.4.0 · cytome (R) 0.1.4 · laris 0.17.1 · emergene 1.0.2 · cytorete 0.1.1 · PIASO-data v0.9.0 (2026-12-22).

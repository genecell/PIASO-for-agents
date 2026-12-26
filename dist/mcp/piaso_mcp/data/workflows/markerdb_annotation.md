# Workflow — cell-type inference from PIASOmarkerDB

Query **PIASOmarkerDB**, a curated marker database (116 study keys from about 53 atlases on 2026-12-21, human + mouse; brain, blood, bone
marrow, breast, thymus, whole-body atlases), over its live REST API: pull marker sets by study /
gene / cell type, or go the other way — from a gene list (a cluster's COSG markers, a DE hit list)
to the cell types it matches. All blocks are executed. Mirrors the executed piaso.org tutorial
*PIASOmarkerDB API client*.

## Install

```bash
pip install piaso-tools
```

**Internet required.** The client issues HTTP calls to `https://piaso.org/piasomarkerdb/api/v1/`
(from piaso-tools 1.2.8 nothing is cached unless you pass `cache_dir=` to
`piaso.tl.PIASOmarkerDB`); nothing is bundled. Python-only — from R or another agent use
the `piaso-mcp` server (`query_marker_db`, `list_studies`) or the REST endpoints
`/markers?gene=|cell_type=|study=|species=|tissue=|limit=`, `/studies`, `/genes` directly.

## Step 1 — What is in there, and one study

```python
import pandas as pd
import piaso
studies = piaso.tl.getMarkers(list_studies=True)                  # list[str], 116 study keys on 2026-12-21 (getMarkers == queryPIASOmarkerDB)
df = piaso.tl.getMarkers(study="AllenWholeMouseBrain2023_isocortex")  # (1300, 7): cell_type, condition, gene, species, specificity_score, study_publication, tissue
marker_sets = piaso.tl.getMarkers(study="AllenWholeMouseBrain2023_isocortex", as_dict=True)   # {cell_type: [genes]} (26 types)
```
`specificity_score` is a COSG score (higher = more exclusive to that type). **`as_dict=True`
returns the dict alone** (piaso-tools >= 1.2.5; before, it returned a `(table, dict)` pair); call
without it for the table. The dict is what `piaso.tl.kamon` (KAMON; formerly
`predictCellTypeByMarker`, the same function) consumes. `AllenWholeMouseBrain2023_isocortex` is the
current name of the study older code calls `AllenWholeMouseBrain_isocortex`.

## Step 2 — Ask the other way round

```python
piaso.tl.getMarkers(gene="Sst")                                    # where is Sst a marker, across studies (interneurons AND gut enteroendocrine cells)
piaso.tl.getMarkers(cell_type="Pvalb Gaba")                        # names must match the study vocabulary exactly
piaso.tl.getMarkers(species="Mouse", limit=5)
piaso.tl.getMarkers(study="AllenWholeMouseBrain2023_isocortex", min_score=5.0)
piaso.tl.getMarkers(study="AllenWholeMouseBrain2023_isocortex", list_cell_types=True)[:6]   # ['001 CLA-EPd-CTX Car3 Glut', '004 L6 IT CTX Glut', ...]
len(piaso.tl.getMarkers(list_genes=True))      # 51469 on 2026-12-21: the whole database (list_genes filters by cell_type, species, tissue, min_score; not by study)
```
Filters: `gene`, `cell_type`, `study`, `species`, `tissue`, `condition`, `min_score`, `max_score`,
`limit`. `"Astro-TE"` returns 0 rows because the stored name is `"319 Astro-TE NN"` — list first.

## Step 3 — From a gene list to a cell type

```python
res = piaso.tl.analyzeMarkers(["Sst", "Pvalb", "Vip", "Lamp5", "Gad1", "Gad2"])
# ranked DataFrame: cell_type, study_publication, species, tissue, condition, matched_gene_count, matched_genes, avg_specificity
# every top hit is an inhibitory neuron type across four studies and two species
```
Ranking is by matched-gene count, then average specificity. Narrow noisy results with
`species=`, `tissue=`, `studies=` (validated against `list_studies`), `exclude_studies=`,
`exclude_cell_types=`.

## Step 4 — Name your clusters

Feed the per-cluster COSG output (dict or the COSG DataFrame); the return becomes a **tuple**
`(results_dict, top_hits)` with `top_hits[cluster]` a cell-type **string** (`"Unassigned"` if nothing
matched):

```python
import cosg
cosg.cosg(adata, groupby="leiden", key_added="cosg", n_genes_user=25, layer="infog")
names = pd.DataFrame(adata.uns["cosg"]["names"])
results, top_hits = piaso.tl.analyzeMarkers({c: list(names[c]) for c in names.columns},
                                            n_top_genes=25, species="Mouse")
adata.obs["celltype_db"] = adata.obs["leiden"].map(top_hits)      # e.g. '0' -> 'UL CPN', '2' -> 'EX_DG'
results["0"].head()                                                # the ranked candidates behind each call
```
This is the fastest sanity check on an unnamed cluster. It **names** clusters; to label
**cells** by score (and smooth over the embedding) use `kamon` with the study's
`marker_sets` (`marker_based_annotation.md`). The two compose: predict cells from a study's sets,
then confirm cluster identities with `analyzeMarkers` on your own COSG markers.

## Offline alternative

`piaso.data.load_dataset("piaso_markerdb_allen_immune")` returns a 115 KB static slice
(Allen Human Immune Health Atlas L2) as a DataFrame — for tests and air-gapped work; it is a
published export, not the API.

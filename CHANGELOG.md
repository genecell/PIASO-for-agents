# Changelog

All notable changes to the PIASO-for-agents hub and the `piaso-mcp` server. The hub and the
server are versioned separately: the hub tag is the content release, `piaso-mcp` is the PyPI
package that bundles a snapshot of it.

## Hub v0.2.3 · piaso-mcp 0.1.2 — 2026-12-22

Content for **laris 0.17.1**, **piaso-tools 1.2.9**, **cytome 0.4.0** and **cytome (R) 0.1.4**, released once LARIS published its tutorials 10 (reading a call) and 11 (without annotations), which the LARIS page refers to (LARIS `master` 423b77a, 2026-12-21). **piaso-mcp 0.1.2** bundles this content; its code is unchanged from 0.1.1, and `piaso_mcp.__version__` now matches the package version (it said 0.0.1).

### laris 0.17.1

The patch of 2026-12-22. Its scores, tests and call counts are those of 0.17.0 (next section): the
tonsil numbers of the LARIS page were run again on 0.17.1 and are the same, and
`spatialAssociation` gives the same table with both releases (10,000 random gene pairs).

- **New block on the LARIS page: what a rewired database reproduces** (`computeDecoyFDR` and
  `decoyReport`, run on the tonsil). The decoy runs with the target's own test. `background=`
  belongs to a matched-gene target only, and raises with any other table; no page of the hub passed
  it. The gotchas say the same.
- **Default colours:** the page now says that they are distinct up to 102 groups from 0.17.1.
- **Pins:** `tests/requirements.txt`, `meta.yaml`, the overview, `README.md` and `mcp/README.md`
  record laris 0.17.1.
- **Tests:** `test_laris_synthetic` also runs the rewired database with both tests, and checks that
  a background with a default-test table raises. The whole suite (`PIASO_HEAVY=1`, 40 tests) passes
  on these pins, and `tests/clean_env/run_laris.py` with laris 0.17.1 alone.

### laris 0.17.0

Content for **laris 0.17.0** (released 2026-12-20), with **cosg 1.2.1**, which laris 0.17.0 requires
(`cosg>=1.2.1`); other pins unchanged. Prepared in the LARIS project and checked there: `build.py` and `build.py --check` pass; `tests/test_laris.py`
(`PIASO_HEAVY=1`, 2 tests) and `tests/test_py_blocks.py -k laris` pass on laris 0.17.0.

- **The default LARIS workflow needs nothing prepared.** `runLARIS(lr_data, data, groupby=...)`
  returns p-values from the **weaker-partner test**: each partner is ranked by its cell type
  specificity among genes matched in detection, mean and variance, and p = (larger rank)².
  Benjamini-Hochberg runs within each sender–receiver pair. The calls are
  `res[res.in_family & (res.p_value_fdr < 0.05)]`.
  - `prepareLRBackground` + `background=` now select the matched-gene test of 0.15–0.16.
  - The pages say what a call means and what it does not.
- **The tonsil numbers are re-executed:** 249 calls at FDR < 0.05 (11 / 811 at 0.01 / 0.10) in 35
  of 194 sender–receiver pairs, `FCER2::CR2` B_naive → FDC_LZDZ first. The matched-gene test gives
  27 and the sampled test 48; v0.16.2 is reproduced with `spatial_weight=3, abundance_weight=1,
  min_contact_cells=0, background=bg` (8 / 48 / 131).
- **New in the LARIS component page:**
  - the new score (specificity × co-localization, contact rule);
  - the cell-identity checks between the two objects;
  - `traceLARIS` and `spatialAssociation` for reading a call;
  - `runLARIS(by_celltype=False)` and Emergene modules of LR maps for work without labels;
  - `compareLARISCounts` / `rateAccounting` ahead of score-level `compareLARIS`;
  - the cytome behaviour of the default test (it reads the expression into memory).
- **Gotchas:** the 0.17 changes, the `in_family` calls, the identity checks, duplicate sparse
  entries, and that `plotCCCDotPlot` pairs senders and receivers element-wise.
- **Pins and checks in this repository:** `tests/requirements.txt` installs cosg 1.2.1 with laris
  (0.17.0 then), and `meta.yaml` and the overview record it. The whole suite (`PIASO_HEAVY=1`,
  40 tests) passes on these pins, and `tests/clean_env/run_laris.py` runs unchanged with laris
  0.17.0 alone (the CI clean-environment job installs the latest laris).
- **Tests:** `test_laris.py` asserts the default test and keeps a matched-gene test.
  `test_py_blocks.py::test_laris_synthetic_with_background` becomes `test_laris_synthetic` and
  covers both tests. The old assertions (top score `FCER2::CR2`, an `annotation` column) no longer
  hold in 0.17.

### piaso-tools 1.2.9

Content for **piaso-tools 1.2.9** (2026-12-01), checked against the installed release; the
documented minimum is now 1.2.8.

- **KAMON.** `piaso.tl.kamon` (KAMON; formerly `predictCellTypeByMarker`, the same function, from
  1.2.8) wherever the hub names marker-based annotation, with the old name once per page. KAMON
  is a trigger name and one of the overview's functions that are not packages. Its newer
  options: `smooth_by="scores"`, ties with `use_score=False`, `ctrl_groupby`, and `score_layer`
  honoured on a cytome.
- **Errors fixed** (already wrong at 1.2.6):
  - `getMarkers(as_dict=True)` returns the dict alone (since 1.2.5); the blocks that still
    unpacked a `(table, dict)` pair would fail.
  - `predictCellTypeByGDR` needs no placeholder `reference_groupby` column on the query.
  - SCALAR's null is exact over the k × k matched products (`n_nearest_neighbors=100`), not a
    permutation null with k = 30; `n_permutations` is ignored.
  - PyPI wheels are for Linux x86_64 only (CPython 3.10–3.12), not macOS or Windows.
  - piaso.md's SCALAR block reads a counts layer it never made; it makes it now.
  - The overview recorded cytome (R) 0.1.0 while `meta.yaml` recorded 0.1.3.
- **Install.** Python ≥ 3.10 and matplotlib ≥ 3.6 from 1.2.8; a source build needs Rust;
  bioconda carries the current piaso (Linux x86_64 and aarch64, macOS), cosg and cytome, so
  "conda lags PyPI" is gone.
- **Upgrading.** A new gotchas section lists the results that change on upgrading to 1.2.9 and
  the way back for each: the Rust neighbour search (1.2.9), SVD (1.2.7–1.2.8), UMAP (1.2.7),
  PIASOscore's controls (1.2.7), `kamon`/`score` on a cytome, batch-aware GDR, Scrublet, the LR
  plots and `leiden_local`'s methods.
- **Also documented:** `specificity_matrix(..., cosg_remove_lowly_expressed=False)` as SCALAR's
  input (equal to the hand-built pivot on the fixture); shared barcodes and the built log1p
  layer in `predictCellTypeByGDR`; Scrublet's unscored cells (`.fillna(False)` in the blocks);
  `leiden_local`'s corrected methods and new options; `neighbors` options and
  `neighbors_kwargs`; `stitchSpace` and annoy; the PIASOmarkerDB cache; `projectGDR` novelty;
  labels with `/` under anndata 0.13; `embedding(sort_order=, vcenter=)`. The PIASOmarkerDB
  study is `AllenWholeMouseBrain2023_isocortex`.

### cytome 0.4.0 and cytome (R) 0.1.4

- **Python:** `merge`'s default `batch_key` (`"batch"`, 0.3.9; the blocks no longer overwrite
  `sample_id`); read-only opens (`mode="r"`) and frozen stores (`freeze` / `unfreeze`,
  `ReadOnlyError`, 0.4.0); `to_anndata(layers=)`; `from_anndata(force=True)`;
  `from_h5ad(counts_layer=)`; numpy-style indexing; `validate` and `ds.repair()`; the CLI's
  `export-fragments` and `validate --quick`; filtering multi-library stores with fragments; spatial
  images in filtered copies and `cells_in_region` edges; `zstandard` required from 0.3.7; `h5py`
  still undeclared.
- **R 0.1.4:** reads PIASO's and `from_10x_h5` stores (0.1.3 could not), writes values by name
  and leaves out partial layers with a warning, writes graphs that reach `to_anndata().obsp`,
  needs `assay = "RNA"` for an SCT default assay; `cytome_stream()` returns a list (the block
  `unlist()`s it and reopens the handle it uses).

### Numbers re-run, pins and checks

- **Re-run on piaso-tools 1.2.9** (the E18 fixture, as the pages write it):
  - unchanged: 22 Leiden clusters and the 22-wide GDR in piaso.md's pipeline, 1.47 M SCALAR rows;
  - SCALAR now calls 423 rows at FDR < 0.05 (the pages said none), most of them endothelium →
    pericytes, led by Pdgfb → Pdgfrb;
  - the KAMON head, the `analyzeMarkers` examples (`'0' -> 'UL CPN'`) and cytome.md's 5,858
    cells and 608-cell cluster 0;
  - end_to_end's mitochondrial cut is now read from the data (median + 3 MAD, 31 % on the fixture,
    whose median is 11 %): the fixed 5 % it replaces kept 1,195 of 5,973 nuclei, and Steps 1–5 now
    give 22 clusters on 5,681 nuclei;
  - PIASOmarkerDB: 116 study keys from about 53 atlases (was "36 studies"; 2026-12-21);
    `getMarkers(list_genes=True)` lists the whole database's genes (51,469; `study=` does not
    filter it), which the page now says;
  - cytorete's SEA-AD numbers (3,411 edges, 15 regulons, median 45 targets) are unchanged.
- **Pins:** `tests/requirements.txt` installs piaso-tools 1.2.9 and cytome 0.4.0; `meta.yaml`
  (`min_version_for_docs` 1.2.8, cytome (R) 0.1.4, tested 2026-12-21), the overview, `README.md`
  and `mcp/README.md` record the same. One trigger phrase is shorter so that KAMON fits the
  1,024-character skill description (1,023).
- **Checks:** `build.py --check` passes; the whole suite (`PIASO_HEAVY=1`, 40 tests, the LARIS
  tonsil and the cytorete SEA-AD run included) passes on these pins; `tests/test_r_blocks.R`
  passes with COSGR 1.0.0 (its cytome (R) round-trip was skipped: no R here had cytome (R)
  installed). No test changed.

## Hub v0.2.2 — 2026-09-29

Content and pins as v0.2.1; **piaso-mcp 0.1.1** is unchanged and bundles v0.2.1.

- The plugin shows as **PIASO** (`displayName`) with the piaso.org icon (`.claude-plugin/icon.svg`).
- The E18 fixture download in `data.md` is Python (`urllib.request.urlretrieve`) instead of `curl`.
- **cytome (R) 0.1.3** is the tested R version. The cytome component notes that R versions before
  0.1.2 fail on stores written by a Python install without `zstandard`.

## Hub v0.2.1 · piaso-mcp 0.1.1 — 2026-09-29

Content checked against the 28 September releases and **tested against** piaso-tools 1.2.6 ·
cytome 0.3.6 · laris 0.14.0 (cosg 1.2.0, emergene 1.0.2, cytorete 0.1.1 unchanged).
**piaso-mcp 0.1.1** bundles this content (0.1.0 bundled hub v0.2.0, with the three stale examples
below).

- **`getMarkers(as_dict=True)` returns the dictionary alone** (from piaso-tools 1.2.5). The
  examples that unpacked a `(table, dict)` pair are corrected; call without `as_dict` for the
  table.
- **SCALAR's specificity matrix is built as in the SCALAR tutorial**: COSG over every gene with
  `remove_lowly_expressed=False`. `piaso.tl.specificity_matrix` keeps COSG's −1 sentinels, which
  `runSCALAR` refuses from piaso-tools 1.2.4, so the old recipe failed. `runSCALAR` also needs
  `groupby=` for its detection floor; the examples pass it.
- **Leiden** is PIASO's own parallel implementation from 1.2.6 (the same labels at any number of
  threads); `backend="igraph"` gives the partitions of 1.2.5.
- **Graphs between Python and R**: cytome (R) 0.1.0 does not read graphs written by Python
  cytome 0.3.6; cytome (R) 0.1.1 does. Noted in the cytome component, with the workaround for
  0.1.0.
- The plugin in `dist/claude` is a plugin folder of its own (manifest, README, license), and the
  marketplace has a description.

## Hub v0.2.0 · piaso-mcp 0.1.0 — 2026-09-05

Content refreshed for the August–September 2026 ecosystem releases and **tested against**
piaso-tools 1.2.3 · cosg 1.2.0 · cytome 0.3.1 · laris 0.13.0 · emergene 1.0.2 · cytorete 0.1.1 ·
COSGR 1.0.0 · cytome (R) 0.1.0. The previous release (July 2026) described piaso-tools 1.1.0,
cosg 1.0.4 and laris 0.9.3.

### Highlights

- **Three new components.** [cytome](https://github.com/genecell/cytome) (the single-file
  `.cytome` store every component streams from), **cytome (R)** (read / write / stream the same
  file into Seurat or SingleCellExperiment, no Python), and
  [cytorete](https://github.com/genecell/cytorete) (cell-type-resolved gene regulatory networks /
  regulons on RNA). The ecosystem is documented as four layers: analysis (PIASO), storage
  (cytome), methods (COSG/COSGR, LARIS, Emergene, cytorete), data (PIASO-data).
- **PIASO is documented as a self-contained, scanpy-free pipeline**: `piaso.pp.read_10x_h5` →
  `calculateCellMetrics` → `scrublet` → `filter_cells` → `infog` → `runSVD` → `neighbors` →
  `leiden` → `umap` → `cosg.cosg` → `runGDR`, plus `piaso.data` (datasets, genomes, motif DBs,
  CellChatDB) and the `piaso.pl` suite. scanpy is an optional interop extra.
- **Every function takes an AnnData or a `.cytome`** (`data=`), streams on the latter and writes
  results back onto the file — one contract, documented once, with a naming-contract table.
- **Seven cross-component decision rules**: SCALAR vs LARIS (rewritten — both now take the same
  CellChatDB), COSG Python vs R (defaults updated), Emergene conditions, **AnnData vs cytome**,
  **annotation route** (marker sets / `projectGDR` / `predictCellTypeByGDR` / PIASOmarkerDB),
  **markers vs regulons** (COSG vs cytorete), and **R users** (COSGR + cytome (R) + a `.cytome`
  handoff for everything else).
- **Three new workflows**: streaming on a `.cytome`, spatial transcriptomics (Xenium / Visium HD /
  MERFISH / Stereo-seq → tissue-image overlay → ROI → LARIS → cytorete), gene regulatory networks.
  End-to-end scRNA-seq rewritten PIASO-native with an artefact-cluster check; ligand–receptor and
  both annotation workflows rewritten.
- **The piaso.org tutorial index (46 executed tutorials)** is generated into every target and
  exposed by the MCP server, so an agent can route the user to the executed tutorial for their
  platform before writing code.
- **The `matplotlib<3.9` pin is gone** from every install line; it applied to piaso-tools ≤ 1.1.0
  only. A test now fails if it reappears.

### Behaviour changes an agent will notice

- COSG: `remove_lowly_expressed` now defaults to `True` in Python as in R; `n_genes_user` still
  differs (50 / 100). `cosg.cosg` is polymorphic — on a `.cytome` it **returns a dict** (no
  `key_added`). Analytic p-values (`calculate_pvalues=True`), `batch_key`, GPU documented.
- LARIS 0.13: `runLARIS(lr_data, data, ...)` (`adata=` deprecated), exact p-values via
  `prepareLRBackground` + `background=`, tuple return, new diagnostics; p-values changed in
  0.12 and 0.13.
- SCALAR: the specificity matrix comes from `piaso.tl.specificity_matrix` and the pair list from
  `piaso.data.load_lr_database` (CellChatDB) — the old "user-supplied, no bundled DB" statement is
  gone. The released `runSCALAR` (1.2.3) is the permutation version.
- GDR defaults `n_gene=20`, `mu=10`; `runGDR(save_reference=True)` + `projectGDR` for frozen
  reference spaces; `predictCellTypeByGDR` requires piaso-tools ≥ 1.2.3.
- `runSVDLazy`, `runLARIS(adata=)` and `n_permutations`-only LARIS are documented as deprecated in
  a translation table (`gotchas.md`); no canonical block uses them.
- New gotchas found by execution: `getMarkers(as_dict=True)` returns a tuple; INFOG and COSG
  p-values want integer counts; cytome's `counts` invariant and embedding renames; one writer per
  `.cytome`; `emergene.tl.runEMERGENE` needs `use_rep_acrossDataset`; `leiden_local` on AnnData
  takes `dr_method="X_svd_full"`; `predictCellTypeByGDR` needs disjoint cells and the reference
  label column on the query; `cytorete.inferRegulon` needs `py2bit` (`cytorete[motif]`);
  `cytome.from_10x_h5` needs `h5py`; `regulonSpecificityScatter(key="X_regulon")`.

### piaso-mcp 0.1.0

- New tools: `list_tutorials(topic, component)`, `version_matrix()`, `check_versions()` (current
  PyPI release vs the tested version), `list_datasets()` / `get_dataset(name)` proxying the live
  PIASO-data registry (24 h cache, bundled fallback).
- `resolve_install` knows cytome / cytorete, the R routes (r-universe, conda-forge) and extras;
  `compare_implementations("cytome")` covers the Python vs R cytome packages; `get_api` links the
  generated API reference at https://piaso.org/api/.
- **Compatible with the MCP Python SDK 1.x and 2.x.** SDK 2.0 (2026-07-28) renamed `FastMCP` →
  `MCPServer`; because `mcp>=1.2.0` now resolves to 2.x, **`piaso-mcp 0.0.2` fails on a fresh
  `uvx piaso-mcp`**. 0.1.0 imports either and pins `mcp<3`. Upgrade: `uvx piaso-mcp` picks it up
  automatically; `pip install -U piaso-mcp` otherwise.

### Build, tests, CI

- `build.py` also emits `dist/llms/piaso.org/llms*.txt` (absolute links, drop-in for piaso.org),
  generates `tutorials.md`, stamps every target with "Tested against …", hard-fails if the Claude
  skill description exceeds 1024 characters (1018 now), and no longer truncates the decision rules
  in the Cursor / Copilot files.
- Tests execute every canonical block on the PIASO-native pipeline (37 tests), the cytome
  streaming path, the genome-free cytorete path, and plotting; opt-in heavy tests run LARIS on the
  Slide-tags tonsil (Zenodo 10.5281/zenodo.19981287) and cytorete `inferRegulon` on the SEA-AD
  cortex cytome. Clean-environment checks for cosg (no scanpy), cytome, laris, emergene. R test
  gains an optional cytome (R) round-trip. CI pins the tested versions, runs a 4-way clean-env
  matrix (fixing the nightly failure since 2026-08-28), installs R packages from r-universe, and
  runs the heavy job nightly.

### Known limitations

- Xenium / Stereo-seq / MERFISH blocks are lifted from the executed piaso.org tutorials and marked
  *(from tutorial)*; only the tonsil-based LARIS steps were re-executed here.
- The blind-router activation set was extended (24 prompts) but not re-judged.
- PIASO-data still ships no spatial dataset; the hub uses LARIS's tonsil object for spatial tests.

## Hub v0.1.0 · piaso-mcp 0.0.2 — 2026-07-15

Initial public release: canonical knowledge pack for PIASO 1.1.0, COSG 1.0.4 / COSGR 1.0.0,
LARIS 0.9.3, Emergene 1.0.2 and PIASO-data; generated Claude skill, Cursor rule, Copilot
instructions, AGENTS.md fan-out, llms.txt; `piaso-mcp` local stdio server proxying the live
PIASOmarkerDB API; listed in the official MCP Registry.

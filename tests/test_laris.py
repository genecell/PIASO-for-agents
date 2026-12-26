"""LARIS on real spatial data — the Slide-tags tonsil (241 MB, Zenodo 10.5281/zenodo.19981287).
Heavy (the tonsil fixture; the matched-gene background ~1 min): runs only with PIASO_HEAVY=1. The API contract on
synthetic coordinates is covered every run in tests/test_py_blocks.py::test_laris_synthetic.

Run:  PIASO_HEAVY=1 pytest tests/test_laris.py -v
"""
from __future__ import annotations
import os, sys, warnings
from pathlib import Path
import pytest

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fixtures  # noqa: E402

pytestmark = pytest.mark.skipif(os.environ.get("PIASO_HEAVY") != "1", reason="set PIASO_HEAVY=1 for the tonsil run")


def test_tonsil_end_to_end():
    import anndata as ad, laris as la
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    adata = ad.read_h5ad(str(fixtures.get("laris_tonsil")))
    assert "X_spatial" in adata.obsm and "cell_type" in adata.obs
    lr_df = la.datasets.lrDatabase(species="human")
    assert len(lr_df) == 2951
    lr_data = la.tl.prepareLRInteraction(adata, lr_df, use_rep_spatial="X_spatial")
    assert lr_data.n_obs == adata.n_obs and lr_data.n_vars > 1500          # 1985 pairs with both genes measured
    laris_lr, res = la.tl.runLARIS(lr_data, adata, use_rep="X_spatial", use_rep_spatial="X_spatial",
                                   groupby="cell_type", sort_by="p_value")   # the weaker-partner test (laris >= 0.17), nothing to prepare
    assert set(laris_lr.columns) >= {"ligand", "receptor", "score"}
    assert res.attrs.get("laris_null") == "weaker-partner"
    assert {"sender", "receiver", "interaction_name", "interaction_score", "p_value", "p_value_fdr",
            "nlog10_p_value_fdr", "ligand_rank", "receptor_rank", "support", "in_family", "test_status",
            "family_size", "family_calls", "pair_breadth"} <= set(res.columns)
    calls = res[res.in_family & (res.p_value_fdr < 0.05)]
    assert 100 < len(calls) < 1000                                          # 249 on 2026-12-22 (laris 0.17.1; the same in 0.17.0)
    top = calls.iloc[0]                                                     # sort_by="p_value": the smallest p first
    assert (top["sender"], top["receiver"], top["interaction_name"]) == ("B_naive", "FDC_LZDZ", "FCER2::CR2")
    la.pl.plotCCCHeatmap(res); plt.close("all")
    la.pl.plotCCCSpatial(lr_data, basis="X_spatial", interaction="FCER2::CR2", color_by="score"); plt.close("all")
    la.pl.plotCCCDotPlot(res, interactions_to_plot=["FCER2::CR2", "C3::CR2"], senders=["B_naive", "MRC"],
                         receivers=["FDC_LZDZ", "FDC_LZDZ"]); plt.close("all")     # senders/receivers paired element-wise
    la.pl.plotCCCNetwork(res, cell_type_of_interest="FDC_LZDZ", interaction_direction="sending",
                         data=adata, groupby="cell_type"); plt.close("all")
    assert len(res) > 100000


def test_tonsil_matched_gene_test():
    """The earlier test stays available: a background selects the matched-gene test of 0.15-0.16."""
    import anndata as ad, laris as la
    adata = ad.read_h5ad(str(fixtures.get("laris_tonsil")))
    lr_df = la.datasets.lrDatabase(species="human")
    lr_data = la.tl.prepareLRInteraction(adata, lr_df, use_rep_spatial="X_spatial")
    bg = la.tl.prepareLRBackground(adata, lr_df, use_rep_spatial="X_spatial")
    _, res = la.tl.runLARIS(lr_data, adata, use_rep="X_spatial", use_rep_spatial="X_spatial",
                            groupby="cell_type", background=bg)
    assert res.attrs.get("laris_null") == "matched-gene"
    assert {"null_matchability", "null_support", "null_size", "edge_limited"} <= set(res.columns)
    assert 5 < int((res.p_value_fdr < 0.05).sum()) < 200                    # 27 on 2026-12-22 (laris 0.17.1; the same in 0.17.0)

"""Tests for tsarina.selection and tsarina.mscuration convenience modules."""

from __future__ import annotations

import importlib
import sys

import pandas as pd
import pytest

from tsarina.selection import greedy_select_genes, region_weighted_selection


def test_greedy_select_genes_empty_and_nonpositive():
    empty = pd.DataFrame(columns=["gene", "peptide"])
    out = greedy_select_genes(empty, n_genes=5)
    assert out.empty
    assert list(out.columns) == ["gene", "step", "new_peptides", "cumulative_peptides"]

    df = pd.DataFrame([{"gene": "PRAME", "peptide": "SLLQHLIGL"}])
    assert greedy_select_genes(df, n_genes=0).empty


def test_greedy_select_genes_maximizes_new_peptides_and_breaks_ties():
    df = pd.DataFrame(
        [
            # GENE_A covers P0, P1, P2, P3 (4 unique peptides) -> step 1
            {
                "gene": "GENE_A",
                "peptide": "P0",
                "ms_hit_count": 1,
                "source_tpm": 5.0,
                "mean_mtec_tpm": 2.0,
            },
            {
                "gene": "GENE_A",
                "peptide": "P1",
                "ms_hit_count": 1,
                "source_tpm": 5.0,
                "mean_mtec_tpm": 2.0,
            },
            {
                "gene": "GENE_A",
                "peptide": "P2",
                "ms_hit_count": 1,
                "source_tpm": 5.0,
                "mean_mtec_tpm": 2.0,
            },
            {
                "gene": "GENE_A",
                "peptide": "P3",
                "ms_hit_count": 1,
                "source_tpm": 5.0,
                "mean_mtec_tpm": 2.0,
            },
            # GENE_B overlaps P1, P2 and adds only P4 (1 new after A)
            {
                "gene": "GENE_B",
                "peptide": "P1",
                "ms_hit_count": 50,
                "source_tpm": 100.0,
                "mean_mtec_tpm": 0.0,
            },
            {
                "gene": "GENE_B",
                "peptide": "P2",
                "ms_hit_count": 50,
                "source_tpm": 100.0,
                "mean_mtec_tpm": 0.0,
            },
            {
                "gene": "GENE_B",
                "peptide": "P4",
                "ms_hit_count": 1,
                "source_tpm": 10.0,
                "mean_mtec_tpm": 0.5,
            },
            # GENE_C adds P5, P6 (2 new after A) -> step 2
            {
                "gene": "GENE_C",
                "peptide": "P5",
                "ms_hit_count": 2,
                "source_tpm": 8.0,
                "mean_mtec_tpm": 1.0,
            },
            {
                "gene": "GENE_C",
                "peptide": "P6",
                "ms_hit_count": 2,
                "source_tpm": 8.0,
                "mean_mtec_tpm": 1.0,
            },
            # GENE_D ties GENE_B on 1 new peptide (P7), loses on ms_hit_count
            {
                "gene": "GENE_D",
                "peptide": "P7",
                "ms_hit_count": 0,
                "source_tpm": 10.0,
                "mean_mtec_tpm": 0.5,
            },
        ]
    )

    res = greedy_select_genes(df, n_genes=4)
    assert list(res["gene"]) == ["GENE_A", "GENE_C", "GENE_B", "GENE_D"]
    assert list(res["step"]) == [1, 2, 3, 4]
    assert list(res["new_peptides"]) == [4, 2, 1, 1]
    assert list(res["cumulative_peptides"]) == [4, 6, 7, 8]

    # When ms/expression/mtec columns are disabled, priority_genes breaks exact ties.
    tied = pd.DataFrame(
        [
            {"gene": "ALPHA", "peptide": "X1"},
            {"gene": "BETA", "peptide": "X2"},
            {"gene": "GAMMA", "peptide": "X3"},
        ]
    )
    res_prio = greedy_select_genes(
        tied,
        n_genes=3,
        ms_col=None,
        expression_col=None,
        mtec_col=None,
        priority_genes=["GAMMA", "BETA"],
    )
    assert list(res_prio["gene"]) == ["GAMMA", "BETA", "ALPHA"]


def test_region_weighted_selection_partitions_by_region_and_global():
    df = pd.DataFrame(
        [
            {"gene": "G1", "peptide": "P1", "allele": "HLA-A*02:01"},
            {"gene": "G1", "peptide": "P2", "allele": "HLA-A*02:01"},
            {"gene": "G2", "peptide": "P3", "allele": "HLA-A*24:02"},
            {"gene": "G2", "peptide": "P4", "allele": "HLA-A*24:02"},
            {"gene": "G2", "peptide": "P5", "allele": "HLA-A*24:02"},
        ]
    )
    region_weights = {
        "Europe": {"HLA-A*02:01": 0.4},
        "EastAsia": {"HLA-A*24:02": 0.5},
        "Unrepresented": {"HLA-B*57:01": 0.1},
    }
    res = region_weighted_selection(df, region_weights, n_genes=2)
    assert set(res.keys()) == {"Europe", "EastAsia", "global_mixture"}
    assert list(res["Europe"]["gene"]) == ["G1"]
    assert list(res["EastAsia"]["gene"]) == ["G2"]
    assert list(res["global_mixture"]["gene"]) == ["G2", "G1"]


def test_mscuration_lazy_pmid_overrides_and_reexports():
    sys.modules.pop("tsarina.mscuration", None)
    mod = importlib.import_module("tsarina.mscuration")

    # Importing mscuration must not eagerly load PMID_OVERRIDES into module globals.
    assert "PMID_OVERRIDES" not in mod.__dict__
    assert "PMID_OVERRIDES" in dir(mod)
    assert set(mod.__all__) == {
        "PMID_OVERRIDES",
        "aggregate_peptide_evidence",
        "aggregate_per_pmhc",
        "classify_ms_row",
        "is_cancer_specific",
        "load_pmid_overrides",
        "load_tissue_categories",
    }

    overrides = mod.PMID_OVERRIDES
    assert isinstance(overrides, dict)
    assert "PMID_OVERRIDES" in mod.__dict__
    assert callable(mod.classify_ms_row)
    assert callable(mod.is_cancer_specific)
    assert callable(mod.aggregate_peptide_evidence)
    assert callable(mod.aggregate_per_pmhc)
    assert isinstance(mod.load_tissue_categories(), dict)

    with pytest.raises(AttributeError):
        _ = mod.NON_EXISTENT_EXPORT

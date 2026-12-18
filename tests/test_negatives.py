"""Tests for tsarina.negatives healthy-tissue MS negative peptide extraction."""

from __future__ import annotations

import pandas as pd
import pytest

from tsarina.negatives import healthy_tissue_peptide_details, healthy_tissue_peptides


def _sample_profiled_df() -> pd.DataFrame:
    return pd.DataFrame(
        [
            # Ex vivo class I somatic healthy tissue (2 observations across 2 tissues/alleles)
            {
                "peptide": "SOMATIC01",
                "mhc_class": "I",
                "src_ex_vivo": True,
                "src_healthy_tissue": True,
                "src_healthy_thymus": False,
                "src_healthy_reproductive": False,
                "source_tissue": "Heart",
                "mhc_restriction": "HLA-A*02:01",
            },
            {
                "peptide": "SOMATIC01",
                "mhc_class": "I",
                "src_ex_vivo": True,
                "src_healthy_tissue": True,
                "src_healthy_thymus": False,
                "src_healthy_reproductive": False,
                "source_tissue": "Liver",
                "mhc_restriction": "HLA-B*07:02",
            },
            # Non-ex-vivo class I somatic (cell line / cultured) + missing metadata values
            {
                "peptide": "SOMATIC_CULT",
                "mhc_class": "I",
                "src_ex_vivo": False,
                "src_healthy_tissue": True,
                "src_healthy_thymus": False,
                "src_healthy_reproductive": False,
                "source_tissue": pd.NA,
                "mhc_restriction": float("nan"),
            },
            # Ex vivo class I thymus
            {
                "peptide": "THYMUS01",
                "mhc_class": "I",
                "src_ex_vivo": True,
                "src_healthy_tissue": False,
                "src_healthy_thymus": True,
                "src_healthy_reproductive": False,
                "source_tissue": "Thymus",
                "mhc_restriction": "HLA-A*02:01",
            },
            # Ex vivo class I reproductive
            {
                "peptide": "REPRO01",
                "mhc_class": "I",
                "src_ex_vivo": True,
                "src_healthy_tissue": False,
                "src_healthy_thymus": False,
                "src_healthy_reproductive": True,
                "source_tissue": "Testis",
                "mhc_restriction": "HLA-A*01:01",
            },
            # Ex vivo class II somatic
            {
                "peptide": "CLASS2_SOM",
                "mhc_class": "II",
                "src_ex_vivo": True,
                "src_healthy_tissue": True,
                "src_healthy_thymus": False,
                "src_healthy_reproductive": False,
                "source_tissue": "Spleen",
                "mhc_restriction": "HLA-DRB1*01:01",
            },
            # Cancer-only (not healthy)
            {
                "peptide": "CANCERONLY",
                "mhc_class": "I",
                "src_ex_vivo": True,
                "src_healthy_tissue": False,
                "src_healthy_thymus": False,
                "src_healthy_reproductive": False,
                "source_tissue": "Melanoma",
                "mhc_restriction": "HLA-A*02:01",
            },
        ]
    )


def test_healthy_tissue_peptides_no_data():
    result = healthy_tissue_peptides(iedb_path=None, cedar_path=None)
    assert isinstance(result, set)
    assert len(result) == 0


def test_healthy_tissue_peptides_nonexistent_path():
    result = healthy_tissue_peptides(iedb_path="/nonexistent/path.csv")
    assert isinstance(result, set)
    assert len(result) == 0


def test_healthy_tissue_details_no_data():
    df = healthy_tissue_peptide_details(iedb_path=None)
    assert len(df) == 0
    assert "peptide" in df.columns
    assert "in_somatic" in df.columns
    assert "in_thymus" in df.columns


def test_invalid_tissue_type():
    with pytest.raises(ValueError, match="tissue_type"):
        healthy_tissue_peptides(tissue_type="invalid")


def test_healthy_tissue_peptides_filters_tissue_class_and_ex_vivo(monkeypatch):
    monkeypatch.setattr("tsarina.iedb.profile_dataset", lambda **kwargs: _sample_profiled_df())

    assert healthy_tissue_peptides(tissue_type="somatic") == {"SOMATIC01"}
    assert healthy_tissue_peptides(tissue_type="somatic", ex_vivo_only=False) == {
        "SOMATIC01",
        "SOMATIC_CULT",
    }
    assert healthy_tissue_peptides(tissue_type="somatic", mhc_class=None) == {
        "SOMATIC01",
        "CLASS2_SOM",
    }
    assert healthy_tissue_peptides(tissue_type="thymus") == {"THYMUS01"}
    assert healthy_tissue_peptides(tissue_type="reproductive") == {"REPRO01"}
    assert healthy_tissue_peptides(tissue_type="all_healthy") == {
        "SOMATIC01",
        "THYMUS01",
        "REPRO01",
    }


def test_healthy_tissue_peptide_details_aggregates_and_handles_missing_values(monkeypatch):
    monkeypatch.setattr("tsarina.iedb.profile_dataset", lambda **kwargs: _sample_profiled_df())

    df = healthy_tissue_peptide_details(mhc_class="I")
    assert df.iloc[0]["peptide"] == "SOMATIC01"
    assert set(df["peptide"]) == {"SOMATIC01", "SOMATIC_CULT", "THYMUS01", "REPRO01"}
    assert "CANCERONLY" not in set(df["peptide"])
    assert "CLASS2_SOM" not in set(df["peptide"])

    by_pep = df.set_index("peptide")
    assert by_pep.loc["SOMATIC01", "tissue_types"] == "Heart;Liver"
    assert by_pep.loc["SOMATIC01", "alleles"] == "HLA-A*02:01;HLA-B*07:02"
    assert int(by_pep.loc["SOMATIC01", "allele_count"]) == 2
    assert int(by_pep.loc["SOMATIC01", "hit_count"]) == 2
    assert bool(by_pep.loc["SOMATIC01", "in_somatic"]) is True
    assert bool(by_pep.loc["SOMATIC01", "in_thymus"]) is False
    assert bool(by_pep.loc["SOMATIC01", "in_reproductive"]) is False

    # Missing pd.NA / NaN tissue and allele fields collapse cleanly to empty strings.
    assert by_pep.loc["SOMATIC_CULT", "tissue_types"] == ""
    assert by_pep.loc["SOMATIC_CULT", "alleles"] == ""
    assert int(by_pep.loc["SOMATIC_CULT", "allele_count"]) == 0
    assert bool(by_pep.loc["THYMUS01", "in_thymus"]) is True
    assert bool(by_pep.loc["REPRO01", "in_reproductive"]) is True

    # mhc_class=None retains Class II healthy observations as well.
    df_all = healthy_tissue_peptide_details(mhc_class=None)
    assert "CLASS2_SOM" in set(df_all["peptide"])


def test_healthy_tissue_peptide_details_returns_empty_schema_when_only_cancer(monkeypatch):
    cancer_only = _sample_profiled_df().query("peptide == 'CANCERONLY'").copy()
    monkeypatch.setattr("tsarina.iedb.profile_dataset", lambda **kwargs: cancer_only)

    df = healthy_tissue_peptide_details(mhc_class="I")
    assert df.empty
    assert list(df.columns) == [
        "peptide",
        "tissue_types",
        "alleles",
        "allele_count",
        "hit_count",
        "in_somatic",
        "in_thymus",
        "in_reproductive",
    ]

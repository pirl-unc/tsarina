# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Unit tests for ``tsarina.spanning.spanning_pmhc_set``.

The library function pulls peptides through ``cta_exclusive_peptides``,
loads public MS evidence, scores them via ``score_presentation``, and
pivots the best result per (CTA, allele) cell. Tests stub each upstream
call so they run without Ensembl / hitlist data / mhcflurry installed.
"""

from __future__ import annotations

import io

import pandas as pd
import pytest

from tsarina.spanning import _DEFAULT_RANK_COLUMN, _resolve_ctas, panel_summary, spanning_pmhc_set


def _stub_peptides() -> pd.DataFrame:
    """Three CTAs, two peptides each at length 9."""
    return pd.DataFrame(
        {
            "peptide": [
                "MAGEAPEP1",
                "MAGEAPEP2",
                "PRAMEPEP1",
                "PRAMEPEP2",
                "NYESPEPT1",
                "NYESPEPT2",
                "NYESPEPT1",
            ],
            "length": [9, 9, 9, 9, 9, 9, 9],
            "gene_name": [
                "MAGEA4",
                "MAGEA4",
                "PRAME",
                "PRAME",
                "CTAG1A",
                "CTAG1B",
                "CTAG1B",
            ],
            "gene_id": ["E1", "E1", "E2", "E2", "E3A", "E3B", "E3B"],
        }
    )


def _stub_scores(peptides, alleles, **kwargs) -> pd.DataFrame:
    """Score every (peptide, allele) pair with deterministic percentiles
    derived from the peptide and allele strings — lets tests assert which
    peptide should win each cell."""
    rows = []
    for pep in peptides:
        for allele in alleles:
            # Lowest percentile = most-presented; PEP1 always beats PEP2
            # for the same gene; A*02:01 beats A*24:02 for all peptides.
            base = 0.1 if pep.endswith("1") else 1.5
            allele_bump = 0.0 if allele == "HLA-A*02:01" else 0.5
            rows.append(
                {
                    "peptide": pep,
                    "allele": allele,
                    "presentation_percentile": base + allele_bump,
                    "presentation_score": 0.95 - (base + allele_bump) / 10,
                    "affinity_nm": 50.0 + (base + allele_bump) * 100,
                    "affinity_percentile": (base + allele_bump) / 2,
                }
            )
    return pd.DataFrame(rows)


def _stub_ms_hits(peptides, **kwargs) -> pd.DataFrame:
    """Default test evidence: every peptide has unrestricted MS support."""
    return pd.DataFrame(
        {
            "peptide": list(peptides),
            "mhc_restriction": ["HLA class I"] * len(peptides),
            "mhc_allele_provenance": ["unmatched"] * len(peptides),
            "mhc_allele_set": [""] * len(peptides),
            "is_monoallelic": [False] * len(peptides),
            "src_cancer": [True] * len(peptides),
            "src_healthy_tissue": [False] * len(peptides),
            "src_healthy_reproductive": [False] * len(peptides),
            "src_healthy_thymus": [False] * len(peptides),
            "src_ebv_lcl": [False] * len(peptides),
            "pmid": ["1"] * len(peptides),
            "cell_line_name": [""] * len(peptides),
            "cell_name": [""] * len(peptides),
            "source_tissue": [""] * len(peptides),
        }
    )


def _stub_gene_ms_evidence(**kwargs) -> pd.DataFrame:
    """Gene-level healthy-MS rows used by automatic CTA safety selection."""
    return pd.DataFrame(
        {
            "peptide": ["MAGEA1UNIQ", "MAGEFAMSHARED", "NONVITAL"],
            "gene_names": ["MAGEA1", "MAGEA4;MAGEA8;MAGEA1", "PRAME"],
            "source_tissue": ["Central nervous system (CNS)", "Heart", "Blood"],
            "src_healthy_tissue": [True, True, True],
            "is_binding_assay": [False, False, False],
        }
    )


@pytest.fixture(autouse=True)
def _stub_pipeline(monkeypatch):
    """Wire stubs for every upstream call spanning_pmhc_set makes."""
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: _stub_peptides(),
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_peptides",
        lambda **kw: _stub_peptides(),
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.scoring.score_presentation",
        _stub_scores,
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits",
        _stub_ms_hits,
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.indexing.load_ms_evidence",
        _stub_gene_ms_evidence,
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {
            "MAGEA4",
            "PRAME",
            "CTAG1A",
            "CTAG1B",
            "MAGEA1",
            "MAGEB2",
            "VITALRNA",
        },
        raising=True,
    )
    # Stub the CTA dataframe so cta_count / rank_by paths work.
    cta_csv = pd.DataFrame(
        {
            "Symbol": [
                "MAGEA1",
                "MAGEB2",
                "MAGEA4",
                "PRAME",
                "VITALRNA",
                "CTAG1A",
                "CTAG1B",
                "BAGE",
            ],
            "Ensembl_Gene_ID": ["E0", "E0B", "E1", "E2", "E5", "E3A", "E3B", "E4"],
            "filtered": ["true"] * 8,
            "never_expressed": [
                "false",
                "false",
                "false",
                "false",
                "false",
                "false",
                "false",
                "true",
            ],
            "restriction_confidence": [
                "HIGH",
                "HIGH",
                "HIGH",
                "LOW",
                "HIGH",
                "HIGH",
                "MODERATE",
                "LOW",
            ],
            "restriction": ["TESTIS"] * 8,
            "ms_cancer_peptide_count": [60, 55, 50, 30, 20, 10, 10, 0],
            "ms_cta_exclusive_cancer_peptide_count": [60, 55, 50, 30, 20, 10, 10, 0],
            "rna_brain_max_ntpm": [0, 0, 0, 0.2, 1.5, 0.1, 0.7, 0],
            "rna_heart_max_ntpm": [0, 0, 0, 0.3, 0, 0, 0, 0],
            "rna_lung_max_ntpm": [0, 0, 0, 0.2, 0, 0, 0, 0],
            "rna_liver_max_ntpm": [0, 0, 0, 0.1, 0, 0, 0, 0],
            "rna_pancreas_max_ntpm": [0, 0, 0, 0.1, 0, 0, 0, 0],
            "ms_healthy_somatic_tissues": ["heart", "", "heart", "blood", "", "", "", ""],
        }
    )
    cancer_features = pd.DataFrame(
        {
            "gene_id": ["E0", "E0B", "E1", "E2", "E5", "E3A", "E3B", "E4"],
            "symbol": [
                "MAGEA1",
                "MAGEB2",
                "MAGEA4",
                "PRAME",
                "VITALRNA",
                "CTAG1A",
                "CTAG1B",
                "BAGE",
            ],
            "tumor_prevalence_panel_score": [100, 90, 80, 70, 60, 50, 50, 40],
            "cancer_rna_prevalent_cancer_type_count": [20, 19, 18, 17, 16, 15, 15, 14],
            "cancer_rna_sample_prevalence": [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.4, 0.3],
        }
    )
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: cta_csv, raising=True)
    monkeypatch.setattr(
        "tsarina.cancer_expression.cta_cancer_expression_features",
        lambda **kw: cancer_features,
        raising=True,
    )


# ── CTA selection ──────────────────────────────────────────────────────


def test_top_n_ranking_by_default_column():
    """MAGEA1 has the highest raw count but is dropped by the vital-tissue gate.
    PRAME is LOW-confidence but retained by the default clinical allowlist."""
    df = spanning_pmhc_set(
        cta_count=2,
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )
    assert list(df["cta"]) == ["MAGEA4", "PRAME"]


def test_panel_vital_screen_uses_hitlist_anatomy_and_unique_healthy_matches():
    from tsarina.spanning import _live_vital_healthy_ms_labels

    peptides = pd.DataFrame(
        {
            "peptide": ["A", "B", "C", "D", "E", "E", "F"],
            "gene_name": ["CNS", "HEART", "RENAL", "TUMOR", "SHARED1", "SHARED2", "BLOOD"],
        }
    )
    hits = pd.DataFrame(
        {
            "peptide": list("ABCDEF"),
            "source_tissue": ["spinal cord", pd.NA, "renal cortex", "lung", "liver", "blood"],
            "cell_name": ["", "myocardium", "", "", "", "brain"],
            "src_healthy_tissue": [True, True, True, False, True, True],
        }
    )
    assert _live_vital_healthy_ms_labels(peptides, hits) == {"CNS", "HEART"}


def test_selection_allowlist_is_pinned_into_automatic_top_n():
    ctas, _ = _resolve_ctas(
        ctas=None,
        cta_count=3,
        cta_rank_by="ms_cancer_peptide_count",
        min_restriction_confidence=("HIGH", "MODERATE"),
        restriction_levels=None,
        selection_allowlist=["PRAME", "CTAG1A/CTAG1B", "MAGEA4"],
    )
    assert ctas == ["MAGEA4", "PRAME", "CTAG1A/CTAG1B"]


def test_removed_packaged_ms_rank_column_raises(monkeypatch):
    cta_csv = pd.DataFrame(
        {
            "Symbol": ["BROADONLY", "EXCLUSIVE"],
            "Ensembl_Gene_ID": ["E7", "E8"],
            "filtered": ["true", "true"],
            "never_expressed": ["false", "false"],
            "restriction": ["TESTIS", "TESTIS"],
        }
    )
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: cta_csv, raising=True)
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"BROADONLY", "EXCLUSIVE"},
        raising=True,
    )

    with pytest.raises(ValueError, match="runtime-derived public-MS column"):
        _resolve_ctas(
            ctas=None,
            cta_count=2,
            cta_rank_by="ms_cta_exclusive_cancer_peptide_count",
            min_restriction_confidence=None,
            restriction_levels=None,
            selection_allowlist=[],
            exclude_vital_tissue_expression=False,
            exclude_non_magea4_mage_family=False,
        )


@pytest.mark.parametrize("missing_column", [True, False])
def test_panel_reports_alphabetical_fallback_when_prevalence_unavailable(
    monkeypatch, missing_column
):
    from tsarina.cli_spanning import format_panel_summary
    from tsarina.loader import cta_dataframe

    frame = cta_dataframe().copy()
    if not missing_column:
        frame[_DEFAULT_RANK_COLUMN] = float("nan")
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: frame)

    def unavailable(**kwargs):
        raise FileNotFoundError("HPA data unavailable")

    monkeypatch.setattr("tsarina.cancer_expression.cta_cancer_expression_features", unavailable)
    with pytest.warns(UserWarning, match="tumor_prevalence_panel_score.*alphabetical"):
        result = spanning_pmhc_set(
            cta_count=2, alleles=["HLA-A*02:01"], selection_allowlist=[], include_empty_ctas=True
        )
    # CTAG1A precedes MAGEA1 before the NY-ESO-1 display alias is applied.
    assert list(result.cta) == ["NY-ESO-1", "MAGEA1"]
    assert result.attrs["panel_summary"]["cta_rank_by"] == "Symbol"
    assert result.attrs["panel_summary"]["requested_cta_rank_by"] == _DEFAULT_RANK_COLUMN
    assert "Tumor RNA prevalence rank" not in format_panel_summary(result)


def test_default_rank_column_prefers_tumor_prevalence(monkeypatch):
    cta_csv = pd.DataFrame(
        {
            "Symbol": ["MSHIGH", "TUMORHIGH"],
            "Ensembl_Gene_ID": ["E7", "E8"],
            "filtered": ["true", "true"],
            "never_expressed": ["false", "false"],
            "restriction_confidence": ["HIGH", "HIGH"],
            "restriction": ["TESTIS", "TESTIS"],
            "ms_cta_exclusive_cancer_peptide_count": [100, 1],
            "ms_healthy_somatic_tissues": ["", ""],
        }
    )
    cancer_features = pd.DataFrame(
        {
            "gene_id": ["E7", "E8"],
            "symbol": ["MSHIGH", "TUMORHIGH"],
            "tumor_prevalence_panel_score": [1.0, 5.0],
        }
    )
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: cta_csv, raising=True)
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"MSHIGH", "TUMORHIGH"},
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.cancer_expression.cta_cancer_expression_features",
        lambda **kw: cancer_features,
        raising=True,
    )

    ctas, _ = _resolve_ctas(
        ctas=None,
        cta_count=2,
        cta_rank_by=_DEFAULT_RANK_COLUMN,
        min_restriction_confidence=("HIGH", "MODERATE"),
        restriction_levels=None,
        selection_allowlist=[],
        exclude_vital_tissue_expression=False,
        exclude_non_magea4_mage_family=False,
    )

    assert ctas == ["TUMORHIGH", "MSHIGH"]


def test_live_ms_gate_drops_zero_ms_candidate_after_prevalence_rank(monkeypatch):
    cta_csv = pd.DataFrame(
        {
            "Symbol": ["MSLOW", "ZEROMSHIGH"],
            "Ensembl_Gene_ID": ["E7", "E8"],
            "filtered": ["true", "true"],
            "never_expressed": ["false", "false"],
            "restriction": ["TESTIS", "TESTIS"],
        }
    )
    cancer_features = pd.DataFrame(
        {
            "gene_id": ["E7", "E8"],
            "symbol": ["MSLOW", "ZEROMSHIGH"],
            "tumor_prevalence_panel_score": [1.0, 10.0],
        }
    )
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: cta_csv, raising=True)
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"MSLOW", "ZEROMSHIGH"},
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.cancer_expression.cta_cancer_expression_features",
        lambda **kw: cancer_features,
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: pd.DataFrame(
            {
                "peptide": ["MSLOWPEP", "ZEROPEP"],
                "length": [9, 9],
                "gene_name": ["MSLOW", "ZEROMSHIGH"],
                "gene_id": ["E7", "E8"],
            }
        ),
        raising=True,
    )

    def _live_hits(peptides, **kwargs):
        return pd.DataFrame(
            {
                "peptide": ["MSLOWPEP"],
                "mhc_restriction": ["HLA class I"],
                "mhc_allele_provenance": ["unmatched"],
                "mhc_allele_set": [""],
                "is_monoallelic": [False],
                "src_cancer": [True],
                "src_healthy_tissue": [False],
                "src_healthy_reproductive": [False],
                "src_healthy_thymus": [False],
                "pmid": ["1"],
            }
        )

    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", _live_hits, raising=True)

    df = spanning_pmhc_set(
        cta_count=1,
        alleles=["HLA-A*02:01"],
        cta_rank_by=_DEFAULT_RANK_COLUMN,
        selection_allowlist=[],
        exclude_vital_tissue_expression=False,
        exclude_non_magea4_mage_family=False,
        max_percentile=10.0,
    )

    assert list(df["cta"]) == ["MSLOW"]
    assert df.attrs["input_cta_order"] == ["ZEROMSHIGH", "MSLOW"]
    assert df.attrs["empty_ctas"] == ["ZEROMSHIGH"]


def test_panel_requires_live_hitlist_ms_evidence(monkeypatch):
    def _missing_hitlist(peptides, **kwargs):
        raise FileNotFoundError("missing observations.parquet")

    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", _missing_hitlist, raising=True)

    with pytest.raises(RuntimeError, match="hitlist observations index"):
        spanning_pmhc_set(
            cta_count=1,
            alleles=["HLA-A*02:01"],
            max_percentile=10.0,
        )


def test_automatic_selection_hides_empty_ctas_by_default():
    df = spanning_pmhc_set(
        exclude_non_magea4_mage_family=True,
        cta_count=4,
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )
    assert list(df["cta"]) == ["MAGEA4", "PRAME", "NY-ESO-1"]
    assert df.attrs["input_cta_order"] == [
        "MAGEA4",
        "PRAME",
        "NY-ESO-1",
        "VITALRNA",
    ]
    assert df.attrs["empty_ctas"] == ["VITALRNA"]
    assert df.attrs["panel_summary"]["empty_cta_count"] == 1


def test_automatic_selection_backfills_empty_ctas_by_default(monkeypatch):
    all_peptides = pd.concat(
        [
            _stub_peptides(),
            pd.DataFrame(
                {
                    "peptide": ["BACKFILLPEP1"],
                    "length": [9],
                    "gene_name": ["BACKFILL"],
                    "gene_id": ["E6"],
                }
            ),
        ],
        ignore_index=True,
    )
    cta_csv = pd.DataFrame(
        {
            "Symbol": ["MAGEA4", "PRAME", "CTAG1A", "CTAG1B", "VITALRNA", "BACKFILL"],
            "Ensembl_Gene_ID": ["E1", "E2", "E3A", "E3B", "E5", "E6"],
            "filtered": ["true"] * 6,
            "never_expressed": ["false"] * 6,
            "restriction_confidence": ["HIGH"] * 6,
            "restriction": ["TESTIS"] * 6,
            "ms_cancer_peptide_count": [50, 30, 10, 10, 20, 15],
            "ms_cta_exclusive_cancer_peptide_count": [50, 30, 10, 10, 20, 15],
            "rna_brain_max_ntpm": [0, 0, 0, 0, 1.5, 0],
            "rna_heart_max_ntpm": [0] * 6,
            "rna_lung_max_ntpm": [0] * 6,
            "rna_liver_max_ntpm": [0] * 6,
            "rna_pancreas_max_ntpm": [0] * 6,
            "ms_healthy_somatic_tissues": [""] * 6,
        }
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: all_peptides,
        raising=True,
    )
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: cta_csv, raising=True)
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"MAGEA4", "PRAME", "CTAG1A", "CTAG1B", "VITALRNA", "BACKFILL"},
        raising=True,
    )

    df = spanning_pmhc_set(
        cta_count=4,
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )

    assert list(df["cta"]) == ["MAGEA4", "PRAME", "NY-ESO-1", "BACKFILL"]
    assert df.attrs["input_cta_order"] == [
        "MAGEA4",
        "PRAME",
        "NY-ESO-1",
        "VITALRNA",
        "BACKFILL",
    ]
    assert df.attrs["empty_ctas"] == ["VITALRNA"]


def test_include_empty_ctas_preserves_automatic_failures():
    df = spanning_pmhc_set(
        exclude_non_magea4_mage_family=True,
        cta_count=4,
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        include_empty_ctas=True,
    )
    assert list(df["cta"]) == ["MAGEA4", "PRAME", "NY-ESO-1", "VITALRNA"]


def test_explicit_ctas_overrides_ranking():
    """When --ctas is supplied, --cta-count is ignored and the order is
    preserved after alias/group normalization."""
    df = spanning_pmhc_set(
        ctas=["CTAG1B", "PRAME"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )
    assert list(df["cta"]) == ["NY-ESO-1", "PRAME"]


def test_explicit_ctas_accepts_clinical_aliases():
    df = spanning_pmhc_set(
        ctas=["MAGE-A4", "NY-ESO-1"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=1,
    )
    assert list(df["cta"]) == ["MAGEA4", "NY-ESO-1"]
    assert df.set_index("cta").loc["NY-ESO-1", "HLA-A*02:01"] == "NYESPEPT1"


def test_explicit_ctas_bypass_mage_family_gate():
    df = spanning_pmhc_set(
        ctas=["MAGEA1"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )
    assert list(df["cta"]) == ["MAGEA1"]


def test_ctag1_group_expands_ctag1a_and_ctag1b_for_peptide_resolution(monkeypatch):
    calls: list[list[str]] = []

    def _exclusive(**kw):
        calls.append(kw["gene_names"])
        return _stub_peptides()

    monkeypatch.setattr("tsarina.peptides.cta_exclusive_peptides", _exclusive, raising=True)

    df = spanning_pmhc_set(
        ctas=["NY-ESO-1"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )

    assert calls == [["CTAG1A", "CTAG1B"]]
    assert list(df["cta"]) == ["NY-ESO-1"]


def test_min_restriction_confidence_filters_low():
    """LOW-confidence CTAs drop out unless allowlisted."""
    df = spanning_pmhc_set(
        cta_count=10,
        min_restriction_confidence=("HIGH", "MODERATE"),
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )
    assert "BAGE" not in df["cta"].tolist()
    assert "PRAME" in df["cta"].tolist()


def test_min_restriction_confidence_none_admits_low():
    """Disabling confidence does not bypass oncoref membership or safety gates."""
    df = spanning_pmhc_set(
        exclude_non_magea4_mage_family=True,
        cta_count=10,
        min_restriction_confidence=None,
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        include_empty_ctas=True,
    )
    assert "BAGE" not in df["cta"].tolist()
    assert "MAGEA1" not in df["cta"].tolist()
    assert "MAGEB2" not in df["cta"].tolist()
    assert set(df["cta"]) == {"MAGEA4", "PRAME", "VITALRNA", "NY-ESO-1"}


def test_restriction_levels_filter():
    """restriction_levels=('TESTIS',) keeps the grouped CTAG1 target."""
    df = spanning_pmhc_set(
        cta_count=10,
        restriction_levels=("TESTIS",),
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
    )
    assert "NY-ESO-1" in df["cta"].tolist()


def test_vital_tissue_gate_can_be_disabled():
    ctas, _ = _resolve_ctas(
        ctas=None,
        cta_count=1,
        cta_rank_by="ms_cancer_peptide_count",
        min_restriction_confidence=("HIGH", "MODERATE"),
        restriction_levels=None,
        selection_allowlist=[],
        exclude_vital_tissue_expression=False,
        exclude_non_magea4_mage_family=False,
    )
    assert ctas == ["MAGEA1"]


def test_explicit_mage_family_gate_allows_only_magea4():
    ctas, _ = _resolve_ctas(
        ctas=None,
        exclude_non_magea4_mage_family=True,
        cta_count=10,
        cta_rank_by="ms_cancer_peptide_count",
        min_restriction_confidence=None,
        restriction_levels=None,
        selection_allowlist=[],
        exclude_vital_tissue_expression=False,
    )
    assert "MAGEA4" in ctas
    assert "MAGEA1" not in ctas
    assert "MAGEB2" not in ctas


def test_mage_family_gate_allows_selection_allowlist():
    ctas, _ = _resolve_ctas(
        ctas=None,
        exclude_non_magea4_mage_family=True,
        cta_count=10,
        cta_rank_by="ms_cancer_peptide_count",
        min_restriction_confidence=None,
        restriction_levels=None,
        selection_allowlist=["MAGEB2"],
        exclude_vital_tissue_expression=False,
    )
    assert "MAGEB2" in ctas
    assert "MAGEA1" not in ctas


def test_default_vital_rna_gate_allows_sub_2_ntpm():
    ctas, _ = _resolve_ctas(
        ctas=None,
        cta_count=10,
        cta_rank_by="ms_cancer_peptide_count",
        min_restriction_confidence=("HIGH", "MODERATE"),
        restriction_levels=None,
        selection_allowlist=[],
    )
    assert "VITALRNA" in ctas


def test_current_default_keeps_mage_members_before_downstream_ms_screening():
    ctas, _ = _resolve_ctas(
        ctas=None,
        cta_count=10,
        cta_rank_by="ms_cancer_peptide_count",
        restriction_levels=None,
        selection_allowlist=[],
    )
    assert "MAGEA4" in ctas
    assert "MAGEA1" in ctas
    assert "MAGEB2" in ctas
    assert "PRAME" in ctas  # Legacy LOW confidence does not change current admission.


def test_current_default_does_not_reapply_hpa_rna_cutoff(monkeypatch):
    from tsarina.loader import cta_dataframe

    frame = cta_dataframe().copy()
    frame.loc[frame.Symbol.eq("VITALRNA"), "rna_brain_max_ntpm"] = 100.0
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: frame)
    ctas, _ = _resolve_ctas(
        ctas=None, cta_count=10, selection_allowlist=[], cta_rank_by="ms_cancer_peptide_count"
    )
    assert "VITALRNA" in ctas


def test_vital_rna_gate_threshold_is_parameterizable():
    ctas, _ = _resolve_ctas(
        ctas=None,
        cta_count=10,
        cta_rank_by="ms_cancer_peptide_count",
        min_restriction_confidence=("HIGH", "MODERATE"),
        restriction_levels=None,
        selection_allowlist=[],
        vital_tissue_max_ntpm=1.0,
    )
    assert "VITALRNA" not in ctas


def test_panel_summary_coverage_outranks_peptide_count():
    selected = pd.DataFrame(
        {
            "cta": ["MANY", "MANY", "MANY", "BROAD"],
            "allele": [
                "HLA-A*02:01",
                "HLA-A*02:01",
                "HLA-A*02:01",
                "HLA-A*24:02",
            ],
            "peptide": ["MANYPEP1", "MANYPEP2", "MANYPEP3", "BROADPEP"],
            "evidence_tier": [
                "unrestricted_ms",
                "unrestricted_ms",
                "unrestricted_ms",
                "unrestricted_ms",
            ],
        }
    )
    summary = panel_summary(
        selected=selected,
        cta_list=["MANY", "BROAD"],
        allele_list=["HLA-A*02:01", "HLA-A*24:02"],
        allele_frequencies={"HLA-A*02:01": 0.1, "HLA-A*24:02": 0.4},
    )
    assert [row["cta"] for row in summary["cta_coverage"]] == ["BROAD", "MANY"]
    by_cta = {row["cta"]: row for row in summary["cta_coverage"]}
    assert by_cta["BROAD"]["selected_peptide_count"] == 1
    assert by_cta["MANY"]["selected_peptide_count"] == 3
    assert (
        by_cta["BROAD"]["estimated_population_coverage"]
        > by_cta["MANY"]["estimated_population_coverage"]
    )


def test_panel_summary_attaches_tcga_prevalence_when_features_provided():
    selected = pd.DataFrame(
        {
            "cta": ["PRAME", "MERGED"],
            "allele": ["HLA-A*02:01", "HLA-A*02:01"],
            "peptide": ["P1", "P2"],
            "evidence_tier": ["unrestricted_ms", "unrestricted_ms"],
            "cta_members": ["PRAME", "ALPHA/BETA"],
        }
    )
    tcga_features = pd.DataFrame(
        {
            "gene_id": ["E1", "E2", "E3"],
            "symbol": ["PRAME", "ALPHA", "BETA"],
            "tcga_sample_count": [6918, 6918, 6918],
            "tcga_cancer_type_count": [21, 21, 21],
            "tcga_max_ptpm": [538.0, 100.0, 200.0],
            "tcga_expressed_samples_tpm_ge_1": [3036, 100, 500],
            "tcga_expressed_samples_tpm_ge_5": [2190, 20, 200],
            "tcga_pan_prevalence_tpm_ge_1": [0.44, 0.01, 0.07],
            "tcga_pan_prevalence_tpm_ge_5": [0.32, 0.003, 0.03],
            "tcga_top_cancer_type_tpm_ge_1": [
                "Skin Cuteneous Melanoma",
                "Stomach Adenocarcinoma",
                "Lung Adenocarcinoma",
            ],
            "tcga_top_cancer_type_prevalence_tpm_ge_1": [0.98, 0.10, 0.25],
        }
    )
    summary = panel_summary(
        selected=selected,
        cta_list=["PRAME", "MERGED"],
        allele_list=["HLA-A*02:01"],
        allele_frequencies={"HLA-A*02:01": 0.25},
        tcga_features=tcga_features,
    )
    by_cta = {row["cta"]: row for row in summary["cta_coverage"]}
    assert by_cta["PRAME"]["tcga_pan_prevalence_tpm_ge_1"] == pytest.approx(0.44)
    assert by_cta["PRAME"]["tcga_top_cancer_type"] == "Skin Cuteneous Melanoma"
    # Merged label keeps the BETA member's top cancer type (BETA has higher
    # pan-cancer prevalence at TPM>=1 than ALPHA).
    assert by_cta["MERGED"]["tcga_pan_prevalence_tpm_ge_1"] == pytest.approx(0.07)
    assert by_cta["MERGED"]["tcga_top_cancer_type"] == "Lung Adenocarcinoma"


def test_panel_summary_omits_tcga_values_without_features():
    selected = pd.DataFrame(
        {
            "cta": ["PRAME"],
            "allele": ["HLA-A*02:01"],
            "peptide": ["P1"],
            "evidence_tier": ["unrestricted_ms"],
        }
    )
    summary = panel_summary(
        selected=selected,
        cta_list=["PRAME"],
        allele_list=["HLA-A*02:01"],
        allele_frequencies={"HLA-A*02:01": 0.25},
    )
    row = summary["cta_coverage"][0]
    assert row["tcga_pan_prevalence_tpm_ge_1"] == 0.0
    assert row["tcga_pan_prevalence_tpm_ge_5"] == 0.0
    assert row["tcga_top_cancer_type"] == ""


def test_panel_summary_counts_ms_tiers_per_cta():
    selected = pd.DataFrame(
        {
            "cta": ["MAGEA4", "MAGEA4", "MAGEA4", "PRAME"],
            "allele": ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*07:02", "HLA-A*02:01"],
            "peptide": ["PEP1", "PEP2", "PEP3", "PEP4"],
            "evidence_tier": [
                "monoallelic_ms",
                "sample_allele_ms",
                "unrestricted_ms",
                "sample_allele_ms",
            ],
        }
    )
    summary = panel_summary(
        selected=selected,
        cta_list=["MAGEA4", "PRAME"],
        allele_list=["HLA-A*02:01", "HLA-A*24:02", "HLA-B*07:02"],
        allele_frequencies={"HLA-A*02:01": 0.2, "HLA-A*24:02": 0.1, "HLA-B*07:02": 0.1},
    )
    by_cta = {row["cta"]: row for row in summary["cta_coverage"]}

    assert by_cta["MAGEA4"]["monoallelic_ms_pmhc_count"] == 1
    assert by_cta["MAGEA4"]["sample_allele_ms_pmhc_count"] == 1
    assert by_cta["MAGEA4"]["unrestricted_ms_pmhc_count"] == 1
    assert by_cta["MAGEA4"]["estimated_population_coverage"] == pytest.approx(0.6031)
    assert by_cta["PRAME"]["monoallelic_ms_pmhc_count"] == 0
    assert by_cta["PRAME"]["sample_allele_ms_pmhc_count"] == 1


# ── Allele resolution ──────────────────────────────────────────────────


def test_panel_default_resolves_via_get_panel():
    """Default 54-allele panel should produce 55 columns including 'cta'."""
    df = spanning_pmhc_set(
        cta_count=2,
        max_percentile=10.0,
    )
    assert df.shape[1] == 55  # 1 cta + 54 alleles
    assert "HLA-C*14:03" in df.columns


def test_explicit_alleles_override_panel():
    df = spanning_pmhc_set(
        cta_count=2,
        alleles=["HLA-A*02:01", "HLA-A*24:02"],
        max_percentile=10.0,
    )
    assert list(df.columns) == ["cta", "HLA-A*02:01", "HLA-A*24:02"]


def test_no_alleles_no_panel_raises():
    with pytest.raises(ValueError, match="alleles or panel"):
        spanning_pmhc_set(panel=None, alleles=None)


# ── Best-per-cell selection ────────────────────────────────────────────


def test_lowest_percentile_peptide_wins_each_cell():
    """Stub gives PEP1 = 0.1, PEP2 = 1.5 baseline. Both pass max=2.0;
    PEP1 should win every cell."""
    df = spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01"],
        max_percentile=2.0,
        peptides_per_cell=1,
    )
    assert df.set_index("cta").loc["MAGEA4", "HLA-A*02:01"] == "MAGEAPEP1"
    assert df.set_index("cta").loc["PRAME", "HLA-A*02:01"] == "PRAMEPEP1"


def test_max_percentile_filters_weak_cells():
    """Stub: A*24:02 percentiles are 0.6 (PEP1) and 2.0 (PEP2). A cutoff
    of 0.5 leaves every A*24:02 cell empty; A*02:01 cells (0.1) survive."""
    df = spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01", "HLA-A*24:02"],
        max_percentile=0.5,
        peptides_per_cell=1,
    )
    indexed = df.set_index("cta")
    assert indexed.loc["MAGEA4", "HLA-A*02:01"] == "MAGEAPEP1"
    assert pd.isna(indexed.loc["MAGEA4", "HLA-A*24:02"])


def test_monoallelic_ms_tier_and_threshold(monkeypatch):
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1"],
            "mhc_restriction": ["HLA-A*02:01"],
            "mhc_allele_provenance": ["exact"],
            "mhc_allele_set": ["HLA-A*02:01"],
            "is_monoallelic": [True],
            "pmid": ["111"],
            "cell_line_name": ["K562-A*02:01"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        monoallelic_ms_max_percentile=0.2,
        output_format="long",
    )
    assert len(long) == 1
    row = long.iloc[0]
    assert row["evidence_tier"] == "monoallelic_ms"
    assert row["ms_hit_count"] == 1
    assert row["ms_pmids"] == "111"

    blocked = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        monoallelic_ms_max_percentile=0.05,
        output_format="long",
    )
    assert blocked.empty


@pytest.mark.parametrize(
    "provenance",
    [
        "sample_allele_match",
        "peptide_locus_match",
        "sample_locus_match",
        "peptide_serotype_match",
        "sample_serotype_match",
        "haplotype_roster",
    ],
)
def test_sample_allele_ms_requires_best_among_sample_alleles(monkeypatch, provenance):
    """Class-only rows with donor allele sets are deconvolved by prediction.

    The row's donor bag is not an HLA assignment by itself: only the best
    predicted allele among the sample alleles gets ``sample_allele_ms`` support.
    """
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1"],
            "mhc_restriction": ["HLA class I"],
            "mhc_allele_provenance": [provenance],
            "mhc_allele_set": ["HLA-A*02:01;HLA-B*07:02"],
            "is_monoallelic": [False],
            "pmid": ["222"],
            "cell_line_name": ["tumor sample"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        sample_allele_ms_max_percentile=1.0,
        output_format="long",
    )
    assert len(long) == 1
    row = long.iloc[0]
    assert row["allele"] == "HLA-A*02:01"
    assert row["evidence_tier"] == "sample_allele_ms"
    assert row["ms_pmids"] == "222"


def test_peptide_attribution_provenance_treated_like_sample_allele_match(monkeypatch):
    """Regression for hitlist#45 / pirl-unc/tsarina#62.  hitlist v1.30.39
    introduced a new ``mhc_allele_provenance`` value, ``peptide_attribution``,
    emitted for class-only IEDB rows whose peptide appears in a paper
    supplement (Sarkizova 2020 patient cohort etc.) — the candidate set
    is narrowed to the matched donor's typed alleles.  Same shape as
    ``sample_allele_match`` but strictly more specific.

    Spanning's ``_attribute_panel_evidence_with_observations`` previously
    filtered ``provenance == "sample_allele_match"`` and silently skipped
    these rows, dropping ~36 K Sarkizova patient-tumor MS observations
    from panel-evidence attribution.  After the fix the same row gets
    treated as ``sample_allele_ms`` evidence."""
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1"],
            "mhc_restriction": ["HLA-A*02:01;HLA-B*07:02"],
            "mhc_allele_provenance": ["peptide_attribution"],  # NEW provenance
            "mhc_allele_set": ["HLA-A*02:01;HLA-B*07:02"],
            "is_monoallelic": [False],
            "pmid": ["31844290"],  # Sarkizova
            "cell_line_name": ["MEL2"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        sample_allele_ms_max_percentile=1.0,
        output_format="long",
    )
    assert len(long) == 1
    row = long.iloc[0]
    assert row["allele"] == "HLA-A*02:01"
    assert row["evidence_tier"] == "sample_allele_ms"
    assert row["ms_pmids"] == "31844290"


def test_extend_alleles_picks_up_peptide_attribution_donor_set(monkeypatch):
    """``_extend_alleles_from_observations`` walks observation rows and
    extends the panel allele list with the donor's typed alleles when
    available.  Pre-tsarina#62 it filtered on ``sample_allele_match``
    only; after the fix ``peptide_attribution`` rows are also visited.

    This is a ``best-of-sample`` correctness gate — without the donor
    alleles in the working list, scoring functions can't pick the best
    haplotype for the peptide even when the data is on the row."""
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1"],
            "mhc_restriction": ["HLA-A*02:01;HLA-B*07:02;HLA-C*06:02"],
            "mhc_allele_provenance": ["peptide_attribution"],
            "mhc_allele_set": ["HLA-A*02:01;HLA-B*07:02;HLA-C*06:02"],
            "is_monoallelic": [False],
            "pmid": ["31844290"],
            "cell_line_name": ["MEL2"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    # Panel only includes HLA-A*02:01.  After best-of-sample extension
    # the working allele list should also include the row's typed
    # B*07:02 and C*06:02 — and the picked allele for the row should
    # win out as the best haplotype across all three.
    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        sample_allele_ms_max_percentile=1.0,
        output_format="long",
    )
    assert len(long) == 1
    row = long.iloc[0]
    assert row["evidence_tier"] == "sample_allele_ms"
    # The picked allele must come from the panel intersect the
    # row's sample alleles.
    assert row["allele"] == "HLA-A*02:01"


def test_sample_allele_ms_exact_sample_restrictions_still_use_best_haplotype(monkeypatch):
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1"],
            "mhc_restriction": ["HLA-A*02:01;HLA-B*07:02"],
            "mhc_allele_provenance": ["sample_allele_match"],
            "mhc_allele_set": ["HLA-A*02:01;HLA-B*07:02"],
            "is_monoallelic": [False],
            "pmid": ["222"],
            "cell_line_name": ["tumor sample"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        sample_allele_ms_max_percentile=1.0,
        output_format="long",
    )
    assert len(long) == 1
    row = long.iloc[0]
    assert row["allele"] == "HLA-A*02:01"
    assert row["evidence_tier"] == "sample_allele_ms"


def test_multiallelic_exact_restrictions_use_best_prediction(monkeypatch):
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1"],
            "mhc_restriction": ["HLA-A*02:01;HLA-B*07:02"],
            "mhc_allele_provenance": ["exact"],
            "mhc_allele_set": [""],
            "is_monoallelic": [False],
            "pmid": ["224"],
            "cell_line_name": ["multi-allelic sample"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01", "HLA-B*07:02"],
        sample_allele_ms_max_percentile=1.0,
        output_format="long",
    )

    assert len(long) == 1
    row = long.iloc[0]
    assert row["allele"] == "HLA-A*02:01"
    assert row["evidence_tier"] == "sample_allele_ms"


def test_unrestricted_ms_tier_uses_processing_evidence(monkeypatch):
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1"],
            "mhc_restriction": ["HLA class I"],
            "mhc_allele_provenance": ["unmatched"],
            "mhc_allele_set": [""],
            "is_monoallelic": [False],
            "pmid": ["333"],
            "source_tissue": ["tumor"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01", "HLA-A*24:02"],
        unrestricted_ms_max_percentile=0.5,
        output_format="long",
    )
    assert len(long) == 1
    row = long.iloc[0]
    assert row["allele"] == "HLA-A*02:01"
    assert row["evidence_tier"] == "unrestricted_ms"
    assert row["ms_samples"] == "tumor"


def test_nan_percentile_not_admitted_as_predicted_only(monkeypatch):
    """C8: an unscored peptide (NaN presentation_percentile) must NOT slip
    through as predicted_only. `nan > cutoff` is False, so without the explicit
    guard it would be admitted despite having no presentation evidence."""
    import numpy as np

    empty_hits = pd.DataFrame(
        columns=[
            "peptide",
            "mhc_restriction",
            "mhc_allele_provenance",
            "mhc_allele_set",
            "is_monoallelic",
        ]
    )
    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: empty_hits
    )

    def fake_score(peptides, alleles, predictor):
        return pd.DataFrame(
            [
                {"peptide": p, "allele": a, "presentation_percentile": np.nan}
                for p in peptides
                for a in alleles
            ]
        )

    monkeypatch.setattr("tsarina.scoring.score_presentation", fake_score)

    out = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        include_predicted_only=True,
        predicted_only_max_percentile=0.2,
        output_format="long",
    )
    assert out.empty  # NaN-percentile peptides rejected, not admitted


@pytest.mark.parametrize("include_predicted_only", [False, True])
def test_score_only_eligible_peptides_after_condition_filter(monkeypatch, include_predicted_only):
    hits = _stub_ms_hits(["MAGEAPEP1", "MAGEAPEP2"])
    hits["antigen_expression_mode"] = ["endogenous", "minigene"]
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)
    scored = []

    def score(peptides, alleles, **kwargs):
        scored.extend(peptides)
        return _stub_scores(peptides, alleles)

    monkeypatch.setattr("tsarina.scoring.score_presentation", score)
    selected = spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01"],
        include_predicted_only=include_predicted_only,
        output_format="long",
    )
    if include_predicted_only:
        assert set(scored) == {"MAGEAPEP1", "MAGEAPEP2", "PRAMEPEP1", "PRAMEPEP2"}
        assert selected.peptide.tolist() == ["MAGEAPEP1", "PRAMEPEP1"]
    else:
        assert scored == ["MAGEAPEP1"]
        assert selected.peptide.tolist() == ["MAGEAPEP1"]


def test_predicted_only_is_optional_and_last_priority(monkeypatch):
    empty_hits = pd.DataFrame(
        columns=[
            "peptide",
            "mhc_restriction",
            "mhc_allele_provenance",
            "mhc_allele_set",
            "is_monoallelic",
        ]
    )
    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: empty_hits
    )

    default = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        output_format="long",
    )
    assert default.empty

    predicted = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        include_predicted_only=True,
        predicted_only_max_percentile=0.2,
        output_format="long",
    )
    assert len(predicted) == 1
    assert predicted.iloc[0]["evidence_tier"] == "predicted_only"

    ms_hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP2"],
            "mhc_restriction": ["HLA-A*02:01"],
            "mhc_allele_provenance": ["exact"],
            "mhc_allele_set": ["HLA-A*02:01"],
            "is_monoallelic": [True],
            "pmid": ["444"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: ms_hits)
    ms_first = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        include_predicted_only=True,
        predicted_only_max_percentile=0.2,
        monoallelic_ms_max_percentile=2.0,
        output_format="long",
    )
    assert len(ms_first) == 1
    assert ms_first.iloc[0]["peptide"] == "MAGEAPEP2"
    assert ms_first.iloc[0]["evidence_tier"] == "monoallelic_ms"


def test_peptides_per_cell_keeps_ranked_top_n():
    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=2,
        output_format="long",
    )
    assert list(long["peptide"]) == ["MAGEAPEP1", "MAGEAPEP2"]
    assert list(long["peptide_rank_in_cell"]) == [1, 2]

    wide = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=2,
    )
    assert wide.set_index("cta").loc["MAGEA4", "HLA-A*02:01"] == "MAGEAPEP1; MAGEAPEP2"


def test_peptides_per_cell_ranks_ms_support_before_prediction(monkeypatch):
    hits = pd.DataFrame(
        {
            "peptide": ["MAGEAPEP1", "MAGEAPEP2", "MAGEAPEP2"],
            "mhc_restriction": ["HLA class I", "HLA class I", "HLA class I"],
            "mhc_allele_provenance": ["unmatched", "unmatched", "unmatched"],
            "mhc_allele_set": ["", "", ""],
            "is_monoallelic": [False, False, False],
            "pmid": ["111", "222", "333"],
        }
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=2,
        output_format="long",
    )
    assert list(long["peptide"]) == ["MAGEAPEP2", "MAGEAPEP1"]
    assert list(long["ms_hit_count"]) == [2, 1]
    assert list(long["ms_source_count"]) == [2, 1]


# ── Output formats ─────────────────────────────────────────────────────


def _exact_multi_allele_ms_hits(peptides, alleles) -> pd.DataFrame:
    rows = [
        {
            "peptide": pep,
            "mhc_restriction": allele,
            "mhc_allele_provenance": "exact",
            "mhc_allele_set": allele,
            "is_monoallelic": False,
            "src_cancer": True,
            "src_healthy_tissue": False,
            "src_healthy_reproductive": False,
            "src_healthy_thymus": False,
            "src_ebv_lcl": False,
            "pmid": "1",
            "cell_line_name": "",
            "cell_name": "",
            "source_tissue": "",
        }
        for pep in peptides
        for allele in alleles
    ]
    return pd.DataFrame(rows)


def test_long_format_has_one_row_per_filled_cell(monkeypatch):
    alleles = ["HLA-A*02:01", "HLA-A*24:02"]
    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits",
        lambda peptides, **kw: _exact_multi_allele_ms_hits(peptides, alleles),
    )
    long = spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=alleles,
        max_percentile=2.0,
        peptides_per_cell=1,
        output_format="long",
    )
    # 2 CTAs * 2 alleles = 4 cells, all pass with max=2.0
    assert len(long) == 4
    assert set(long.columns) == {
        "cta",
        "cta_members",
        "allele",
        "peptide",
        "length",
        "evidence_tier",
        "ms_hit_count",
        "ms_source_count",
        "ms_alleles",
        "ms_pmids",
        "ms_samples",
        "ms_in_cancer",
        "ms_in_healthy_tissue",
        "ms_restriction_evidence",
        "ms_predicted_restriction_hit_count",
        "ms_intervention_types",
        "ms_antigen_expression_modes",
        "ms_perturbed_hit_count",
        "ms_engineered_hit_count",
        "ms_detectability_note",
        "unsafe_near_self_1mm_pct",
        "clinical_cleared_epitope",
        "cta_safety_note",
        "presentation_percentile",
        "presentation_score",
        "affinity_nm",
        "affinity_percentile",
        "netmhcpan_affinity_nm",
        "netmhcpan_affinity_percentile",
        "peptide_rank_in_cell",
    }
    # Sorted by cta then allele in the supplied order
    assert list(long["cta"]) == ["MAGEA4", "MAGEA4", "PRAME", "PRAME"]


def test_long_format_drops_filtered_cells_entirely():
    """In long output, cells above max_percentile are absent (not NaN)."""
    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01", "HLA-A*24:02"],
        max_percentile=0.5,
        peptides_per_cell=1,
        output_format="long",
    )
    assert len(long) == 1
    assert long.iloc[0]["allele"] == "HLA-A*02:01"


def test_unrecognized_output_format_raises():
    with pytest.raises(ValueError, match="output_format"):
        spanning_pmhc_set(output_format="grid")


def test_output_attrs_include_summary_and_order_metadata(monkeypatch):
    alleles = ["HLA-A*02:01", "HLA-A*24:02"]
    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits",
        lambda peptides, **kw: _exact_multi_allele_ms_hits(peptides, alleles),
    )
    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=alleles,
        max_percentile=10.0,
        peptides_per_cell=2,
        output_format="long",
    )
    summary = long.attrs["panel_summary"]
    assert long.attrs["cta_order"] == ["MAGEA4"]
    assert long.attrs["allele_order"] == ["HLA-A*02:01", "HLA-A*24:02"]
    assert summary["hla_allele_count"] == 2
    assert summary["cta_count"] == 1
    assert summary["filled_cell_count"] == 2
    assert summary["selected_peptide_count"] == 2
    assert summary["cta_coverage"][0]["covered_hla_count"] == 2
    assert summary["hla_coverage"][0]["covered_cta_fraction"] == 1.0


def test_identical_selected_pmhc_ctas_are_grouped(monkeypatch):
    # PARA1/PARA2 are synthetic paralogs that are NOT in the proteoform registry,
    # so this exercises the automatic identical-selected-pMHC grouping in
    # isolation from the explicit registry grouping (which would otherwise pull in
    # byte-identical siblings — see test_ssx4_explicit_group_panel...).
    peptides = pd.DataFrame(
        {
            "peptide": ["SHAREDPEP", "SHAREDPEP", "PRAMEPEP1"],
            "length": [9, 9, 9],
            "gene_name": ["PARA1", "PARA2", "PRAME"],
            "gene_id": ["E10", "E11", "E2"],
        }
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: peptides,
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"PARA1", "PARA2", "PRAME"},
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.loader.cta_dataframe",
        lambda: pd.DataFrame(
            {
                "Symbol": ["PARA1", "PARA2", "PRAME"],
                "ms_cta_exclusive_cancer_peptide_count": [3, 2, 1],
            }
        ),
        raising=True,
    )

    long = spanning_pmhc_set(
        ctas=["PARA1", "PARA2", "PRAME"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=1,
        output_format="long",
    )

    assert long.attrs["cta_order"] == ["PARA1/PARA2", "PRAME"]
    assert long.attrs["cta_groups"] == [
        {"cta": "PARA1/PARA2", "members": ["PARA1", "PARA2"]},
        {"cta": "PRAME", "members": ["PRAME"]},
    ]
    grouped = long[long["cta"] == "PARA1/PARA2"].iloc[0]
    assert grouped["cta_members"] == "PARA1;PARA2"
    assert grouped["peptide"] == "SHAREDPEP"
    assert long.attrs["panel_summary"]["grouped_cta_member_count"] == 1


def test_identical_peptide_set_ctas_are_grouped_by_combined_name(monkeypatch):
    # PARB1/PARB2 are synthetic near-identical paralogs that are NOT in the
    # proteoform registry, so they exercise the automatic identical-peptide-set
    # grouping path in isolation. (Registry families like CT47A or XAGE1A/XAGE1B
    # are collapsed by the explicit path — covered elsewhere.)
    peptides = pd.DataFrame(
        {
            "peptide": [
                "PARBPEP1",
                "PARBPEP2",
                "PARBPEP1",
                "PARBPEP2",
                "PAGE2PEP1",
            ],
            "length": [9, 9, 9, 9, 9],
            "gene_name": ["PARB1", "PARB1", "PARB2", "PARB2", "PAGE2"],
            "gene_id": ["E10", "E10", "E11", "E11", "E12"],
        }
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: peptides,
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"PARB1", "PARB2", "PAGE2"},
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.loader.cta_dataframe",
        lambda: pd.DataFrame(
            {
                "Symbol": ["PARB1", "PARB2", "PAGE2"],
                "ms_cta_exclusive_cancer_peptide_count": [3, 2, 1],
            }
        ),
        raising=True,
    )
    messages: list[str] = []

    long = spanning_pmhc_set(
        ctas=["PARB1", "PARB2", "PAGE2"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=1,
        output_format="long",
        on_progress=messages.append,
    )

    assert long.attrs["cta_order"] == ["PARB1/PARB2", "PAGE2"]
    assert long.attrs["cta_groups"] == [
        {"cta": "PARB1/PARB2", "members": ["PARB1", "PARB2"]},
        {"cta": "PAGE2", "members": ["PAGE2"]},
    ]
    grouped = long[long["cta"] == "PARB1/PARB2"].iloc[0]
    assert grouped["cta_members"] == "PARB1;PARB2"
    assert grouped["peptide"] == "PARBPEP1"
    assert any("PARB1/PARB2" in msg for msg in messages)


def test_xage1_explicit_group_panel_preserves_member_genes(monkeypatch):
    # Selecting via the XAGE1 alias resolves to the explicit XAGE1A/XAGE1B
    # group (identical 81-aa protein); the panel collapses them to one row but
    # reports both member genes. Covers the _CTA_GROUPS member recovery.
    peptides = pd.DataFrame(
        {
            "peptide": ["XAGEPEP1", "XAGEPEP1", "PAGE2PEP1"],
            "length": [9, 9, 9],
            "gene_name": ["XAGE1A", "XAGE1B", "PAGE2"],
            "gene_id": ["E10", "E11", "E12"],
        }
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides", lambda **kw: peptides, raising=True
    )
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"XAGE1A", "XAGE1B", "PAGE2"},
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.loader.cta_dataframe",
        lambda: pd.DataFrame(
            {
                "Symbol": ["XAGE1A", "XAGE1B", "PAGE2"],
                "ms_cta_exclusive_cancer_peptide_count": [3, 2, 1],
            }
        ),
        raising=True,
    )

    long = spanning_pmhc_set(
        ctas=["XAGE1", "PAGE2"],  # selected by the XAGE1 group alias
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=1,
        output_format="long",
    )

    assert "XAGE1A/B" in long.attrs["cta_order"]
    group = next(g for g in long.attrs["cta_groups"] if g["cta"] == "XAGE1A/B")
    assert group["members"] == ["XAGE1A", "XAGE1B"]
    grouped = long[long["cta"] == "XAGE1A/B"].iloc[0]
    assert grouped["cta_members"] == "XAGE1A;XAGE1B"


def test_ssx4_explicit_group_panel_preserves_member_genes(monkeypatch):
    # SSX4 (ENSG00000268009) and SSX4B (ENSG00000269791) encode the identical
    # 188-aa SSX4 protein, so an identical peptide observed under both must
    # collapse to a single SSX4/SSX4B antigen — the CTAG1A/CTAG1B (NY-ESO-1) and
    # XAGE1A/XAGE1B situation. Selecting via the bare "SSX4" alias resolves to the
    # explicit group and the panel reports both member genes.
    peptides = pd.DataFrame(
        {
            "peptide": ["SSX4PEP1", "SSX4PEP1", "PAGE2PEP1"],
            "length": [9, 9, 9],
            "gene_name": ["SSX4", "SSX4B", "PAGE2"],
            "gene_id": ["E20", "E21", "E22"],
        }
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides", lambda **kw: peptides, raising=True
    )
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"SSX4", "SSX4B", "PAGE2"},
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.loader.cta_dataframe",
        lambda: pd.DataFrame(
            {
                "Symbol": ["SSX4", "SSX4B", "PAGE2"],
                "ms_cta_exclusive_cancer_peptide_count": [3, 2, 1],
            }
        ),
        raising=True,
    )

    long = spanning_pmhc_set(
        ctas=["SSX4", "PAGE2"],  # selected by the bare SSX4 alias
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=1,
        output_format="long",
    )

    assert "SSX4/B" in long.attrs["cta_order"]
    group = next(g for g in long.attrs["cta_groups"] if g["cta"] == "SSX4/B")
    assert group["members"] == ["SSX4", "SSX4B"]
    grouped = long[long["cta"] == "SSX4/B"].iloc[0]
    assert grouped["cta_members"] == "SSX4;SSX4B"


def test_proteoform_registry_groups_loaded_beyond_the_anchors():
    # _CTA_GROUPS comes directly from oncoref, so the larger identical-protein
    # families are present and collapse too.
    from tsarina.spanning import _CTA_GROUPS, _GROUP_ALIAS_TO_LABEL, _compact_cta_name

    assert len(_CTA_GROUPS) >= 12  # 15 in the shipped registry; never fewer
    # The 12-member CT47A family is one group.
    ct47 = [label for label in _CTA_GROUPS if label.startswith("CT47A")]
    assert len(ct47) == 1
    assert len(_CTA_GROUPS[ct47[0]]) == 12
    # A member resolves to its group label, and the anchors still resolve.
    assert _GROUP_ALIAS_TO_LABEL[_compact_cta_name("CT47A5")] == ct47[0]
    assert _GROUP_ALIAS_TO_LABEL[_compact_cta_name("NY-ESO-1")] == "CTAG1A/CTAG1B"
    assert _GROUP_ALIAS_TO_LABEL[_compact_cta_name("SSX2B")] == "SSX2/SSX2B"


def test_proteoform_groups_are_loaded_directly_from_oncoref():
    from tsarina import CTA_selection
    from tsarina.spanning import _load_proteoform_groups

    expected = {}
    for identities in CTA_selection(category="CTA").gene_identities:
        symbols = tuple(sorted((item["symbol"] or item["gene_id"]) for item in identities))
        if len(symbols) > 1:
            expected["/".join(symbols)] = symbols
    assert _load_proteoform_groups() == expected


def test_automatic_backfill_counts_distinct_cta_pmhc_groups(monkeypatch):
    peptides = pd.DataFrame(
        {
            "peptide": ["SHAREDPEP", "SHAREDPEP", "DISTINCT1"],
            "length": [9, 9, 9],
            "gene_name": ["DUP1", "DUP2", "DISTINCT"],
            "gene_id": ["E10", "E11", "E12"],
        }
    )
    cta_csv = pd.DataFrame(
        {
            "Symbol": ["DUP1", "DUP2", "DISTINCT"],
            "filtered": ["true", "true", "true"],
            "never_expressed": ["false", "false", "false"],
            "restriction_confidence": ["HIGH", "HIGH", "HIGH"],
            "restriction": ["TESTIS", "TESTIS", "TESTIS"],
            "ms_cta_exclusive_cancer_peptide_count": [30, 20, 10],
            "ms_healthy_somatic_tissues": ["", "", ""],
        }
    )
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: peptides,
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.gene_sets.CTA_gene_names",
        lambda: {"DUP1", "DUP2", "DISTINCT"},
        raising=True,
    )
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: cta_csv, raising=True)

    long = spanning_pmhc_set(
        cta_count=2,
        cta_rank_by="ms_cta_exclusive_cancer_peptide_count",
        alleles=["HLA-A*02:01"],
        selection_allowlist=(),
        exclude_vital_tissue_expression=False,
        max_percentile=10.0,
        peptides_per_cell=1,
        output_format="long",
    )

    assert long.attrs["cta_order"] == ["DUP1/DUP2", "DISTINCT"]
    assert set(long["cta"]) == {"DUP1/DUP2", "DISTINCT"}
    assert long.attrs["panel_summary"]["input_cta_count"] == 3


def test_netmhcpan_affinity_annotation_scores_selected_pmhcs(monkeypatch):
    calls: list[dict[str, object]] = []

    def _score_with_netmhcpan_annotation(peptides, alleles, predictor="mhcflurry", **kwargs):
        calls.append(
            {
                "predictor": predictor,
                "peptides": tuple(peptides),
                "alleles": tuple(alleles),
            }
        )
        rows = []
        for pep in peptides:
            for allele in alleles:
                is_netmhcpan = predictor == "netmhcpan"
                rows.append(
                    {
                        "peptide": pep,
                        "allele": allele,
                        "presentation_percentile": 0.1,
                        "presentation_score": 0.95,
                        "affinity_nm": 25.0 if is_netmhcpan else 150.0,
                        "affinity_percentile": 0.03 if is_netmhcpan else pd.NA,
                    }
                )
        return pd.DataFrame(rows)

    monkeypatch.setattr(
        "tsarina.scoring.score_presentation",
        _score_with_netmhcpan_annotation,
        raising=True,
    )

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        peptides_per_cell=1,
        output_format="long",
        annotate_netmhcpan_affinity=True,
    )

    assert [call["predictor"] for call in calls] == ["mhcflurry", "netmhcpan"]
    assert calls[1]["peptides"] == ("MAGEAPEP1",)
    row = long.iloc[0]
    assert row["affinity_nm"] == 150.0
    assert row["netmhcpan_affinity_nm"] == 25.0
    assert row["netmhcpan_affinity_percentile"] == 0.03


def test_panel_alleles_are_ordered_by_weighted_frequency(monkeypatch):
    monkeypatch.setattr(
        "tsarina.alleles.get_panel",
        lambda panel: ["HLA-A*24:02", "HLA-A*02:01"],
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.regions.REGION_POPULATIONS",
        {"test-region": 1.0},
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.regions.region_allele_frequencies",
        lambda: pd.DataFrame(
            {
                "region": ["test-region", "test-region"],
                "allele": ["HLA-A*24:02", "HLA-A*02:01"],
                "frequency": [0.1, 0.3],
            }
        ),
        raising=True,
    )

    df = spanning_pmhc_set(
        ctas=["MAGEA4"],
        panel="test-panel",
        max_percentile=10.0,
        peptides_per_cell=1,
    )
    assert list(df.columns) == ["cta", "HLA-A*02:01", "HLA-A*24:02"]
    assert df.attrs["allele_order"] == ["HLA-A*02:01", "HLA-A*24:02"]


# ── Edge cases ─────────────────────────────────────────────────────────


def test_no_ctas_pass_filter_returns_canonical_empty_frame():
    """If filters eliminate every CTA, we still return a well-formed
    (empty) wide table with the requested allele columns."""
    df = spanning_pmhc_set(
        ctas=[],
        alleles=["HLA-A*02:01"],
        max_percentile=2.0,
    )
    assert list(df.columns) == ["cta", "HLA-A*02:01"]
    assert df.empty


# ── on_progress callback ───────────────────────────────────────────────


def test_on_progress_default_is_silent():
    """Library contract: when on_progress is not supplied, the function
    runs without calling any progress callback (or printing anywhere).

    Confirmed indirectly by the function completing without error; the
    explicit-callback test below asserts the callback IS called on the
    opt-in path."""
    df = spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01"],
        max_percentile=2.0,
    )
    assert not df.empty  # sanity — stub produces rows


def test_on_progress_callback_receives_three_stages():
    messages: list[str] = []
    spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01", "HLA-A*24:02"],
        max_percentile=2.0,
        on_progress=messages.append,
    )
    assert messages[0].startswith("tsarina v")
    assert any("Panel inputs" in msg for msg in messages)
    assert any("Enumerating CTA-exclusive peptides" in msg for msg in messages)
    assert any("Loading public MS evidence" in msg for msg in messages)
    assert any("Scoring" in msg and "mhcflurry" in msg for msg in messages)
    assert any("Scored" in msg and msg.endswith("s.") for msg in messages)
    assert any("Built MS evidence tiers" in msg for msg in messages)
    assert any("Panel selected" in msg for msg in messages)


def test_on_progress_threads_into_peptide_resolution(monkeypatch):
    messages: list[str] = []

    def _exclusive(**kw):
        kw["on_progress"]("inner-peptide-progress")
        assert kw["progress_bar"] is False
        assert kw["gene_names"] == ["MAGEA4"]
        return _stub_peptides()

    monkeypatch.setattr("tsarina.peptides.cta_exclusive_peptides", _exclusive, raising=True)

    spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        max_percentile=2.0,
        on_progress=messages.append,
    )
    assert "inner-peptide-progress" in messages


def test_on_progress_reports_alias_gene_expansion(monkeypatch):
    messages: list[str] = []

    def _exclusive(**kw):
        assert kw["gene_names"] == ["CTAG1A", "CTAG1B"]
        return _stub_peptides()

    monkeypatch.setattr("tsarina.peptides.cta_exclusive_peptides", _exclusive, raising=True)

    spanning_pmhc_set(
        ctas=["NY-ESO-1"],
        alleles=["HLA-A*02:01"],
        max_percentile=2.0,
        on_progress=messages.append,
    )

    assert any("1 CTA target labels to 2 Ensembl genes" in message for message in messages)


def test_on_progress_pre_scoring_message_has_accurate_counts():
    """The pre-scoring message's numbers should match the actual peptide
    and allele pool sizes: stub has 2 peptides for {MAGEA4, PRAME} each
    = 4 unique peptides, crossed with 3 alleles = 12 predictions."""
    messages: list[str] = []
    spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01", "HLA-A*24:02", "HLA-B*07:02"],
        max_percentile=10.0,
        on_progress=messages.append,
    )
    pre = next(msg for msg in messages if msg.startswith("Scoring "))
    assert "4 peptides" in pre
    assert "3 alleles" in pre
    assert "12 predictions" in pre


def test_on_progress_summary_reports_filled_cell_count(monkeypatch):
    """Summary message's filled-cell count should equal the count the
    output table actually carries (rows with a non-NaN peptide)."""
    alleles = ["HLA-A*02:01", "HLA-A*24:02"]
    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits",
        lambda peptides, **kw: _exact_multi_allele_ms_hits(peptides, alleles),
    )
    messages: list[str] = []
    spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=alleles,
        max_percentile=2.0,
        output_format="long",
        on_progress=messages.append,
    )
    summary = messages[-1]
    assert "4/4 CTA x HLA cells" in summary


def test_progress_bar_scores_in_chunks(monkeypatch):
    calls: list[tuple[str, ...]] = []

    def _chunked_scores(peptides, alleles, **kwargs):
        calls.append(tuple(alleles))
        return _stub_scores(peptides, alleles, **kwargs)

    monkeypatch.setattr("tsarina.scoring.score_presentation", _chunked_scores, raising=True)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01", "HLA-A*24:02"],
        max_percentile=10.0,
        peptides_per_cell=1,
        output_format="long",
        progress_bar=True,
        score_chunk_size=1,
        progress_file=io.StringIO(),
    )
    assert not long.empty
    assert calls == [("HLA-A*02:01",), ("HLA-A*24:02",)]


def test_progress_bar_default_mhcflurry_scores_one_full_allele_batch(monkeypatch):
    from tsarina.spanning import _score_presentations

    calls: list[tuple[str, ...]] = []

    def _chunked_scores(peptides, alleles, **kwargs):
        calls.append(tuple(alleles))
        return _stub_scores(peptides, alleles, **kwargs)

    monkeypatch.setattr("tsarina.scoring.score_presentation", _chunked_scores, raising=True)
    alleles = [f"HLA-A*02:{i:02d}" for i in range(1, 10)]

    scores = _score_presentations(
        peptides=["PEPTIDE"],
        alleles=alleles,
        predictor="mhcflurry",
        progress_bar=True,
        score_chunk_size=None,
        progress_file=io.StringIO(),
    )

    assert not scores.empty
    assert [len(call) for call in calls] == [9]


def test_progress_bar_explicit_mhcflurry_chunk_size_is_honored(monkeypatch):
    from tsarina.spanning import _score_presentations

    calls: list[tuple[str, ...]] = []

    def _chunked_scores(peptides, alleles, **kwargs):
        calls.append(tuple(alleles))
        return _stub_scores(peptides, alleles, **kwargs)

    monkeypatch.setattr("tsarina.scoring.score_presentation", _chunked_scores, raising=True)
    alleles = [f"HLA-A*02:{i:02d}" for i in range(1, 6)]

    scores = _score_presentations(
        peptides=["PEPTIDE"],
        alleles=alleles,
        predictor="mhcflurry",
        progress_bar=True,
        score_chunk_size=2,
        progress_file=io.StringIO(),
    )

    assert not scores.empty
    assert [len(call) for call in calls] == [2, 2, 1]


def test_cli_handler_wires_on_progress_to_stderr(monkeypatch, capsys):
    """The CLI handler must pass a stderr-printing callback into
    spanning_pmhc_set.  Verify callback messages land on stderr (not
    stdout) and that the DataFrame itself still serializes to stdout."""
    import argparse

    from tsarina import cli_spanning

    captured_kwargs: dict = {}

    def _fake_spanning(*args, **kwargs):
        captured_kwargs.update(kwargs)
        if kwargs.get("on_progress"):
            kwargs["on_progress"]("fake-progress-message")
        return pd.DataFrame({"cta": ["MAGEA4"], "HLA-A*02:01": ["PEPTIDE9"]})

    monkeypatch.setattr("tsarina.spanning.spanning_pmhc_set", _fake_spanning)

    args = argparse.Namespace(
        proteoform_labels="symbol",
        cta_count=25,
        cta_rank_by="ms_cancer_peptide_count",
        ctas=None,
        cancer_rna_threshold=2.0,
        cancer_type_prevalence_floor=0.05,
        min_restriction_confidence=["HIGH", "MODERATE"],
        restriction_levels=None,
        selection_allowlist=["PRAME", "CTAG1A/CTAG1B", "MAGEA4"],
        exclude_vital_tissue_expression=True,
        vital_tissue_max_ntpm=2.0,
        exclude_non_magea4_mage_family=True,
        alleles=None,
        panel="global51_abc_ssa",
        lengths=(8, 9, 10, 11),
        ensembl_release=112,
        require_cta_exclusive=True,
        predictor="mhcflurry",
        monoallelic_ms_max_percentile=2.0,
        sample_allele_ms_max_percentile=1.0,
        unrestricted_ms_max_percentile=0.5,
        include_predicted_only=False,
        predicted_only_max_percentile=0.1,
        max_percentile=None,
        peptides_per_cell=3,
        group_identical_cta_pmhcs=True,
        group_identical_cta_peptide_sets=True,
        annotate_netmhcpan_affinity=False,
        iedb_path=None,
        cedar_path=None,
        format="wide",
        output=None,
        summary=True,
        progress=True,
        progress_bars=False,
        score_chunk_size=None,
        show_empty_ctas=False,
    )
    cli_spanning.handle(args)

    assert "on_progress" in captured_kwargs
    assert callable(captured_kwargs["on_progress"])
    assert captured_kwargs["cancer_rna_threshold"] == 2.0
    assert captured_kwargs["cancer_type_prevalence_floor"] == 0.05
    assert captured_kwargs["selection_allowlist"] == ("PRAME", "CTAG1A/CTAG1B", "MAGEA4")
    assert captured_kwargs["exclude_vital_tissue_expression"] is True
    assert captured_kwargs["vital_tissue_max_ntpm"] == 2.0
    assert captured_kwargs["include_empty_ctas"] is False
    assert captured_kwargs["group_identical_cta_pmhcs"] is True
    assert captured_kwargs["group_identical_cta_peptide_sets"] is True
    assert captured_kwargs["annotate_netmhcpan_affinity"] is False

    captured = capsys.readouterr()
    assert "fake-progress-message" in captured.err
    assert "fake-progress-message" not in captured.out
    assert "MAGEA4" in captured.out  # DataFrame serialized to stdout


def test_cli_handler_default_table_report(monkeypatch, capsys):
    import argparse

    from tsarina import cli_spanning

    def _fake_spanning(*args, **kwargs):
        if kwargs.get("on_progress"):
            kwargs["on_progress"]("fake-progress-message")
        df = pd.DataFrame(
            {
                "cta": ["MAGEA4", "MAGEA4"],
                "allele": ["HLA-A*02:01", "HLA-A*02:01"],
                "peptide": ["MAGEAPEP2", "MAGEAPEP1"],
                "length": [9, 9],
                "evidence_tier": ["unrestricted_ms", "unrestricted_ms"],
                "ms_hit_count": [2, 1],
                "ms_source_count": [2, 1],
                "ms_alleles": ["", ""],
                "ms_pmids": ["222;333", "111"],
                "ms_samples": ["", ""],
                "presentation_percentile": [1.5, 0.1],
                "presentation_score": [0.8, 0.9],
                "affinity_nm": [200.0, 60.0],
                "affinity_percentile": [0.9, 0.2],
                "netmhcpan_affinity_nm": [pd.NA, pd.NA],
                "netmhcpan_affinity_percentile": [pd.NA, pd.NA],
                "peptide_rank_in_cell": [1, 2],
            }
        )
        df.attrs["cta_order"] = ["MAGEA4"]
        df.attrs["allele_order"] = ["HLA-A*02:01"]
        df.attrs["cta_rank_values"] = {"MAGEA4": 50}
        df.attrs["allele_frequencies"] = {"HLA-A*02:01": 0.2}
        df.attrs["panel_summary"] = {
            "hla_allele_count": 1,
            "cta_count": 1,
            "selected_peptide_count": 2,
            "selected_row_count": 2,
            "filled_cell_count": 1,
            "possible_cell_count": 1,
            "filled_cell_fraction": 1.0,
            "average_peptides_per_filled_cell": 2.0,
            "evidence_tier_counts": {"unrestricted_ms": 2},
            "coverage_note": "test coverage note",
            "cta_coverage": [
                {
                    "cta": "MAGEA4",
                    "covered_hla_count": 1,
                    "selected_peptide_count": 2,
                    "estimated_population_coverage": 0.36,
                }
            ],
            "hla_coverage": [
                {
                    "allele": "HLA-A*02:01",
                    "weighted_allele_frequency": 0.2,
                    "covered_cta_count": 1,
                    "covered_cta_fraction": 1.0,
                    "selected_peptide_count": 2,
                }
            ],
        }
        return df

    monkeypatch.setattr("tsarina.spanning.spanning_pmhc_set", _fake_spanning)

    args = argparse.Namespace(
        cta_count=25,
        cta_rank_by="ms_cancer_peptide_count",
        ctas=None,
        cancer_rna_threshold=2.0,
        cancer_type_prevalence_floor=0.05,
        min_restriction_confidence=["HIGH", "MODERATE"],
        restriction_levels=None,
        selection_allowlist=["PRAME", "CTAG1A/CTAG1B", "MAGEA4"],
        exclude_vital_tissue_expression=True,
        vital_tissue_max_ntpm=2.0,
        exclude_non_magea4_mage_family=True,
        alleles=None,
        panel="global51_abc_ssa",
        lengths=(8, 9, 10, 11),
        ensembl_release=112,
        require_cta_exclusive=True,
        predictor="mhcflurry",
        monoallelic_ms_max_percentile=2.0,
        sample_allele_ms_max_percentile=1.0,
        unrestricted_ms_max_percentile=0.5,
        include_predicted_only=False,
        predicted_only_max_percentile=0.1,
        max_percentile=None,
        peptides_per_cell=3,
        group_identical_cta_pmhcs=True,
        group_identical_cta_peptide_sets=True,
        annotate_netmhcpan_affinity=False,
        iedb_path=None,
        cedar_path=None,
        format="table",
        proteoform_labels="symbol",
        output=None,
        summary=True,
        progress=True,
        progress_bars=False,
        score_chunk_size=None,
        show_empty_ctas=False,
    )
    cli_spanning.handle(args)

    captured = capsys.readouterr()
    assert "fake-progress-message" in captured.err
    assert "CTA rank" in captured.out
    assert "Sources" in captured.out
    assert "MAGEAPEP2" in captured.out
    assert "Summary" in captured.out
    assert "Expected Population Coverage Per CTA" in captured.out
    assert "CTA Coverage Per HLA" in captured.out


def test_size_within_target_envelope_for_default_args(monkeypatch):
    """The headline use case: defaults (25 CTAs x 27 alleles, max 2%)
    should produce a wide table whose count of filled cells is in the
    100-1000 spanning-set range. Stub gives exactly 25*27=675 candidate
    cells; with the stub's 0.1 / 1.5 percentile baselines, every cell
    passes the 2.0 cutoff, so all 675 are filled — comfortably in range.

    Uses ``monkeypatch.setattr`` (not raw attribute assignment) so the
    expanded stubs are torn down after this test and don't leak into the
    rest of the test session.
    """
    # Expand the stub CTA pool so cta_count=25 has enough candidates.
    extra_genes = [f"GENE{i:03d}" for i in range(25)]
    extra_peps = pd.DataFrame(
        {
            "peptide": [f"PEPGENE{i:03d}" for i in range(25)],
            "length": [9] * 25,
            "gene_name": extra_genes,
            "gene_id": [f"E{i + 10}" for i in range(25)],
        }
    )
    all_genes = ["MAGEA4", "PRAME", "CTAG1B", *extra_genes]
    cta_csv = pd.DataFrame(
        {
            "Symbol": all_genes,
            "Ensembl_Gene_ID": [f"E{i}" for i in range(28)],
            "filtered": ["true"] * 28,
            "never_expressed": ["false"] * 28,
            "restriction_confidence": ["HIGH"] * 28,
            "restriction": ["TESTIS"] * 28,
            "ms_cancer_peptide_count": list(range(28, 0, -1)),
            "ms_cta_exclusive_cancer_peptide_count": list(range(28, 0, -1)),
        }
    )

    from tsarina.alleles import get_panel

    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: pd.concat([_stub_peptides(), extra_peps], ignore_index=True),
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits",
        lambda peptides, **kw: _exact_multi_allele_ms_hits(peptides, get_panel("iedb27_ab")[:6]),
        raising=True,
    )
    monkeypatch.setattr("tsarina.loader.cta_dataframe", lambda: cta_csv, raising=True)
    monkeypatch.setattr("tsarina.gene_sets.CTA_gene_names", lambda: set(all_genes), raising=True)

    df = spanning_pmhc_set(
        cta_count=25,
        panel="iedb27_ab",
        max_percentile=2.0,
        output_format="long",
    )
    assert 100 < len(df) <= 1000


# ── require_cta_exclusive routing ──────────────────────────────────────


def test_require_cta_exclusive_true_calls_exclusive(monkeypatch):
    """Default True path must dispatch to cta_exclusive_peptides, not
    cta_peptides."""
    calls = {"exclusive": 0, "non_exclusive": 0}

    def _exclusive(**kw):
        calls["exclusive"] += 1
        assert kw["gene_names"] == ["MAGEA4"]
        return _stub_peptides()

    def _non_exclusive(**kw):
        calls["non_exclusive"] += 1
        assert kw["gene_names"] == ["MAGEA4"]
        return _stub_peptides()

    monkeypatch.setattr("tsarina.peptides.cta_exclusive_peptides", _exclusive, raising=True)
    monkeypatch.setattr("tsarina.peptides.cta_peptides", _non_exclusive, raising=True)

    spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        require_cta_exclusive=True,
        max_percentile=10.0,
    )
    assert calls == {"exclusive": 1, "non_exclusive": 0}


def test_require_cta_exclusive_false_calls_cta_peptides(monkeypatch):
    """False path must dispatch to cta_peptides (full CTA k-mers, no
    exclusivity gate), never the exclusive fn."""
    calls = {"exclusive": 0, "non_exclusive": 0}

    def _exclusive(**kw):
        calls["exclusive"] += 1
        assert kw["gene_names"] == ["MAGEA4"]
        return _stub_peptides()

    def _non_exclusive(**kw):
        calls["non_exclusive"] += 1
        assert kw["gene_names"] == ["MAGEA4"]
        return _stub_peptides()

    monkeypatch.setattr("tsarina.peptides.cta_exclusive_peptides", _exclusive, raising=True)
    monkeypatch.setattr("tsarina.peptides.cta_peptides", _non_exclusive, raising=True)

    spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        require_cta_exclusive=False,
        max_percentile=10.0,
    )
    assert calls == {"exclusive": 0, "non_exclusive": 1}


# ── Multi-length best-per-cell ─────────────────────────────────────────


def _stub_peptides_multi_length() -> pd.DataFrame:
    """Mixed 9-mer and 10-mer peptides so the best-per-cell selection
    must reach across lengths."""
    return pd.DataFrame(
        {
            "peptide": [
                "MAGEAPEP9M",  # 10-mer; stub gives it percentile 0.3
                "MAGEAPEP1",  # 9-mer; stub gives it percentile 0.1 (wins)
                "PRAMEPEP0X",  # 10-mer; stub gives it percentile 0.05 (wins)
                "PRAMEPEP2",  # 9-mer; stub gives it percentile 1.5
            ],
            "length": [10, 9, 10, 9],
            "gene_name": ["MAGEA4", "MAGEA4", "PRAME", "PRAME"],
            "gene_id": ["E1", "E1", "E2", "E2"],
        }
    )


def _stub_scores_multi_length(peptides, alleles, **kwargs) -> pd.DataFrame:
    """Deterministic percentile per peptide — chosen so the 10-mer wins
    for PRAME and the 9-mer wins for MAGEA4, regardless of allele."""
    percentile_by_peptide = {
        "MAGEAPEP9M": 0.3,
        "MAGEAPEP1": 0.1,
        "PRAMEPEP0X": 0.05,
        "PRAMEPEP2": 1.5,
    }
    rows = []
    for pep in peptides:
        pct = percentile_by_peptide.get(pep, 5.0)
        for allele in alleles:
            rows.append(
                {
                    "peptide": pep,
                    "allele": allele,
                    "presentation_percentile": pct,
                    "presentation_score": 0.95 - pct / 10,
                    "affinity_nm": 50.0 + pct * 100,
                    "affinity_percentile": pct / 2,
                }
            )
    return pd.DataFrame(rows)


def test_multi_length_best_per_cell_winner_can_be_any_length(monkeypatch):
    """With lengths=(9, 10), each cell's winner should be the
    lowest-percentile peptide across BOTH lengths — not length-biased."""
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: _stub_peptides_multi_length(),
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.scoring.score_presentation", _stub_scores_multi_length, raising=True
    )

    df = spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01"],
        lengths=(9, 10),
        max_percentile=2.0,
        peptides_per_cell=1,
    )
    indexed = df.set_index("cta")
    # MAGEA4: MAGEAPEP1 (9-mer, 0.1%) beats MAGEAPEP9M (10-mer, 0.3%)
    assert indexed.loc["MAGEA4", "HLA-A*02:01"] == "MAGEAPEP1"
    # PRAME: PRAMEPEP0X (10-mer, 0.05%) beats PRAMEPEP2 (9-mer, 1.5%)
    assert indexed.loc["PRAME", "HLA-A*02:01"] == "PRAMEPEP0X"


def test_multi_length_long_format_preserves_winner_length(monkeypatch):
    """In long format, the length column should reflect the winning
    peptide's length, not a default."""
    monkeypatch.setattr(
        "tsarina.peptides.cta_exclusive_peptides",
        lambda **kw: _stub_peptides_multi_length(),
        raising=True,
    )
    monkeypatch.setattr(
        "tsarina.scoring.score_presentation", _stub_scores_multi_length, raising=True
    )

    long = spanning_pmhc_set(
        ctas=["MAGEA4", "PRAME"],
        alleles=["HLA-A*02:01"],
        lengths=(9, 10),
        max_percentile=2.0,
        peptides_per_cell=1,
        output_format="long",
    )
    rows = {r["cta"]: r for _, r in long.iterrows()}
    assert int(rows["MAGEA4"]["length"]) == 9  # MAGEAPEP1
    assert int(rows["PRAME"]["length"]) == 10  # PRAMEPEP0X


def test_xage1_aliases_resolve_to_grouped_label():
    """XAGE1A/XAGE1B encode the identical protein and group like NY-ESO-1.

    All XAGE1 spellings (incl. the Ensembl synonyms XAGE1C/D/E and the legacy
    GAGED2) resolve to the ``XAGE1A/XAGE1B`` grouped label. See tsarina#77."""
    from tsarina.spanning import (
        _cta_display_name,
        _expand_cta_symbols,
        _normalize_cta_labels,
    )

    for name in ("XAGE1", "XAGE1A", "XAGE1B", "XAGE1C", "XAGE1D", "XAGE1E", "GAGED2"):
        assert _cta_display_name(name) == "XAGE1A/XAGE1B"

    valid = {"XAGE1A", "XAGE1B", "CTAG1A", "CTAG1B", "MAGEA4"}
    labels = _normalize_cta_labels(["XAGE1C", "NY-ESO-1", "MAGEA4"], valid)
    assert labels == ["XAGE1A/XAGE1B", "CTAG1A/CTAG1B", "MAGEA4"]

    assert _expand_cta_symbols(["XAGE1A/XAGE1B"]) == ["XAGE1A", "XAGE1B"]


def test_selection_resolves_synonyms_to_symbols():
    """CTA selection accepts synonyms / colloquial names, not just HGNC symbols.

    Wires tsarina.gene_sets.cta_symbol_for_alias into the panel selection path
    (tsarina#77)."""
    from tsarina.spanning import _normalize_cta_labels

    valid = {"CTAG1A", "CTAG1B", "XAGE2", "MAGEA4", "PRAME"}
    assert _normalize_cta_labels(["ESO1"], valid) == ["CTAG1A/CTAG1B"]
    assert _normalize_cta_labels(["CT12.2"], valid) == ["XAGE2"]
    assert _normalize_cta_labels(["OIP4"], valid) == ["PRAME"]
    # Mixed synonyms + symbols resolve together, de-duplicated.
    assert _normalize_cta_labels(["NY-ESO-1", "CT12.2", "MAGEA4"], valid) == [
        "CTAG1A/CTAG1B",
        "XAGE2",
        "MAGEA4",
    ]
    # Unknown names are still dropped.
    assert _normalize_cta_labels(["not-a-gene"], valid) == []


def test_allele_locus_strips_hla_prefix_case_insensitively():
    """_allele_locus now delegates prefix-stripping to tsarina.mhc's shared
    strip_hla_prefix instead of a second, independently-drifting hand-rolled
    copy; this pins the behavior stays identical across the refactor."""
    from tsarina.spanning import _allele_locus

    assert _allele_locus("HLA-A*02:01") == "A"
    assert _allele_locus("hla-a*02:01") == "A"
    assert _allele_locus("A*02:01") == "A"
    assert _allele_locus("B*07:02") == "B"
    assert _allele_locus("DRB1*04:01") == "DRB1"
    assert _allele_locus("A2") == "A"


# ── Proteoform display labels (#165) ────────────────────────────────────


def test_display_label_uses_oncoref_preferred_symbol_for_registered_groups():
    from oncoref.proteoforms import proteoform_symbol

    from tsarina.spanning import _CTA_GROUPS, _display_label

    assert _display_label("CTAG1A/CTAG1B") == "NY-ESO-1"
    assert _display_label("XAGE1A/XAGE1B") == "XAGE1A/B"
    assert _display_label("SSX2/SSX2B") == "SSX2/B"
    for label in _CTA_GROUPS:
        assert _display_label(label) == proteoform_symbol(label)


def test_display_label_leaves_ad_hoc_runtime_groups_alone():
    """Panel also groups CTAs that merely share selected pMHCs / peptide
    sets. Contracting one of those would invent a name (MAGEA1/4) claiming
    an identical protein sequence they don't have."""
    from tsarina.spanning import _display_label

    assert _display_label("MAGEA1/MAGEA4") == "MAGEA1/MAGEA4"
    assert _display_label("PRAME") == "PRAME"


def test_every_preferred_symbol_round_trips_as_cta_input():
    """Panel prints these, so `--ctas <printed label>` has to resolve. 9 of
    the 17 don't match the members label or any member symbol."""
    from tsarina.spanning import (
        _CTA_GROUPS,
        _GROUP_ALIAS_TO_LABEL,
        _compact_cta_name,
        _display_label,
    )

    for label in _CTA_GROUPS:
        symbol = _display_label(label)
        assert _GROUP_ALIAS_TO_LABEL[_compact_cta_name(symbol)] == label, symbol


def test_apply_display_labels_relabels_every_carrier_together():
    """The wide pivot reindexes selected['cta'] against cta_list, so any
    carrier left on the old label silently yields an all-NaN matrix."""
    from tsarina.spanning import _apply_display_labels

    selected = pd.DataFrame({"cta": ["CTAG1A/CTAG1B", "PRAME"], "allele": ["A", "A"]})
    out, cta_list, groups, ranks, empty, input_list = _apply_display_labels(
        selected,
        ["CTAG1A/CTAG1B", "PRAME"],
        [{"cta": "CTAG1A/CTAG1B", "members": ["CTAG1A", "CTAG1B"]}],
        {"CTAG1A/CTAG1B": 3.0, "PRAME": 1.0},
        ["XAGE1A/XAGE1B"],
        ["CTAG1A/CTAG1B", "PRAME"],
    )
    assert list(out["cta"]) == ["NY-ESO-1", "PRAME"]
    assert cta_list == ["NY-ESO-1", "PRAME"]
    assert groups[0]["cta"] == "NY-ESO-1"
    assert groups[0]["members"] == ["CTAG1A", "CTAG1B"]
    assert ranks == {"NY-ESO-1": 3.0, "PRAME": 1.0}
    assert empty == ["XAGE1A/B"]
    assert input_list == ["NY-ESO-1", "PRAME"]


def test_proteoform_labels_members_keeps_the_old_strings():
    """Escape hatch for anyone with a script keyed on the members label."""
    df = spanning_pmhc_set(
        ctas=["CTAG1B", "PRAME"],
        alleles=["HLA-A*02:01"],
        max_percentile=10.0,
        proteoform_labels="members",
    )
    assert list(df["cta"]) == ["CTAG1A/CTAG1B", "PRAME"]


def test_proteoform_labels_rejects_unknown_value():
    with pytest.raises(ValueError, match="proteoform_labels"):
        spanning_pmhc_set(
            ctas=["CTAG1B"],
            alleles=["HLA-A*02:01"],
            max_percentile=10.0,
            proteoform_labels="nope",
        )


def test_monoallelic_ms_accumulates_sample_allele_evidence_and_outranks_sample_only(monkeypatch):
    """tsarina#237: monoallelic confirmation must accumulate sample-allele cancer
    observations rather than shrinking counts and ejecting flagship epitopes."""
    hits = pd.DataFrame(
        [
            {
                "peptide": "MAGEAPEP1",
                "mhc_restriction": "HLA-A*02:01",
                "mhc_allele_provenance": "exact",
                "mhc_allele_set": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": False,
                "src_healthy_tissue": False,
                "pmid": "1001",
                "source_tissue": "Blood",
            },
            *[
                {
                    "peptide": "MAGEAPEP1",
                    "mhc_restriction": "HLA-A*02:01",
                    "mhc_allele_provenance": "exact",
                    "mhc_allele_set": "HLA-A*02:01",
                    "is_monoallelic": False,
                    "src_cancer": True,
                    "src_healthy_tissue": False,
                    "pmid": str(1002 + i),
                    "source_tissue": "Skin",
                }
                for i in range(4)
            ],
            *[
                {
                    "peptide": "MAGEAPEP2",
                    "mhc_restriction": "HLA-A*02:01",
                    "mhc_allele_provenance": "exact",
                    "mhc_allele_set": "HLA-A*02:01",
                    "is_monoallelic": False,
                    "src_cancer": True,
                    "src_healthy_tissue": False,
                    "pmid": str(2001 + i),
                    "source_tissue": "Skin",
                }
                for i in range(3)
            ],
        ]
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        max_percentile=2.0,
        peptides_per_cell=1,
        output_format="long",
    )
    assert len(long) == 1
    row = long.iloc[0]
    assert row["peptide"] == "MAGEAPEP1"
    assert row["evidence_tier"] == "monoallelic_ms"
    assert row["ms_hit_count"] == 5
    assert row["ms_source_count"] == 5
    assert bool(row["ms_in_cancer"]) is True
    assert bool(row["ms_in_healthy_tissue"]) is False


def test_unrestricted_ms_blocks_typed_peptides_serotypes_and_deconvolves_panel(monkeypatch):
    """tsarina#238: peptides with typed MS never leak via unrestricted_ms,
    serological labels like HLA-A2 never enter unrestricted_ms, and genuinely
    untyped peptides attest to antigen processing and admit every requested
    panel allele crossing the unrestricted_ms presentation-percentile cutoff."""
    peps = pd.DataFrame(
        {
            "peptide": ["TYPEDPEP1", "SEROPEP1", "UNTYPED1"],
            "length": [9, 9, 9],
            "gene_name": ["PRAME", "PRAME", "PRAME"],
            "gene_id": ["E2", "E2", "E2"],
        }
    )
    monkeypatch.setattr("tsarina.peptides.cta_exclusive_peptides", lambda **kw: peps)
    scores = pd.DataFrame(
        [
            {"peptide": "TYPEDPEP1", "allele": "HLA-A*02:01", "presentation_percentile": 0.05},
            {"peptide": "TYPEDPEP1", "allele": "HLA-A*24:02", "presentation_percentile": 0.20},
            {"peptide": "TYPEDPEP1", "allele": "HLA-B*07:02", "presentation_percentile": 1.20},
            {"peptide": "SEROPEP1", "allele": "HLA-A*02:01", "presentation_percentile": 0.10},
            {"peptide": "SEROPEP1", "allele": "HLA-A*24:02", "presentation_percentile": 0.15},
            {"peptide": "SEROPEP1", "allele": "HLA-B*07:02", "presentation_percentile": 1.20},
            {"peptide": "UNTYPED1", "allele": "HLA-A*02:01", "presentation_percentile": 0.30},
            {"peptide": "UNTYPED1", "allele": "HLA-A*24:02", "presentation_percentile": 0.08},
            {"peptide": "UNTYPED1", "allele": "HLA-B*07:02", "presentation_percentile": 1.20},
        ]
    )
    monkeypatch.setattr(
        "tsarina.scoring.score_presentation", lambda peptides, alleles, **kw: scores
    )
    hits = pd.DataFrame(
        [
            {
                "peptide": "TYPEDPEP1",
                "mhc_restriction": "HLA-A*02:01",
                "allele_resolution": "four_digit",
                "mhc_allele_provenance": "exact",
                "mhc_allele_set": "HLA-A*02:01",
                "is_monoallelic": False,
                "src_cancer": True,
                "src_healthy_tissue": False,
                "pmid": "1",
            },
            {
                "peptide": "TYPEDPEP1",
                "mhc_restriction": "HLA class I",
                "allele_resolution": "class_only",
                "mhc_allele_provenance": "unmatched",
                "mhc_allele_set": "",
                "is_monoallelic": False,
                "src_cancer": True,
                "src_healthy_tissue": False,
                "pmid": "2",
            },
            {
                "peptide": "SEROPEP1",
                "mhc_restriction": "HLA-A2",
                "allele_resolution": "serological",
                "mhc_allele_provenance": "unmatched",
                "mhc_allele_set": "",
                "is_monoallelic": False,
                "src_cancer": True,
                "src_healthy_tissue": False,
                "pmid": "3",
            },
            {
                "peptide": "UNTYPED1",
                "mhc_restriction": "HLA class I",
                "allele_resolution": "class_only",
                "mhc_allele_provenance": "unmatched",
                "mhc_allele_set": "",
                "is_monoallelic": False,
                "src_cancer": True,
                "src_healthy_tissue": False,
                "pmid": "4",
            },
        ]
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    long = spanning_pmhc_set(
        ctas=["PRAME"],
        alleles=["HLA-A*02:01", "HLA-A*24:02", "HLA-B*07:02"],
        unrestricted_ms_max_percentile=0.5,
        output_format="long",
    )
    pairs = set(zip(long["peptide"], long["allele"], long["evidence_tier"]))
    # UNTYPED1 admits both HLA-A*02:01 (0.30%) and HLA-A*24:02 (0.08%) crossing <= 0.5%,
    # while rejecting HLA-B*07:02 (1.20%). TYPEDPEP1 never leaks via unrestricted_ms.
    assert pairs == {
        ("TYPEDPEP1", "HLA-A*02:01", "sample_allele_ms"),
        ("UNTYPED1", "HLA-A*02:01", "unrestricted_ms"),
        ("UNTYPED1", "HLA-A*24:02", "unrestricted_ms"),
    }


def test_unrestricted_ms_affinity_percentile_filter_blocks_processing_score_artifacts(monkeypatch):
    """unrestricted_ms requires binding affinity_percentile <= 1.0% by default so a high
    allele-independent processing score cannot promote weak binders."""
    peps = pd.DataFrame(
        {
            "peptide": ["CTERMY123"],
            "length": [9],
            "gene_name": ["PRAME"],
            "gene_id": ["E2"],
        }
    )
    monkeypatch.setattr("tsarina.peptides.cta_exclusive_peptides", lambda **kw: peps)
    scores = pd.DataFrame(
        [
            # True binder: both presentation (0.05%) and affinity (0.20%) strong.
            {
                "peptide": "CTERMY123",
                "allele": "HLA-A*01:01",
                "presentation_percentile": 0.05,
                "affinity_percentile": 0.20,
                "affinity_nm": 25.0,
            },
            # Processing-score artifact: presentation passes 0.5% (0.41%) but affinity is weak (2.2%).
            {
                "peptide": "CTERMY123",
                "allele": "HLA-C*07:02",
                "presentation_percentile": 0.41,
                "affinity_percentile": 2.20,
                "affinity_nm": 640.0,
            },
        ]
    )
    monkeypatch.setattr(
        "tsarina.scoring.score_presentation", lambda peptides, alleles, **kw: scores
    )
    hits = pd.DataFrame(
        [
            {
                "peptide": "CTERMY123",
                "mhc_restriction": "HLA class I",
                "allele_resolution": "class_only",
                "mhc_allele_provenance": "unmatched",
                "mhc_allele_set": "",
                "is_monoallelic": False,
                "src_cancer": True,
                "src_healthy_tissue": False,
                "pmid": "35239002",
            }
        ]
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)

    default_long = spanning_pmhc_set(
        ctas=["PRAME"],
        alleles=["HLA-A*01:01", "HLA-C*07:02"],
        output_format="long",
    )
    assert list(default_long["allele"]) == ["HLA-A*01:01"]

    unfiltered = spanning_pmhc_set(
        ctas=["PRAME"],
        alleles=["HLA-A*01:01", "HLA-C*07:02"],
        unrestricted_ms_max_affinity_percentile=None,
        output_format="long",
    )
    assert set(unfiltered["allele"]) == {"HLA-A*01:01", "HLA-C*07:02"}


def test_panel_summary_resolves_semicolon_and_alias_proteoforms_for_tcga():
    """tsarina#239: semicolon-delimited cta_members and proteoform aliases
    resolve non-zero TCGA expression instead of silently reporting 0.0%."""
    selected = pd.DataFrame(
        {
            "cta": ["NY-ESO-1"],
            "cta_members": ["CTAG1A;CTAG1B"],
            "allele": ["HLA-B*07:02"],
            "peptide": ["MPFATPMEA"],
            "evidence_tier": ["sample_allele_ms"],
        }
    )
    tcga = pd.DataFrame(
        {
            "symbol": ["CTAG1B", "SSX2"],
            "tcga_max_ptpm": [400.0, 250.0],
            "tcga_pan_prevalence_tpm_ge_1": [0.078, 0.071],
            "tcga_pan_prevalence_tpm_ge_5": [0.047, 0.025],
            "tcga_top_cancer_type_tpm_ge_1": [
                "Testicular Germ Cell Tumor",
                "Testicular Germ Cell Tumor",
            ],
        }
    )
    summary = panel_summary(
        selected,
        cta_list=["NY-ESO-1", "SSX2/B"],
        allele_list=["HLA-B*07:02"],
        allele_frequencies={"HLA-B*07:02": 0.05},
        tcga_features=tcga,
    )
    by_cta = {row["cta"]: row for row in summary["cta_coverage"]}
    assert by_cta["NY-ESO-1"]["tcga_pan_prevalence_tpm_ge_1"] == pytest.approx(0.078)
    assert by_cta["NY-ESO-1"]["tcga_top_cancer_type"] == "Testicular Germ Cell Tumor"
    assert by_cta["SSX2/B"]["tcga_pan_prevalence_tpm_ge_1"] == pytest.approx(0.071)


def test_panel_deduplicates_ms_alleles_and_formats_ms_safety(monkeypatch):
    """tsarina#240: ms_alleles deduplicates individual alleles across donor sets
    and format_panel_table displays MS safety status."""
    from tsarina.cli_spanning import format_panel_table

    hits = pd.DataFrame(
        [
            {
                "peptide": "MAGEAPEP1",
                "mhc_restriction": "HLA-A*02:01",
                "mhc_allele_provenance": "exact",
                "mhc_allele_set": "HLA-A*02:01",
                "is_monoallelic": False,
                "src_cancer": True,
                "src_healthy_tissue": False,
                "pmid": "10",
            },
            {
                "peptide": "MAGEAPEP1",
                "mhc_restriction": "HLA-A*02:01;HLA-B*15:11;HLA-C*03:03",
                "mhc_allele_provenance": "sample_allele_match",
                "mhc_allele_set": "HLA-A*02:01;HLA-B*15:11;HLA-C*03:03",
                "is_monoallelic": False,
                "src_cancer": True,
                "src_healthy_tissue": True,
                "pmid": "11",
            },
        ]
    )
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda peptides, **kw: hits)
    long = spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        max_percentile=2.0,
        output_format="long",
    )
    assert len(long) == 1
    assert long.iloc[0]["ms_alleles"] == "HLA-A*02:01;HLA-B*15:11;HLA-C*03:03"
    assert bool(long.iloc[0]["ms_in_cancer"]) is True
    assert bool(long.iloc[0]["ms_in_healthy_tissue"]) is True
    rendered = format_panel_table(long)
    assert "MS safety" in rendered
    assert "cancer+healthy!" in rendered


def test_allele_set_completeness_gating_in_spanning_and_vaccine_inputs():
    """hitlist>=2.71 completeness gating: cohort pools never enter sample-genotype support,
    and partial_subset is excluded from best-of-haplotype deconvolution in spanning_pmhc_set."""
    from tsarina.mhc import has_usable_sample_allele_set
    from tsarina.spanning import build_ms_evidence_stats
    from tsarina.vaccine_inputs import sample_affinity_support

    # Helper truth table
    assert has_usable_sample_allele_set(
        {"mhc_allele_provenance": "sample_allele_match", "mhc_allele_set_completeness": "complete"}
    )
    assert has_usable_sample_allele_set(
        {
            "mhc_allele_provenance": "sample_allele_match",
            "mhc_allele_set_completeness": "partial_unresolved_tokens",
        }
    )
    assert not has_usable_sample_allele_set(
        {
            "mhc_allele_provenance": "sample_allele_match",
            "mhc_allele_set_completeness": "pooled_or_over_diploid",
        }
    )
    assert not has_usable_sample_allele_set(
        {
            "mhc_allele_provenance": "sample_allele_match",
            "mhc_bag_completeness": "study_pool_over_diploid",
        }
    )
    assert not has_usable_sample_allele_set(
        {
            "mhc_allele_provenance": "curated_sample_typing",
            "mhc_allele_set_completeness": "partial_subset",
        },
        allow_partial_subset=False,
    )
    assert has_usable_sample_allele_set(
        {
            "mhc_allele_provenance": "curated_sample_typing",
            "mhc_allele_set_completeness": "partial_subset",
        },
        allow_partial_subset=True,
    )

    hits = pd.DataFrame(
        [
            {
                "peptide": "POOLPEP01",
                "mhc_restriction": "HLA class I",
                "allele_resolution": "class_only",
                "mhc_allele_provenance": "sample_allele_match",
                "mhc_allele_set": "HLA-A*02:01;HLA-A*01:01;HLA-A*03:01",
                "mhc_allele_set_completeness": "pooled_or_over_diploid",
                "is_monoallelic": False,
                "src_cancer": True,
                "pmid": "101",
                "source": "iedb",
            },
            {
                "peptide": "PARTPEP01",
                "mhc_restriction": "HLA class I",
                "allele_resolution": "class_only",
                "mhc_allele_provenance": "curated_sample_typing",
                "mhc_allele_set": "HLA-A*02:01",
                "mhc_allele_set_completeness": "partial_subset",
                "is_monoallelic": False,
                "src_cancer": True,
                "pmid": "102",
                "source": "iedb",
            },
            {
                "peptide": "COMPPEP01",
                "mhc_restriction": "HLA class I",
                "allele_resolution": "class_only",
                "mhc_allele_provenance": "curated_sample_typing",
                "mhc_allele_set": "HLA-A*02:01;HLA-B*07:02",
                "mhc_allele_set_completeness": "complete",
                "is_monoallelic": False,
                "src_cancer": True,
                "pmid": "103",
                "source": "iedb",
            },
        ]
    )
    scores = pd.DataFrame(
        [
            {
                "peptide": pep,
                "allele": allele,
                "presentation_percentile": 0.2 if allele == "HLA-A*02:01" else 5.0,
                "presentation_score": 0.9 if allele == "HLA-A*02:01" else 0.1,
                "affinity_nm": 40.0 if allele == "HLA-A*02:01" else 1500.0,
            }
            for pep in ("POOLPEP01", "PARTPEP01", "COMPPEP01")
            for allele in ("HLA-A*02:01", "HLA-B*07:02")
        ]
    )
    score_lookup = {
        (row.peptide, row.allele): float(row.presentation_percentile)
        for row in scores.itertuples(index=False)
    }
    ev = build_ms_evidence_stats(hits, ["HLA-A*02:01"], score_lookup)
    tiers_by_pep = {pep: tier for (pep, _allele, tier) in ev}
    assert tiers_by_pep["COMPPEP01"] == "sample_allele_ms"
    assert tiers_by_pep["POOLPEP01"] == "unrestricted_ms"
    assert tiers_by_pep["PARTPEP01"] == "unrestricted_ms"

    # In vaccine_inputs.sample_affinity_support (allow_untyped=False):
    # pooled_or_over_diploid is excluded, while complete and partial_subset qualify.
    support_rows = sample_affinity_support(
        hits, scores, ["HLA-A*02:01"], cutoff=500.0, allow_untyped=False
    )
    assert set(support_rows["peptide"]) == {"COMPPEP01", "PARTPEP01"}


def test_predicted_restriction_re_deconvolution_in_spanning_and_vaccine_inputs():
    """Upstream predictor-assigned MHC restrictions (hitlist#1064) are surfaced and
    re-deconvolved with Tsarina's own predictor rather than trusted blindly."""
    from tsarina.mhc import is_predicted_restriction_row, restriction_evidence_source
    from tsarina.spanning import build_ms_evidence_stats, build_panel_candidates
    from tsarina.vaccine_inputs import sample_affinity_support

    # Curated monoallelic always overrides IEDB "Statistically inferred..." code.
    assert not is_predicted_restriction_row(
        {
            "is_monoallelic": True,
            "is_predicted_restriction": True,
            "mhc_restriction_evidence_code": "Statistically inferred by motif or alleles present",
        }
    )
    assert (
        restriction_evidence_source(
            {
                "is_monoallelic": False,
                "restriction_evidence": "unknown",
                "mhc_restriction_evidence_code": "Statistically inferred by motif or alleles present",
            }
        )
        == "predicted"
    )
    assert is_predicted_restriction_row(
        {
            "is_monoallelic": False,
            "restriction_evidence": "unknown",
            "mhc_restriction_evidence_code": "Statistically inferred by motif or alleles present",
        }
    )

    hits = pd.DataFrame(
        [
            # Upstream paper guessed HLA-A*02:01 with no sample genotype -> Tsarina
            # re-deconvolves across the panel and assigns HLA-B*07:02 (unrestricted_ms).
            {
                "peptide": "PREDONLY1",
                "mhc_restriction": "HLA-A*02:01",
                "mhc_allele_provenance": "exact",
                "mhc_allele_set": "",
                "is_monoallelic": False,
                "is_predicted_restriction": True,
                "restriction_evidence": "predicted",
                "mhc_restriction_evidence_code": "Statistically inferred by motif or alleles present",
                "src_cancer": True,
                "pmid": "201",
                "source": "iedb",
            },
            # Upstream paper guessed HLA-A*02:01 via evidence code alone, but full sample
            # genotype is known -> Tsarina re-deconvolves over sample_alleles to HLA-B*07:02.
            {
                "peptide": "PREDSAMP1",
                "mhc_restriction": "HLA-A*02:01",
                "mhc_allele_provenance": "curated_sample_typing",
                "mhc_allele_set": "HLA-A*02:01;HLA-B*07:02",
                "mhc_allele_set_completeness": "complete",
                "is_monoallelic": False,
                "restriction_evidence": "unknown",
                "mhc_restriction_evidence_code": "Statistically inferred by motif or alleles present",
                "src_cancer": True,
                "pmid": "202",
                "source": "iedb",
            },
            # Curated monoallelic stays monoallelic_ms even if IEDB evidence code is noisy.
            {
                "peptide": "MONOKEEP1",
                "mhc_restriction": "HLA-A*02:01",
                "mhc_allele_provenance": "exact",
                "mhc_allele_set": "HLA-A*02:01",
                "is_monoallelic": True,
                "mhc_restriction_evidence_code": "Statistically inferred by motif or alleles present",
                "src_cancer": True,
                "pmid": "203",
                "source": "iedb",
            },
        ]
    )
    # Tsarina's predictor says HLA-B*07:02 is clearly the best allele for PREDONLY1 & PREDSAMP1.
    scores = pd.DataFrame(
        [
            {
                "peptide": "PREDONLY1",
                "allele": "HLA-A*02:01",
                "presentation_percentile": 4.0,
                "presentation_score": 0.1,
                "affinity_nm": 2000.0,
            },
            {
                "peptide": "PREDONLY1",
                "allele": "HLA-B*07:02",
                "presentation_percentile": 0.1,
                "presentation_score": 0.95,
                "affinity_nm": 30.0,
            },
            {
                "peptide": "PREDSAMP1",
                "allele": "HLA-A*02:01",
                "presentation_percentile": 5.0,
                "presentation_score": 0.1,
                "affinity_nm": 2500.0,
            },
            {
                "peptide": "PREDSAMP1",
                "allele": "HLA-B*07:02",
                "presentation_percentile": 0.15,
                "presentation_score": 0.92,
                "affinity_nm": 45.0,
            },
            {
                "peptide": "MONOKEEP1",
                "allele": "HLA-A*02:01",
                "presentation_percentile": 0.2,
                "presentation_score": 0.9,
                "affinity_nm": 50.0,
            },
            {
                "peptide": "MONOKEEP1",
                "allele": "HLA-B*07:02",
                "presentation_percentile": 8.0,
                "presentation_score": 0.05,
                "affinity_nm": 5000.0,
            },
        ]
    )
    score_lookup = {
        (row.peptide, row.allele): float(row.presentation_percentile)
        for row in scores.itertuples(index=False)
    }
    ev = build_ms_evidence_stats(hits, ["HLA-A*02:01", "HLA-B*07:02"], score_lookup)

    assert ("PREDONLY1", None, "unrestricted_ms") in ev
    assert ("PREDONLY1", "HLA-A*02:01", "sample_allele_ms") not in ev
    assert ev[("PREDONLY1", None, "unrestricted_ms")]["ms_restriction_evidence"] == "predicted"
    assert ev[("PREDONLY1", None, "unrestricted_ms")]["ms_predicted_restriction_hit_count"] == 1

    # Verify build_panel_candidates admits HLA-B*07:02 (0.1% <= 0.5%) and rejects HLA-A*02:01 (4.0%).
    pep_df = pd.DataFrame(
        [
            {"peptide": "PREDONLY1", "gene_name": "PRAME", "length": 9},
            {"peptide": "PREDSAMP1", "gene_name": "PRAME", "length": 9},
            {"peptide": "MONOKEEP1", "gene_name": "PRAME", "length": 9},
        ]
    )
    cands = build_panel_candidates(
        scores=scores,
        pep_df=pep_df,
        allele_list=["HLA-A*02:01", "HLA-B*07:02"],
        evidence_stats=ev,
        cutoffs={
            "monoallelic_ms": 2.0,
            "sample_allele_ms": 1.0,
            "unrestricted_ms": 0.5,
            "predicted_only": 0.1,
        },
        include_predicted_only=False,
    )
    cand_pairs = set(zip(cands["peptide"], cands["allele"], cands["evidence_tier"]))
    assert cand_pairs == {
        ("PREDONLY1", "HLA-B*07:02", "unrestricted_ms"),
        ("PREDSAMP1", "HLA-B*07:02", "sample_allele_ms"),
        ("MONOKEEP1", "HLA-A*02:01", "monoallelic_ms"),
    }

    assert ("PREDSAMP1", "HLA-B*07:02", "sample_allele_ms") in ev
    assert (
        ev[("PREDSAMP1", "HLA-B*07:02", "sample_allele_ms")]["ms_predicted_restriction_hit_count"]
        == 1
    )
    assert ("MONOKEEP1", "HLA-A*02:01", "monoallelic_ms") in ev
    assert ev[("MONOKEEP1", "HLA-A*02:01", "monoallelic_ms")]["ms_restriction_evidence"] == (
        "monoallelic"
    )
    assert (
        ev[("MONOKEEP1", "HLA-A*02:01", "monoallelic_ms")]["ms_predicted_restriction_hit_count"]
        == 0
    )

    # vaccine_inputs.sample_affinity_support:
    # With allow_untyped=False, PREDONLY1 is excluded (paper's predicted allele is NOT trusted),
    # while PREDSAMP1 (re-scored to HLA-B*07:02 over its sample genotype) & MONOKEEP1 qualify.
    strict_sup = sample_affinity_support(
        hits, scores, ["HLA-A*02:01", "HLA-B*07:02"], cutoff=500.0, allow_untyped=False
    )
    assert set(zip(strict_sup["peptide"], strict_sup["allele"])) == {
        ("PREDSAMP1", "HLA-B*07:02"),
        ("MONOKEEP1", "HLA-A*02:01"),
    }
    assigns = strict_sup.attrs["ms_assignments"].set_index("peptide")
    assert bool(assigns.loc["PREDSAMP1", "is_predicted_restriction"]) is True
    assert assigns.loc["PREDSAMP1", "restriction_evidence"] == "predicted"
    assert "Statistically inferred" in assigns.loc["PREDSAMP1", "mhc_restriction_evidence_code"]

    # With allow_untyped=True, PREDONLY1 re-scores cleanly across the panel to HLA-B*07:02.
    untyped_sup = sample_affinity_support(
        hits, scores, ["HLA-A*02:01", "HLA-B*07:02"], cutoff=500.0, allow_untyped=True
    )
    assert ("PREDONLY1", "HLA-B*07:02") in set(zip(untyped_sup["peptide"], untyped_sup["allele"]))
    pred_row = untyped_sup[untyped_sup["peptide"] == "PREDONLY1"].iloc[0]
    assert pred_row["evidence_tier"] == "unrestricted_ms"

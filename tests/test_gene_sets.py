import pandas as pd
import pytest
from oncoref import cta as oncoref_cta
from oncoref import target_selection as oncoref_target_selection

import tsarina.gene_sets as gene_sets
from tsarina import (
    CTA_by_axes,
    CTA_evidence,
    CTA_excluded_gene_ids,
    CTA_excluded_gene_names,
    CTA_filtered_gene_ids,
    CTA_filtered_gene_names,
    CTA_gene_ids,
    CTA_gene_names,
    CTA_hpa_evidence,
    CTA_never_expressed_gene_ids,
    CTA_never_expressed_gene_names,
    CTA_placental_restricted_gene_ids,
    CTA_placental_restricted_gene_names,
    CTA_relaxed_reproductive_gene_ids,
    CTA_relaxed_reproductive_gene_names,
    CTA_selection,
    CTA_testis_restricted_gene_ids,
    CTA_testis_restricted_gene_names,
    CTA_unfiltered_gene_ids,
    CTA_unfiltered_gene_names,
    cta_symbol_for_alias,
)
from tsarina.loader import _local_ms_evidence


def test_foundational_cta_helpers_are_direct_oncoref_aliases():
    aliases = {
        "CTA_never_expressed_gene_names": "cta_never_expressed_gene_names",
        "CTA_never_expressed_gene_ids": "cta_never_expressed_gene_ids",
        "CTA_relaxed_reproductive_gene_names": "cta_relaxed_reproductive_gene_names",
        "CTA_relaxed_reproductive_gene_ids": "cta_relaxed_reproductive_gene_ids",
        "CTA_testis_restricted_gene_names": "cta_testis_restricted_gene_names",
        "CTA_testis_restricted_gene_ids": "cta_testis_restricted_gene_ids",
        "CTA_placental_restricted_gene_names": "cta_placental_restricted_gene_names",
        "CTA_placental_restricted_gene_ids": "cta_placental_restricted_gene_ids",
        "CTA_clinical_target_gene_names": "cta_clinical_target_gene_names",
        "CTA_clinical_target_gene_ids": "cta_clinical_target_gene_ids",
    }
    for tsarina_name, oncoref_name in aliases.items():
        assert getattr(gene_sets, tsarina_name) is getattr(oncoref_cta, oncoref_name)


def test_rebuilt_target_selection_governs_current_policy_with_historical_evidence_retained():
    # Under OncoRef >= 1.52.0 target_selection policy, MAGEC2 and clinically
    # cleared CTAG2 (LAGE-1a SLLMWITQC) are admitted as CTA while GAGE10 stays
    # held in Other:Review pending review.
    assert "MAGEC2" in CTA_gene_names()
    assert "CTAG2" in CTA_gene_names()
    assert "GAGE10" not in CTA_gene_names()
    assert "GAGE10" not in CTA_excluded_gene_names()
    ev = CTA_evidence().set_index("Symbol")
    assert ev.loc["GAGE10", "selection_classification"] == "Other:Review"
    assert ev.loc["CTAG2", "selection_classification"] == "CTA"
    assert ev.loc["CTAG2", "selection_clinical_clearance_scope"] == "epitope"
    assert "SLLMWITQC" in ev.loc["CTAG2", "selection_clinical_cleared_epitopes"]
    assert "ENST00000369585" in ev.loc["CTAG2", "selection_clinical_cleared_transcripts"]
    assert "ENST00000247306" in ev.loc["CTAG2", "selection_clinical_unverified_isoforms"]
    assert CTA_hpa_evidence is oncoref_cta.cta_evidence
    assert set(CTA_selection()["entity_id"]) == set(oncoref_target_selection.results()["entity_id"])
    assert set(CTA_selection()["policy_id"].unique()) == {oncoref_target_selection.POLICY_ID}


def test_current_membership_matches_every_upstream_member():
    selected = CTA_selection(species="human", category="CTA")
    assert CTA_gene_ids() == {gene for genes in selected.gene_ids for gene in genes}
    assert CTA_gene_names() == {
        (i["symbol"] or i["gene_id"]) for identities in selected.gene_identities for i in identities
    }
    assert CTA_filtered_gene_names() == CTA_gene_names()
    assert CTA_filtered_gene_ids() == CTA_gene_ids()
    unsafe = CTA_selection(category="Unsafe")
    assert CTA_excluded_gene_ids() == {gene for genes in unsafe.gene_ids for gene in genes}
    all_decisions = CTA_selection()
    assert CTA_unfiltered_gene_ids() == {gene for genes in all_decisions.gene_ids for gene in genes}
    assert CTA_never_expressed_gene_names() == oncoref_cta.cta_never_expressed_gene_names()
    assert CTA_never_expressed_gene_ids() == oncoref_cta.cta_never_expressed_gene_ids()


def test_evidence_preserves_current_provenance_and_historical_hpa_measurements():
    actual = CTA_evidence().set_index("Ensembl_Gene_ID")
    expected = CTA_hpa_evidence().set_index("Ensembl_Gene_ID")
    assert set(actual.index) == CTA_unfiltered_gene_ids()
    common = sorted(set(actual.index) & set(expected.index))
    columns = [c for c in expected if c != "Symbol"]
    pd.testing.assert_frame_equal(
        actual.loc[common, columns],
        expected.loc[common, columns],
        check_dtype=False,
        check_column_type=False,
    )
    for row in CTA_selection().itertuples(index=False):
        members = actual.loc[list(row.gene_ids)]
        for column in ("entity_id", "policy_id", "reference_id", "source_snapshot_id"):
            assert members["selection_" + column].eq(getattr(row, column)).all()
        if pd.isna(row.category):
            assert members.selection_category.isna().all()
        else:
            assert members.selection_category.eq(row.category).all()


def test_new_selected_members_missing_hpa_are_preserved_as_unmeasured():
    old_ids = set(CTA_hpa_evidence().Ensembl_Gene_ID)
    new_ids = CTA_gene_ids() - old_ids
    assert new_ids
    rows = CTA_evidence().set_index("Ensembl_Gene_ID").loc[sorted(new_ids)]
    assert rows.is_current_cta.all()
    assert rows.rna_max_ntpm.isna().all()
    assert rows.restriction_confidence.eq("NO_DATA").all()
    assert rows.passes_filters.isna().all()
    assert new_ids <= CTA_by_axes(column="Ensembl_Gene_ID")


def test_tsarina_overlay_does_not_redefine_hpa_flags():
    actual = CTA_evidence()
    assert actual["filtered"].equals(actual["passes_filters"])
    assert not any(column.startswith("ms_") and "count" in column for column in actual)


def test_ms_overlay_is_gene_evidence_not_a_second_cta_definition():
    overlay = _local_ms_evidence()
    assert list(overlay.columns) == [
        "Ensembl_Gene_ID",
        "ms_restriction",
        "ms_healthy_somatic_tissues",
        "ms_pmids",
    ]
    assert overlay["Ensembl_Gene_ID"].is_unique
    assert not {
        "Symbol",
        "passes_filters",
        "never_expressed",
        "specificity_action",
        "specificity_status",
    } & set(overlay.columns)
    assert (
        overlay["ms_restriction"].ne("NO_MS_DATA")
        | overlay["ms_healthy_somatic_tissues"].ne("")
        | overlay["ms_pmids"].ne("")
    ).all()


def test_overlay_records_export_digests_without_local_paths(tmp_path, monkeypatch):
    import json
    import runpy
    from pathlib import Path

    script = Path(__file__).resolve().parents[1] / "scripts/regenerate_gene_ms_safety_evidence.py"
    provenance = runpy.run_path(str(script))["corpus_provenance"]
    meta = {
        "sources": {
            "iedb": {"path": "/local/export", "size": 23},
            "cedar": {"size": 17, "sha256": "old-format"},
        },
        "provenance": {
            "sources": {
                "iedb": {"path": "/local/export", "size_bytes": 23, "sha256": "receipt"},
                "unrelated": {"sha256": "extra"},
            }
        },
    }
    (tmp_path / "observations_meta.json").write_text(json.dumps(meta))
    monkeypatch.setattr("hitlist.observations.observations_path", lambda: tmp_path / "obs.parquet")
    monkeypatch.delenv("TSARINA_EVIDENCE_PACKAGE", raising=False)
    monkeypatch.delenv("HITLIST_EVIDENCE_PACKAGE", raising=False)
    assert provenance()["raw_exports"] == {
        "iedb": {"size": 23, "sha256": "receipt"},
        "cedar": {"size": 17, "sha256": "old-format"},
    }


def test_ms_overlay_was_computed_for_the_installed_selection():
    from tsarina.cta_selection import selection_provenance
    from tsarina.loader import ms_evidence_provenance

    meta = ms_evidence_provenance()
    installed = selection_provenance()
    keys = ("cta_selection_policy_ids", "cta_selection_source_snapshot_ids")
    if any(meta[key] != installed[key] for key in keys):
        pytest.skip(
            "MS overlay predates the installed OncoRef selection; members admitted since "
            "read NO_MS_DATA unsearched. Run scripts/regenerate_gene_ms_safety_evidence.py."
        )
    counts = meta["counts"]
    assert counts["member_genes"] == len(CTA_gene_ids())
    if "candidate_genes" in counts:
        from tsarina import CTA_target_candidate_gene_ids

        assert counts["candidate_genes"] == len(CTA_target_candidate_gene_ids())
    overlay = _local_ms_evidence()
    observed = overlay.loc[overlay["Ensembl_Gene_ID"].isin(CTA_gene_ids())]
    assert len(observed) == counts["member_genes_observed"]
    assert len(overlay) - len(observed) == counts["non_member_genes_observed"]


def test_non_cta_ms_evidence_does_not_expand_oncoref_cta_universe():
    # H1-6 retains generic safety evidence, but oncoref's histone-family rule
    # excludes it from the CTA universe. The left join must not reintroduce it.
    overlay = _local_ms_evidence().set_index("Ensembl_Gene_ID")
    assert overlay.loc["ENSG00000187475", "ms_restriction"] == "RECURRENT_HEALTHY"
    assert "H1-6" not in CTA_gene_names()
    row = CTA_evidence().set_index("Ensembl_Gene_ID").loc["ENSG00000187475"]
    assert row["ms_restriction"] == "RECURRENT_HEALTHY"
    assert not row["is_current_cta"]


def test_missing_ms_overlay_rows_receive_explicit_defaults():
    df = CTA_evidence()
    missing = df.loc[~df["Ensembl_Gene_ID"].isin(_local_ms_evidence()["Ensembl_Gene_ID"])]
    assert missing["is_current_cta"].any()
    assert missing["ms_restriction"].eq("NO_MS_DATA").all()
    assert missing["ms_healthy_somatic_tissues"].eq("").all()
    assert missing["ms_pmids"].eq("").all()


@pytest.mark.parametrize(
    "symbol, tissues, reliability",
    [
        ("CGB2", "placenta; testis", "Supported"),
        ("CGB3", "placenta; testis", "Enhanced"),
        ("CGB5", "placenta; testis", "Supported"),
        ("CGB7", "placenta; testis", "Supported"),
        ("PSG4", "placenta; testis", "Supported"),
        ("PSG6", "placenta; testis", "Supported"),
        ("PSG7", "placenta; testis", "Supported"),
        ("CT45A5", "testis", "Supported"),
        ("CSH1", "pituitary gland; placenta", "Enhanced"),
        ("GAGE10", "testis", "Supported"),
    ],
)
def test_historical_rna_only_additions_retain_hpa_v23_ihc(symbol, tissues, reliability):
    # #130: RNA-only additions once replaced these real HPA v23 IHC calls
    # with "no data". Verified against normal_tissue, independently of the
    # oncoref evidence frame. This is evidence availability, not CTA admission.
    row = CTA_evidence().set_index("Symbol").loc[symbol]
    assert row["protein_strict_expression"] == tissues
    assert row["protein_reliability"] == reliability
    assert not row["never_expressed"]


@pytest.mark.parametrize(
    "symbol, gene_id, protein_restriction, category, excluded",
    [
        ("SUN5", "ENSG00000167098", "TESTIS", "Reproductive Antigen only", False),
        ("SUN3", "ENSG00000164744", "SOMATIC", "Unsafe", True),
    ],
)
def test_sun_candidates_preserve_discordant_rna_and_protein_evidence(
    symbol, gene_id, protein_restriction, category, excluded
):
    row = CTA_evidence().set_index("Symbol").loc[symbol]
    assert row["Ensembl_Gene_ID"] == gene_id
    assert row["rna_restriction"] == "TESTIS"
    assert row["protein_restriction"] == protein_restriction
    assert row["selection_category"] == category
    assert symbol in CTA_unfiltered_gene_names()
    assert (symbol in CTA_excluded_gene_names()) == excluded
    assert symbol not in CTA_gene_names()


@pytest.mark.parametrize("symbol", ["SUN1", "SUN2", "SPAG4"])
def test_somatic_sun_members_are_not_default_ctas(symbol):
    # A SUN-family name or CT registry designation does not establish
    # reproductive restriction (SPAG4/SUN4 has substantial human pancreas RNA).
    assert symbol not in CTA_gene_names()


def test_csh1_exclusion_is_oncoref_owned():
    row = CTA_evidence().set_index("Symbol").loc["CSH1"]
    upstream = oncoref_cta.cta_evidence().set_index("Symbol").loc["CSH1"]
    assert row["specificity_action"] == upstream["specificity_action"] == "exclude_default"
    assert "CSH1" in CTA_excluded_gene_names()
    assert "CSH1" not in CTA_filtered_gene_names()


def test_hpa_axis_helpers_match_oncoref():
    assert CTA_testis_restricted_gene_names() == oncoref_cta.cta_testis_restricted_gene_names()
    assert CTA_testis_restricted_gene_ids() == oncoref_cta.cta_testis_restricted_gene_ids()
    assert (
        CTA_placental_restricted_gene_names() == oncoref_cta.cta_placental_restricted_gene_names()
    )
    assert CTA_placental_restricted_gene_ids() == oncoref_cta.cta_placental_restricted_gene_ids()
    assert (
        CTA_relaxed_reproductive_gene_names() == oncoref_cta.cta_relaxed_reproductive_gene_names()
    )
    assert CTA_relaxed_reproductive_gene_ids() == oncoref_cta.cta_relaxed_reproductive_gene_ids()


def test_by_axes_matches_oncoref_for_hpa_filters():
    cases = [
        {"restriction": "TESTIS"},
        {"protein_restriction": "TESTIS"},
        {"rna_restriction_level": "STRICT"},
        {"restriction": "TESTIS", "rna_restriction_level": "STRICT"},
        {"restriction_confidence": "HIGH"},
        {"restriction": "TESTIS", "column": "Ensembl_Gene_ID"},
    ]
    for kwargs in cases:
        column = kwargs.get("column", "Symbol")
        evidence = CTA_evidence()
        subset = evidence[evidence.is_current_cta]
        for axis, value in kwargs.items():
            if axis != "column":
                subset = subset[subset[axis].eq(value)]
        assert CTA_by_axes(**kwargs) == set(subset[column])


def test_by_axes_adds_explicit_ms_filter_without_changing_membership():
    cancer_only = CTA_by_axes(ms_restriction="CANCER_ONLY")
    recurrent_healthy = CTA_by_axes(ms_restriction="RECURRENT_HEALTHY")
    assert cancer_only
    assert recurrent_healthy
    assert cancer_only <= CTA_filtered_gene_names()
    assert recurrent_healthy <= CTA_filtered_gene_names()


def test_by_axes_unfiltered_still_uses_oncoref_universe():
    all_restrictions = {"TESTIS", "PLACENTAL", "REPRODUCTIVE", "SOMATIC", "NO_DATA"}
    assert (
        CTA_by_axes(restriction=all_restrictions, filtered_only=False)
        == CTA_unfiltered_gene_names()
    )


def test_alias_resolution_is_oncoref_owned():
    assert cta_symbol_for_alias("NY-ESO-1") == "CTAG1B"
    assert cta_symbol_for_alias("CT12.2") == "XAGE2"
    assert cta_symbol_for_alias("not-a-gene") is None

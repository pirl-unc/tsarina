"""Tests for oncoref.antigens adoption, cautions, AA21 near-self, and lazy legacy imports (#285)."""

from __future__ import annotations

import sys

import pandas as pd
import pytest
from oncoref import antigens as oncoref_antigens

import tsarina
from tsarina import (
    CTA_ORIGIN_CODES,
    CTA_gene_ids,
    CTA_gene_names,
    CTA_origin_summary,
    CTA_pediatric_cautions,
    CTA_selection,
    CTA_sensory_niche_cautions,
    annotate_cta_safety_caveats,
    cta_symbol_for_alias,
    screen_near_self_1mm,
)
from tsarina.cta_selection import selection_gene_table
from tsarina.personalize import _cta_flag_rationale


def test_top_level_exports_antigens_origin_and_caution_helpers():
    assert tsarina.CTA_ORIGIN_CODES == oncoref_antigens.CTA_ORIGIN_CODES
    assert CTA_ORIGIN_CODES == oncoref_antigens.CTA_ORIGIN_CODES
    assert tsarina.CTA_origin_summary is CTA_origin_summary
    assert tsarina.CTA_pediatric_cautions is CTA_pediatric_cautions
    assert tsarina.CTA_sensory_niche_cautions is CTA_sensory_niche_cautions


@pytest.mark.parametrize("species", ["human", "dog", "canis_familiaris", "mouse"])
def test_cta_selection_includes_antigens_annotations_and_species_parity(species: str):
    df = CTA_selection(category="CTA", species=species)
    assert not df.empty
    for col in (
        "pediatric_caution",
        "pediatric_caution_niche",
        "niche_caution",
        "niche_caution_compartment",
    ):
        assert col in df.columns, f"missing {col} for {species}"

    annotated = CTA_selection(category="CTA", species=species, include_annotations=True)
    for col in (
        "cta_origin_code",
        "dominant_origin_class",
        "reproductive_origin_classes",
        "pediatric_caution",
        "niche_caution",
    ):
        assert col in annotated.columns, f"missing {col} for {species}"

    summary = CTA_origin_summary(species=species)
    assert not summary.empty
    assert {"cta_origin_code", "dominant_origin_class", "n_proteins"} <= set(summary.columns)

    ped = CTA_pediatric_cautions(species=species)
    niche = CTA_sensory_niche_cautions(species=species)
    if species == "human":
        assert {"AMELX", "AMELY"} <= set(ped["protein_group_label"])
        assert {"DBX1", "ADAD1", "CCDC195"} <= set(niche["protein_group_label"])
    elif species in ("dog", "canis_familiaris"):
        assert {"LIN28A", "IGF2BP1"} <= set(ped["protein_group_label"])
        assert "TECTA" in set(niche["protein_group_label"])


def test_cta_selection_origin_and_exclude_origin_match_oncoref_antigens():
    placenta = CTA_selection(category="CTA", origin="placenta")
    expected_placenta = oncoref_antigens.table("CTA", species="human", origin="placenta")
    assert set(placenta["entity_id"]) == set(expected_placenta["entity_id"])
    assert "PLAC1" in set(placenta["label"])
    assert "NY-ESO-1" in set(placenta["label"])

    no_organ = CTA_selection(category="CTA", exclude_origin="CTA-O")
    expected_no_organ = oncoref_antigens.table("CTA", species="human", exclude_origin="CTA-O")
    assert set(no_organ["entity_id"]) == set(expected_no_organ["entity_id"])
    assert "CSN2" not in set(no_organ["label"])
    assert "MAGEA4" in set(no_organ["label"])

    dog_germline = CTA_selection(category="CTA", species="canis_familiaris", origin="germline")
    expected_dog_germline = oncoref_antigens.table("CTA", species="dog", origin="germline")
    assert set(dog_germline["entity_id"]) == set(expected_dog_germline["entity_id"])


def test_selection_gene_table_projects_caution_columns():
    frame = selection_gene_table().set_index("Symbol")
    assert frame.loc["AMELX", "selection_pediatric_caution"]
    assert frame.loc["AMELX", "selection_pediatric_caution_niche"] == "developing_tooth_enamel"
    assert frame.loc["DBX1", "selection_niche_caution"]
    assert (
        frame.loc["DBX1", "selection_niche_caution_compartment"]
        == "brainstem_prebotzinger_respiratory_neurons"
    )
    assert not frame.loc["MAGEA4", "selection_pediatric_caution"]
    assert not frame.loc["MAGEA4", "selection_niche_caution"]


def test_annotate_cta_safety_caveats_surfaces_pediatric_and_sensory_niche_cautions():
    human_df = pd.DataFrame(
        [
            {"source": "DBX1", "peptide": "AAAAAAAAA", "category": "cta"},
            {"source": "ADAD1", "peptide": "BBBBBBBBB", "category": "cta"},
            {"source": "AMELX", "peptide": "CCCCCCCCC", "category": "cta"},
            {"source": "MAGEA4", "peptide": "GVYDGREHTV", "category": "cta"},
        ]
    )
    human_out = annotate_cta_safety_caveats(human_df, species="human")
    assert (
        "sensory/CNS niche caution (brainstem_prebotzinger_respiratory_neurons)"
        in human_out.loc[0, "cta_safety_note"]
    )
    assert "sensory/CNS niche caution (inner_ear_hair_cells)" in human_out.loc[1, "cta_safety_note"]
    assert "pediatric caution (developing_tooth_enamel)" in human_out.loc[2, "cta_safety_note"]
    assert human_out.loc[3, "cta_safety_note"] == ""

    dog_df = pd.DataFrame(
        [
            {"source": "LIN28A", "peptide": "AAAAAAAAA", "category": "cta"},
            {"source": "IGF2BP1", "peptide": "BBBBBBBBB", "category": "cta"},
            {"source": "TECTA", "peptide": "CCCCCCCCC", "category": "cta"},
        ]
    )
    dog_out = annotate_cta_safety_caveats(dog_df, species="canis_familiaris")
    assert "pediatric caution (juvenile_developing_tissues)" in dog_out.loc[0, "cta_safety_note"]
    assert "pediatric caution (juvenile_developing_tissues)" in dog_out.loc[1, "cta_safety_note"]
    assert (
        "sensory/CNS niche caution (inner_ear_tectorial_membrane)"
        in dog_out.loc[2, "cta_safety_note"]
    )


def test_screen_near_self_1mm_handles_aa21_selenocysteine_records():
    bg = {
        "SELENO_BG": "XXXXSLLMWITQUXXXX",  # 1-mm from SLLMWITQC (C->U)
        "STD_BG": "XXXXKVAELVHFLXXXX",  # 1-mm from KVAELVHFU (L->U)
    }
    res = screen_near_self_1mm(["SLLMWITQC", "KVAELVHFU"], background_proteins=bg).set_index(
        "peptide"
    )
    assert res.loc["SLLMWITQC", "near_self_1mm_count"] == 1
    assert res.loc["SLLMWITQC", "near_self_1mm_genes"] == "SELENO_BG"
    assert res.loc["SLLMWITQC", "near_self_1mm_peptides"] == "SLLMWITQU"

    assert res.loc["KVAELVHFU", "near_self_1mm_count"] == 1
    assert res.loc["KVAELVHFU", "near_self_1mm_genes"] == "STD_BG"
    assert res.loc["KVAELVHFU", "near_self_1mm_peptides"] == "KVAELVHFL"


def test_alias_resolution_uses_oncoref_antigens_curated_aliases():
    assert cta_symbol_for_alias("NY-ESO-1") == "CTAG1B"
    assert cta_symbol_for_alias("ESO1") == "CTAG1B"
    assert cta_symbol_for_alias("LAGE-1a") == "CTAG2"
    assert cta_symbol_for_alias("MAGE-A4") == "MAGEA4"
    assert cta_symbol_for_alias("CT12.2") == "XAGE2"
    assert cta_symbol_for_alias("not-a-gene") is None
    assert cta_symbol_for_alias("") is None


def test_modern_workflows_succeed_when_legacy_oncoref_cta_is_unavailable(monkeypatch):
    monkeypatch.setitem(sys.modules, "oncoref.cta", None)
    monkeypatch.setitem(sys.modules, "oncoref._legacy.cta", None)

    assert CTA_gene_ids()
    assert CTA_gene_names()
    assert not CTA_selection(category="CTA").empty
    assert cta_symbol_for_alias("NY-ESO-1") == "CTAG1B"
    assert cta_symbol_for_alias("LAGE-1a") == "CTAG2"
    out = annotate_cta_safety_caveats(
        pd.DataFrame([{"source": "DBX1", "peptide": "AAAAAAAAA", "category": "cta"}])
    )
    assert "niche caution" in out.loc[0, "cta_safety_note"]
    rationale = _cta_flag_rationale({"MAGEA4": 50.0, "TP53": 50.0, "NOT_A_REAL_GENE": 10.0})
    assert "current OncoRef category" in rationale["MAGEA4"]
    assert "current OncoRef category" in rationale["TP53"]
    assert "no curated rationale" in rationale["NOT_A_REAL_GENE"]

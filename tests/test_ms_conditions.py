"""Tests for Hitlist 2.150.0 perturbation/control/profiling MS condition integration."""

from __future__ import annotations

import pandas as pd
import pytest

import tsarina
from tsarina.ms_attribution import attribute_ms_evidence, summarize_ms_attribution
from tsarina.ms_conditions import (
    CONDITION_PROVENANCE_COLUMNS,
    VALID_CONDITION_SCOPES,
    enrich_ms_conditions,
    filter_ms_conditions,
)
from tsarina.ms_evidence import cta_healthy_tissue_ms_hits, load_public_ms_hits
from tsarina.tiers import aggregate_gene_ms_safety


def test_top_level_exports_ms_conditions_helpers():
    assert tsarina.VALID_CONDITION_SCOPES == VALID_CONDITION_SCOPES
    assert tsarina.enrich_ms_conditions is enrich_ms_conditions
    assert tsarina.filter_ms_conditions is filter_ms_conditions


def test_hitlist_1294_ilca_rescue_control_guardrail():
    """Ilca PMID 30484775 reference arm has BOTH rescue intervention AND control role."""
    from hitlist.perturbation_schema import extract_structured_perturbation_contrasts

    contrasts = extract_structured_perturbation_contrasts(include_unprofiled=True)
    ilca = contrasts[
        (contrasts["pmid"].astype(str) == "30484775")
        & (contrasts["intervention_type"] == "rescue")
        & (contrasts["is_control_arm"].astype(bool))
    ]
    assert not ilca.empty, "Expected Ilca rescue+control arm in Hitlist 2.150.0 registry"
    arm_label = str(ilca.iloc[0]["sample_label"])

    obs = pd.DataFrame(
        {
            "peptide": ["ILCAPEPAA"],
            "pmid": ["30484775"],
            "attributed_sample_label": [arm_label],
            "mhc_restriction": ["HLA-A*02:01"],
            "is_ms_observation": [True],
            "ms_outcome_status": ["positive_result"],
            "assay_modality": ["ms"],
        }
    )
    enriched = enrich_ms_conditions(obs)
    row = enriched.iloc[0]
    assert row["arm_condition_linkage"] == "direct_arm"
    assert row["intervention_type"] == "rescue"
    assert bool(row["is_control_arm"]) is True
    assert row["control_role"] == "positive"
    assert bool(row["is_perturbed_arm"]) is True
    # Comparator control with active rescue MUST NOT be treated as unperturbed baseline.
    assert bool(row["is_unperturbed_control_arm"]) is False

    kept_unpert, rej_unpert = filter_ms_conditions(
        obs, condition_scope="unperturbed_control_only", return_rejected=True
    )
    assert kept_unpert.empty
    assert list(rej_unpert["rejection_reason"]) == ["not_verified_unperturbed_control"]

    kept_no_pert, rej_no_pert = filter_ms_conditions(
        obs, condition_scope="exclude_perturbed", return_rejected=True
    )
    assert kept_no_pert.empty
    assert list(rej_no_pert["rejection_reason"]) == ["perturbed_ms_arm"]


def test_hitlist_1294_pmid_39475096_vehicle_vs_stimulated_and_ambiguous():
    """PMID 39475096 distinguishes vehicle control from stimulated arms, flags exogenous pulsing, and never guesses unlinked."""
    from hitlist.perturbation_schema import extract_structured_perturbation_contrasts

    contrasts = extract_structured_perturbation_contrasts(include_unprofiled=True)
    sub = contrasts[contrasts["pmid"].astype(str) == "39475096"]
    veh_label = str(sub[sub["intervention_type"] == "unperturbed_control"].iloc[0]["sample_label"])
    stim_label = str(sub[sub["intervention_type"] == "stimulation"].iloc[0]["sample_label"])

    obs = pd.DataFrame(
        {
            "peptide": ["VEHPEPAAA", "STIMPEPAA", "UNLINKPEP"],
            "pmid": ["39475096", "39475096", "39475096"],
            "attributed_sample_label": [veh_label, stim_label, ""],
            "mhc_restriction": ["HLA-A*02:01", "HLA-A*02:01", "HLA-A*02:01"],
            "is_ms_observation": [True, True, True],
            "ms_outcome_status": ["positive_result", "positive_result", "positive_result"],
            "assay_modality": ["ms", "ms", "ms"],
        }
    )
    enriched = enrich_ms_conditions(obs).set_index("peptide")

    # Vehicle arm is unperturbed_control + is_control_arm=True, AND PMID 39475096 is
    # an H. pylori lysate exogenous_pulsed experiment so arm-level expression mode propagates.
    assert enriched.loc["VEHPEPAAA", "arm_condition_linkage"] == "direct_arm"
    assert enriched.loc["VEHPEPAAA", "intervention_type"] == "unperturbed_control"
    assert bool(enriched.loc["VEHPEPAAA", "is_control_arm"]) is True
    assert bool(enriched.loc["VEHPEPAAA", "is_perturbed_arm"]) is False
    assert enriched.loc["VEHPEPAAA", "antigen_expression_mode"] == "exogenous_pulsed"
    assert bool(enriched.loc["VEHPEPAAA", "is_engineered_antigen"]) is True
    assert bool(enriched.loc["VEHPEPAAA", "is_unperturbed_control_arm"]) is False

    assert enriched.loc["STIMPEPAA", "arm_condition_linkage"] == "direct_arm"
    assert enriched.loc["STIMPEPAA", "intervention_type"] == "stimulation"
    assert bool(enriched.loc["STIMPEPAA", "is_control_arm"]) is False
    assert bool(enriched.loc["STIMPEPAA", "is_perturbed_arm"]) is True
    assert bool(enriched.loc["STIMPEPAA", "is_unperturbed_control_arm"]) is False

    # Unlinked row in a heterogeneous contrast study must stay ambiguous, never baseline.
    assert enriched.loc["UNLINKPEP", "arm_condition_linkage"] == "multi_arm_ambiguous"
    assert enriched.loc["UNLINKPEP", "intervention_type"] == ""
    assert pd.isna(enriched.loc["UNLINKPEP", "is_control_arm"])
    assert bool(enriched.loc["UNLINKPEP", "study_has_perturbed_arms"]) is True
    assert bool(enriched.loc["UNLINKPEP", "is_unperturbed_control_arm"]) is False

    kept_endo, rej_endo = filter_ms_conditions(
        obs, condition_scope="endogenous_only", return_rejected=True
    )
    assert list(kept_endo["peptide"]) == ["UNLINKPEP"]
    assert set(rej_endo["rejection_reason"]) == {"exogenous_pulsed_antigen"}


def test_hitlist_1294_endogenous_contrast_unperturbed_vs_perturbed():
    """Endogenous multi-arm contrast study admits only verified unperturbed control under strictest scope."""
    from hitlist.perturbation_schema import extract_structured_perturbation_contrasts

    contrasts = extract_structured_perturbation_contrasts(include_unprofiled=True)
    # Find a curated multi-arm study with an endogenous/unknown unperturbed_control arm and a perturbed arm.
    non_eng_ctrl = contrasts[
        (contrasts["intervention_type"] == "unperturbed_control")
        & (contrasts["is_control_arm"].astype(bool))
        & (contrasts["antigen_expression_mode"].isin(["unknown", "endogenous", ""]))
        & (contrasts["profiled"] != "false")
    ]
    pert = contrasts[contrasts["intervention_type"].isin(["cytokine", "small_molecule_drug"])]
    shared_pmids = sorted(set(non_eng_ctrl["pmid"].astype(str)) & set(pert["pmid"].astype(str)))
    assert shared_pmids, "Expected endogenous unperturbed-vs-perturbed contrast study in registry"
    pmid = shared_pmids[0]
    ctrl_label = str(non_eng_ctrl[non_eng_ctrl["pmid"].astype(str) == pmid].iloc[0]["sample_label"])
    pert_label = str(pert[pert["pmid"].astype(str) == pmid].iloc[0]["sample_label"])

    obs = pd.DataFrame(
        {
            "peptide": ["CTRLPEPAA", "PERTPEPAA", "UNLINKPEP"],
            "pmid": [pmid, pmid, pmid],
            "attributed_sample_label": [ctrl_label, pert_label, ""],
        }
    )
    enriched = enrich_ms_conditions(obs).set_index("peptide")
    assert bool(enriched.loc["CTRLPEPAA", "is_unperturbed_control_arm"]) is True
    assert bool(enriched.loc["PERTPEPAA", "is_perturbed_arm"]) is True
    assert enriched.loc["UNLINKPEP", "arm_condition_linkage"] == "multi_arm_ambiguous"

    kept_no_pert = filter_ms_conditions(obs, condition_scope="exclude_perturbed")
    assert set(kept_no_pert["peptide"]) == {"CTRLPEPAA", "UNLINKPEP"}

    kept_strict = filter_ms_conditions(obs, condition_scope="unperturbed_control_only")
    assert list(kept_strict["peptide"]) == ["CTRLPEPAA"]


def test_hitlist_1294_pmid_37301199_transfected_role_free_not_baseline():
    """PMID 37301199 transfected arms resolve to transfection, never unperturbed_control."""
    from hitlist.perturbation_schema import extract_structured_perturbation_contrasts

    contrasts = extract_structured_perturbation_contrasts(include_unprofiled=True)
    sub = contrasts[contrasts["pmid"].astype(str) == "37301199"]
    assert not sub.empty
    label = str(sub.iloc[0]["sample_label"])

    obs = pd.DataFrame(
        {
            "peptide": ["DMTRANSAA"],
            "pmid": ["37301199"],
            "attributed_sample_label": [label],
        }
    )
    enriched = enrich_ms_conditions(obs)
    assert enriched.loc[0, "intervention_type"] == "transfection"
    assert bool(enriched.loc[0, "is_control_arm"]) is False
    assert bool(enriched.loc[0, "is_perturbed_arm"]) is True
    assert bool(enriched.loc[0, "is_unperturbed_control_arm"]) is False


def test_unprofiled_arms_always_excluded_and_missing_distinguished_from_false():
    """profiled=='false' is excluded across all scopes; missing '' is retained."""
    from hitlist.perturbation_schema import extract_structured_perturbation_contrasts

    contrasts = extract_structured_perturbation_contrasts(include_unprofiled=True)
    unprof = contrasts[contrasts["profiled"] == "false"]
    assert not unprof.empty, "Expected explicitly unprofiled arms in Hitlist 2.150.0 registry"
    unprof_pmid = str(unprof.iloc[0]["pmid"])
    unprof_label = str(unprof.iloc[0]["sample_label"])

    obs = pd.DataFrame(
        {
            "peptide": ["UNPROF_REG", "UNPROF_NAT", "BLANK_PROF", "TRUE_PROF"],
            "pmid": [unprof_pmid, "99999991", "99999992", "99999993"],
            "attributed_sample_label": [unprof_label, "", "", ""],
            "profiled": ["", "false", "", "true"],
        }
    )
    kept, rejected = filter_ms_conditions(obs, condition_scope="all", return_rejected=True)
    assert set(kept["peptide"]) == {"BLANK_PROF", "TRUE_PROF"}
    assert set(rejected["peptide"]) == {"UNPROF_REG", "UNPROF_NAT"}
    assert set(rejected["rejection_reason"]) == {"unprofiled_arm"}
    assert kept.set_index("peptide").loc["BLANK_PROF", "arm_profiled"] == ""
    assert kept.set_index("peptide").loc["TRUE_PROF", "arm_profiled"] == "true"


def test_homogeneous_multi_arm_vs_single_arm_linkage():
    """Homogeneous multi-arm PMIDs propagate shared status; unregistered PMIDs stay unregistered."""
    # PMID 31154438 has 5 unperturbed_control arms; unregistered 999999999 has none.
    obs = pd.DataFrame(
        {
            "peptide": ["HOMOGPEP1", "UNREGPEP1"],
            "pmid": ["31154438", "999999999"],
            "attributed_sample_label": ["50-003", ""],
        }
    )
    enriched = enrich_ms_conditions(obs).set_index("peptide")
    assert enriched.loc["HOMOGPEP1", "arm_condition_linkage"] == "homogeneous_multi_arm_study"
    assert enriched.loc["HOMOGPEP1", "intervention_type"] == "unperturbed_control"
    assert bool(enriched.loc["HOMOGPEP1", "is_unperturbed_control_arm"]) is True

    assert enriched.loc["UNREGPEP1", "arm_condition_linkage"] == "unregistered_study"
    assert enriched.loc["UNREGPEP1", "intervention_type"] == ""
    assert pd.isna(enriched.loc["UNREGPEP1", "is_control_arm"])


def test_native_columns_take_precedence_over_registry():
    """Explicit native condition columns are preserved verbatim without registry clobbering."""
    obs = pd.DataFrame(
        {
            "peptide": ["NATIVEPEP"],
            "pmid": ["39475096"],
            "arm_id": ["custom_arm"],
            "intervention_type": ["cytokine"],
            "is_control_arm": [False],
            "control_role": [""],
            "arm_profiled": ["true"],
            "antigen_expression_mode": ["endogenous"],
        }
    )
    enriched = enrich_ms_conditions(obs)
    row = enriched.iloc[0]
    assert row["arm_condition_linkage"] == "native"
    assert row["arm_id"] == "custom_arm"
    assert row["intervention_type"] == "cytokine"
    assert bool(row["is_control_arm"]) is False
    assert bool(row["is_perturbed_arm"]) is True
    assert bool(row["is_engineered_antigen"]) is False


def test_invalid_condition_scope_raises():
    obs = pd.DataFrame({"peptide": ["AAA"]})
    with pytest.raises(ValueError, match="Invalid condition_scope"):
        filter_ms_conditions(obs, condition_scope="bogus_scope")


def test_cta_healthy_tissue_ms_hits_excludes_exogenous_pulsed_by_default(monkeypatch):
    """MAGEA4 KEVDPASNTY exogenous_pulsed blood artifact is excluded by default, opt-in via flag."""
    import tsarina.indexing

    rows = pd.DataFrame(
        {
            "peptide": ["HEARTPEP", "KEVDPASNTY", "INFECTPEP", "UNPROFPEP"],
            "mhc_restriction": ["HLA-B*49:01", "HLA-B*44:03", "HLA-A*02:01", "HLA-A*02:01"],
            "mhc_allele_set": ["HLA-B*49:01", "HLA-B*44:03", "HLA-A*02:01", "HLA-A*02:01"],
            "mhc_allele_provenance": ["exact", "exact", "exact", "exact"],
            "pmid": ["33858848", "38920720", "99999911", "99999912"],
            "source_tissue": ["Heart", "Blood", "Lung", "Liver"],
            "cell_name": ["", "", "", ""],
            "src_healthy_tissue": [True, True, True, True],
            "antigen_expression_mode": ["unknown", "exogenous_pulsed", "endogenous", "endogenous"],
            "intervention_type": ["unperturbed_control", "", "infection", "unperturbed_control"],
            "is_control_arm": [True, pd.NA, False, True],
            "arm_profiled": ["true", "", "true", "false"],
        }
    )
    monkeypatch.setattr(tsarina.indexing, "load_ms_evidence", lambda **kw: rows, raising=True)

    # Default: excludes exogenous_pulsed and unprofiled, RETAINS physiological infection hit!
    default_out = cta_healthy_tissue_ms_hits("MAGEA4")
    assert list(default_out["peptide"]) == ["HEARTPEP", "INFECTPEP"]
    assert list(default_out["intervention_type"]) == ["unperturbed_control", "infection"]
    assert list(default_out["vital_organ"]) == [True, True]

    # Opt-in include_engineered=True restores exogenous_pulsed (still drops unprofiled).
    with_eng = cta_healthy_tissue_ms_hits("MAGEA4", include_engineered=True)
    assert list(with_eng["peptide"]) == ["HEARTPEP", "KEVDPASNTY", "INFECTPEP"]
    assert with_eng.set_index("peptide").loc["KEVDPASNTY", "antigen_expression_mode"] == (
        "exogenous_pulsed"
    )


def test_aggregate_gene_ms_safety_excludes_engineered_and_flags_perturbed_cancer():
    """Safety aggregation drops exogenous/transgene artifacts, retains inflamed healthy, flags cancer-only perturbed."""
    hits = pd.DataFrame(
        {
            "peptide": [
                "PULSED_BLOOD",
                "CANCER_CLEAN",
                "OVEREXP_ONLY",
                "PERT_CANCER",
                "INFLAMED_LUNG",
            ],
            "src_cancer": [False, True, False, True, False],
            "src_healthy_tissue": [True, False, False, False, True],
            "src_healthy_reproductive": [False, False, False, False, False],
            "src_healthy_thymus": [False, False, False, False, False],
            "source_tissue": ["blood", "melanoma", "blood", "glioblastoma", "lung"],
            "pmid": ["38920720", "111", "36656713", "31844290", "222"],
            "antigen_expression_mode": [
                "exogenous_pulsed",
                "endogenous",
                "overexpressed_transgene",
                "unknown",
                "endogenous",
            ],
            "intervention_type": [
                "",
                "unperturbed_control",
                "",
                "cytokine",
                "infection",
            ],
            "is_control_arm": [pd.NA, True, pd.NA, False, False],
        }
    )
    gene_map = pd.DataFrame(
        {
            "peptide": [
                "PULSED_BLOOD",
                "CANCER_CLEAN",
                "OVEREXP_ONLY",
                "PERT_CANCER",
                "INFLAMED_LUNG",
            ],
            "gene_name": [
                "GENE_CLEAN",
                "GENE_CLEAN",
                "GENE_OVEREXP",
                "GENE_PRSS37",
                "GENE_INFLAMED",
            ],
        }
    )

    out = aggregate_gene_ms_safety(hits, gene_map).set_index("gene_name")
    # GENE_CLEAN's exogenous_pulsed blood hit is excluded -> CANCER_ONLY (not SINGLETON_HEALTHY!)
    assert out.loc["GENE_CLEAN", "ms_restriction"] == "CANCER_ONLY"
    assert int(out.loc["GENE_CLEAN", "ms_excluded_engineered_peptide_count"]) == 1
    assert bool(out.loc["GENE_CLEAN", "ms_cancer_only_perturbed"]) is False

    # GENE_OVEREXP had only overexpressed_transgene -> absent (reads as NO_MS_DATA)
    assert "GENE_OVEREXP" not in out.index

    # GENE_PRSS37's cancer hit came only from a cytokine-perturbed arm -> flagged
    assert out.loc["GENE_PRSS37", "ms_restriction"] == "CANCER_ONLY"
    assert bool(out.loc["GENE_PRSS37", "ms_cancer_only_perturbed"]) is True

    # GENE_INFLAMED's infected healthy lung hit is RETAINED for safety with perturbed count
    assert out.loc["GENE_INFLAMED", "ms_restriction"] == "SINGLETON_HEALTHY"
    assert int(out.loc["GENE_INFLAMED", "ms_healthy_somatic_perturbed_peptide_count"]) == 1


def test_attribute_and_summarize_ms_evidence_condition_scopes_and_provenance():
    """attribute_ms_evidence + summarize_ms_attribution propagate arm conditions and gate scopes."""
    obs = pd.DataFrame(
        {
            "peptide": ["PEP_BOTH", "PEP_BOTH", "PEP_ENG", "PEP_UNPROF"],
            "mhc_restriction": ["HLA-A*02:01", "HLA-A*02:01", "HLA-A*02:01", "HLA-A*02:01"],
            "mhc_class": ["I", "I", "I", "I"],
            "mhc_species": ["Homo sapiens"] * 4,
            "assay_modality": ["ms"] * 4,
            "is_ms_observation": [True] * 4,
            "ms_outcome_status": ["positive_result"] * 4,
            "src_cancer": [True, True, False, True],
            "src_healthy_tissue": [False, False, False, False],
            "src_activated_apc": [False, True, False, False],
            "src_adjacent_to_tumor": [True, False, False, False],
            "pmid": ["39475096", "39475096", "36656713", "99999999"],
            "intervention_type": ["unperturbed_control", "cytokine", "", "unperturbed_control"],
            "is_control_arm": [True, False, pd.NA, True],
            "arm_profiled": ["true", "true", "", "false"],
            "antigen_expression_mode": [
                "endogenous",
                "endogenous",
                "overexpressed_transgene",
                "endogenous",
            ],
        }
    )
    candidates = ["PEP_BOTH", "PEP_ENG", "PEP_UNPROF"]

    # Scope 'all': drops unprofiled, keeps PEP_BOTH (both rows) and PEP_ENG with full provenance.
    attr_all = attribute_ms_evidence(
        candidates, obs, requested_alleles=["HLA-A*02:01"], condition_scope="all"
    )
    assert attr_all.attrs["condition_scope"] == "all"
    for col in CONDITION_PROVENANCE_COLUMNS:
        assert col in attr_all.columns
    assert "src_activated_apc" in attr_all.columns
    assert "src_adjacent_to_tumor" in attr_all.columns

    summ_all = summarize_ms_attribution(attr_all).set_index("peptide")
    assert int(summ_all.loc["PEP_BOTH", "n_ms_observations"]) == 2
    assert int(summ_all.loc["PEP_BOTH", "n_unperturbed_control_observations"]) == 1
    assert int(summ_all.loc["PEP_BOTH", "n_perturbed_arm_observations"]) == 1
    assert summ_all.loc["PEP_BOTH", "ms_intervention_types"] == "cytokine;unperturbed_control"
    assert bool(summ_all.loc["PEP_BOTH", "has_perturbed_arm_evidence"]) is True
    assert bool(summ_all.loc["PEP_BOTH", "has_only_perturbed_or_engineered_ms"]) is False
    assert bool(summ_all.loc["PEP_BOTH", "ms_in_activated_apc"]) is True
    assert bool(summ_all.loc["PEP_BOTH", "ms_in_adjacent_to_tumor"]) is True

    assert int(summ_all.loc["PEP_ENG", "n_ms_observations"]) == 1
    assert int(summ_all.loc["PEP_ENG", "n_engineered_antigen_observations"]) == 1
    assert bool(summ_all.loc["PEP_ENG", "has_only_perturbed_or_engineered_ms"]) is True

    # Unprofiled row was excluded even under scope='all'.
    assert int(summ_all.loc["PEP_UNPROF", "n_ms_observations"]) == 0

    # Scope 'endogenous_only': drops PEP_ENG too.
    attr_endo = attribute_ms_evidence(
        candidates, obs, requested_alleles=["HLA-A*02:01"], condition_scope="endogenous_only"
    )
    summ_endo = summarize_ms_attribution(attr_endo).set_index("peptide")
    assert int(summ_endo.loc["PEP_BOTH", "n_ms_observations"]) == 2
    assert int(summ_endo.loc["PEP_ENG", "n_ms_observations"]) == 0

    # Scope 'exclude_perturbed': drops PEP_ENG and the cytokine row of PEP_BOTH.
    attr_nopert = attribute_ms_evidence(
        candidates, obs, requested_alleles=["HLA-A*02:01"], condition_scope="exclude_perturbed"
    )
    summ_nopert = summarize_ms_attribution(attr_nopert).set_index("peptide")
    assert int(summ_nopert.loc["PEP_BOTH", "n_ms_observations"]) == 1
    assert int(summ_nopert.loc["PEP_BOTH", "n_unperturbed_control_observations"]) == 1
    assert int(summ_nopert.loc["PEP_BOTH", "n_perturbed_arm_observations"]) == 0


def test_load_public_ms_hits_condition_scope(monkeypatch):
    """load_public_ms_hits supports condition_scope filtering."""
    import tsarina.indexing

    raw = pd.DataFrame(
        {
            "peptide": ["PEP1", "PEP2"],
            "mhc_restriction": ["HLA-A*02:01", "HLA-A*02:01"],
            "assay_modality": ["ms", "ms"],
            "is_ms_observation": [True, True],
            "ms_outcome_status": ["positive_result", "positive_result"],
            "antigen_expression_mode": ["endogenous", "exogenous_pulsed"],
        }
    )
    monkeypatch.setattr(tsarina.indexing, "load_ms_evidence", lambda **kw: raw, raising=True)

    endo = load_public_ms_hits(["PEP1", "PEP2"], condition_scope="endogenous_only")
    assert list(endo["peptide"]) == ["PEP1"]
    assert endo.attrs["condition_scope"] == "endogenous_only"


def test_personalized_targets_surfaces_condition_provenance_and_scope():
    """personalized_targets exposes condition summary columns and respects ms_condition_scope."""
    custom = pd.DataFrame(
        {
            "peptide": ["ENDOPEPAA", "OVEREXPAA"],
            "category": ["custom", "custom"],
            "source": ["CUSTOM1", "CUSTOM2"],
            "source_detail": ["d1", "d2"],
        }
    )
    obs = pd.DataFrame(
        {
            "peptide": ["ENDOPEPAA", "OVEREXPAA"],
            "mhc_restriction": ["HLA-A*02:01", "HLA-A*02:01"],
            "mhc_class": ["I", "I"],
            "mhc_species": ["Homo sapiens", "Homo sapiens"],
            "assay_modality": ["ms", "ms"],
            "is_ms_observation": [True, True],
            "ms_outcome_status": ["positive_result", "positive_result"],
            "src_cancer": [True, True],
            "src_healthy_tissue": [False, False],
            "intervention_type": ["unperturbed_control", "cytokine"],
            "is_control_arm": [True, False],
            "antigen_expression_mode": ["endogenous", "overexpressed_transgene"],
        }
    )

    out_all = tsarina.personalized_targets(
        hla_alleles=["HLA-A*02:01"],
        custom_targets=custom,
        ms_observations=obs,
        score_presentation=False,
        drop_weak_tier=False,
        show_progress=False,
    ).set_index("peptide")
    assert out_all.attrs["ms_condition_scope"] == "all"
    assert int(out_all.loc["ENDOPEPAA", "n_unperturbed_control_observations"]) == 1
    assert int(out_all.loc["OVEREXPAA", "n_engineered_antigen_observations"]) == 1
    assert int(out_all.loc["OVEREXPAA", "n_perturbed_arm_observations"]) == 1
    assert bool(out_all.loc["OVEREXPAA", "has_only_perturbed_or_engineered_ms"]) is True
    assert out_all.loc["OVEREXPAA", "ms_intervention_types"] == "cytokine"

    out_endo = tsarina.personalized_targets(
        hla_alleles=["HLA-A*02:01"],
        custom_targets=custom,
        ms_observations=obs,
        ms_condition_scope="endogenous_only",
        score_presentation=False,
        drop_weak_tier=False,
        show_progress=False,
    ).set_index("peptide")
    assert out_endo.attrs["ms_condition_scope"] == "endogenous_only"
    assert int(out_endo.loc["ENDOPEPAA", "ms_hit_count"]) == 1
    assert int(out_endo.loc["OVEREXPAA", "ms_hit_count"]) == 0

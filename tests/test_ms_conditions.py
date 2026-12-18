"""Tests for Hitlist 2.150.0 perturbation/control/profiling MS condition integration."""

from __future__ import annotations

import pandas as pd
import pytest

import tsarina
from tsarina.ms_attribution import attribute_ms_evidence, summarize_ms_attribution
from tsarina.ms_conditions import (
    CONDITION_PROVENANCE_COLUMNS,
    PERTURBED_INTERVENTION_TYPES,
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


def test_spanning_evidence_stats_and_panel_condition_scope(monkeypatch):
    """spanning_pmhc_set defaults to endogenous_only and surfaces MS condition provenance."""
    from tsarina import spanning

    pep_df = pd.DataFrame(
        {
            "gene_name": ["MAGEA4", "MAGEA4", "MAGEA4"],
            "gene_id": ["ENSG00000147381"] * 3,
            "peptide": ["ENDOPEPAA", "CYTOPEPAA", "OVEREXPAA"],
            "length": [9, 9, 9],
        }
    )
    hits = pd.DataFrame(
        {
            "peptide": ["ENDOPEPAA", "CYTOPEPAA", "OVEREXPAA", "UNPROFAAA"],
            "mhc_restriction": ["HLA-A*02:01"] * 4,
            "is_monoallelic": [True] * 4,
            "src_cancer": [True, True, False, True],
            "src_healthy_tissue": [False] * 4,
            "pmid": ["111", "31844290", "36656713", "999"],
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
    scores = pd.DataFrame(
        {
            "peptide": ["ENDOPEPAA", "CYTOPEPAA", "OVEREXPAA"],
            "allele": ["HLA-A*02:01"] * 3,
            "presentation_percentile": [0.4, 0.5, 0.6],
            "presentation_score": [0.9, 0.85, 0.8],
            "affinity_nm": [30.0, 40.0, 50.0],
            "affinity_percentile": [0.3, 0.4, 0.5],
        }
    )
    monkeypatch.setattr(spanning, "_resolve_peptides", lambda **kw: pep_df)
    monkeypatch.setattr("tsarina.ms_evidence.load_public_ms_hits", lambda *a, **kw: hits)
    monkeypatch.setattr(spanning, "_score_presentations", lambda **kw: scores)

    # Default endogenous_only drops OVEREXPAA, keeps ENDOPEPAA + CYTOPEPAA with provenance.
    out_default = spanning.spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        output_format="long",
    ).set_index("peptide")
    assert out_default.attrs["ms_condition_scope"] == "endogenous_only"
    assert out_default.attrs["panel_summary"]["ms_condition_scope"] == "endogenous_only"
    assert set(out_default.index) == {"ENDOPEPAA", "CYTOPEPAA"}
    assert out_default.loc["CYTOPEPAA", "ms_intervention_types"] == "cytokine"
    assert int(out_default.loc["CYTOPEPAA", "ms_perturbed_hit_count"]) == 1
    assert int(out_default.loc["ENDOPEPAA", "ms_perturbed_hit_count"]) == 0

    # exclude_perturbed drops CYTOPEPAA too.
    out_nopert = spanning.spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        output_format="long",
        ms_condition_scope="exclude_perturbed",
    )
    assert list(out_nopert["peptide"]) == ["ENDOPEPAA"]

    # all retains OVEREXPAA with engineered hit count.
    out_all = spanning.spanning_pmhc_set(
        ctas=["MAGEA4"],
        alleles=["HLA-A*02:01"],
        output_format="long",
        ms_condition_scope="all",
    ).set_index("peptide")
    assert set(out_all.index) == {"ENDOPEPAA", "CYTOPEPAA", "OVEREXPAA"}
    assert int(out_all.loc["OVEREXPAA", "ms_engineered_hit_count"]) == 1

    with pytest.raises(ValueError, match="Invalid condition_scope"):
        spanning.spanning_pmhc_set(
            ctas=["MAGEA4"],
            alleles=["HLA-A*02:01"],
            ms_condition_scope="bad_scope",
        )


def test_vaccine_config_panel_support_and_tissue_map_conditions(monkeypatch):
    """VaccineConfig, panel_ms_support audit rejections, and tissue_map propagate conditions."""
    from tsarina.vaccine_construct import VaccineConfig
    from tsarina.vaccine_inputs import panel_ms_support
    from tsarina.vaccine_tissues import TISSUE_COLUMNS, tissue_map

    cfg = VaccineConfig()
    assert cfg.ms_condition_scope == "endogenous_only"
    cfg.validate()
    with pytest.raises(ValueError, match="Invalid condition_scope"):
        VaccineConfig(ms_condition_scope="invalid_scope").validate()

    hits = pd.DataFrame(
        [
            {
                "peptide": "ACDEFGHIK",
                "mhc_class": "I",
                "species": "Homo sapiens",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "assay_method": "cellular MHC/mass spectrometry",
                "qualitative_measurement": "Positive",
                "src_cancer": True,
                "src_healthy_tissue": False,
                "provenance_id": "p1",
                "pmid": "111",
                "intervention_type": "unperturbed_control",
                "is_control_arm": True,
                "arm_profiled": "true",
                "antigen_expression_mode": "endogenous",
            },
            {
                "peptide": "CYTOPEPTD",
                "mhc_class": "I",
                "species": "Homo sapiens",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "assay_method": "cellular MHC/mass spectrometry",
                "qualitative_measurement": "Positive",
                "src_cancer": True,
                "src_healthy_tissue": False,
                "provenance_id": "p2",
                "pmid": "31844290",
                "intervention_type": "cytokine",
                "is_control_arm": False,
                "arm_profiled": "true",
                "antigen_expression_mode": "endogenous",
            },
            {
                "peptide": "PULSEDPEP",
                "mhc_class": "I",
                "species": "Homo sapiens",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "assay_method": "cellular MHC/mass spectrometry",
                "qualitative_measurement": "Positive",
                "src_cancer": True,
                "src_healthy_tissue": False,
                "provenance_id": "p3",
                "pmid": "38920720",
                "intervention_type": "",
                "is_control_arm": pd.NA,
                "arm_profiled": "",
                "antigen_expression_mode": "exogenous_pulsed",
            },
            {
                "peptide": "UNPROFPEP",
                "mhc_class": "I",
                "species": "Homo sapiens",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "assay_method": "cellular MHC/mass spectrometry",
                "qualitative_measurement": "Positive",
                "src_cancer": True,
                "src_healthy_tissue": False,
                "provenance_id": "p4",
                "pmid": "999",
                "intervention_type": "unperturbed_control",
                "is_control_arm": True,
                "arm_profiled": "false",
                "antigen_expression_mode": "endogenous",
            },
        ]
    )

    def _fake_score(peptides, alleles, predictor="mhcflurry"):
        return pd.DataFrame(
            [
                {
                    "peptide": p,
                    "allele": a,
                    "affinity_nm": 50.0,
                    "presentation_percentile": 0.2,
                    "presentation_score": 0.95,
                    "affinity_percentile": 0.2,
                }
                for p in peptides
                for a in alleles
            ]
        )

    monkeypatch.setattr("tsarina.scoring.score_presentation", _fake_score)

    peps = set(hits["peptide"])
    # Default endogenous_only keeps ACDEFGHIK + CYTOPEPTD and records PULSEDPEP + UNPROFPEP in rejected audit.
    sup = panel_ms_support(peps, ["HLA-A*02:01"], hits=hits, mode="sample_affinity")
    assert sup.attrs["ms_condition_scope"] == "endogenous_only"
    assert set(sup["peptide"]) == {"ACDEFGHIK", "CYTOPEPTD"}
    rej = sup.attrs["rejected_ms_observations"].set_index("peptide")["rejection_reason"].to_dict()
    assert rej == {
        "PULSEDPEP": "exogenous_pulsed_antigen",
        "UNPROFPEP": "unprofiled_arm",
    }
    assigns = sup.attrs["ms_assignments"].set_index("peptide")
    assert assigns.loc["CYTOPEPTD", "intervention_type"] == "cytokine"
    assert assigns.loc["ACDEFGHIK", "antigen_expression_mode"] == "endogenous"

    # exclude_perturbed also rejects CYTOPEPTD with perturbed_ms_arm.
    sup_np = panel_ms_support(
        peps,
        ["HLA-A*02:01"],
        hits=hits,
        mode="presentation",
        condition_scope="exclude_perturbed",
    )
    assert list(sup_np["peptide"]) == ["ACDEFGHIK"]
    rej_np = (
        sup_np.attrs["rejected_ms_observations"].set_index("peptide")["rejection_reason"].to_dict()
    )
    assert rej_np["CYTOPEPTD"] == "perturbed_ms_arm"

    # tissue_map surfaces condition provenance columns.
    proteins = pd.DataFrame(
        [{"proteoform_key": "MAGEA4", "name": "MAGEA4", "sequence": "MMMACDEFGHIKCYTOPEPTDMMM"}]
    )
    intervals = pd.DataFrame([{"proteoform_key": "MAGEA4", "start": 0, "end": 24}])
    tmap = tissue_map(proteins, hits.iloc[:2], intervals, [], assigns.reset_index())
    assert set(TISSUE_COLUMNS) == set(tmap.columns)
    tmap_idx = tmap.set_index("peptide")
    assert tmap_idx.loc["CYTOPEPTD", "intervention_type"] == "cytokine"
    assert bool(tmap_idx.loc["ACDEFGHIK", "is_control_arm"]) is True


def test_cli_parsers_and_handlers_wire_ms_condition_scope(tmp_path):
    """All four CLI subcommands expose and forward --ms-condition-scope (and --include-engineered-ms)."""
    from unittest.mock import patch

    from tsarina import cli, cli_hits, cli_personalize, cli_spanning, cli_vaccine

    parser = cli.build_parser()

    # 1. hits parser defaults & explicit flags + healthy-tissue handler forwarding
    args_hits = parser.parse_args(
        [
            "hits",
            "--gene",
            "MAGEA4",
            "--healthy-tissue",
            "--include-engineered-ms",
            "-o",
            str(tmp_path / "h.csv"),
        ]
    )
    assert args_hits.ms_condition_scope == "all"
    assert args_hits.include_engineered_ms is True
    empty_h = pd.DataFrame(columns=tsarina.ms_evidence.CTA_HEALTHY_TISSUE_MS_COLUMNS)
    with patch("tsarina.ms_evidence.cta_healthy_tissue_ms_hits", return_value=empty_h) as mock_h:
        cli_hits.handle(args_hits)
    assert mock_h.call_args.kwargs["include_engineered"] is True

    args_hits_scope = parser.parse_args(
        ["hits", "--gene", "MAGEA4", "--ms-condition-scope", "exclude_perturbed"]
    )
    assert args_hits_scope.ms_condition_scope == "exclude_perturbed"

    # 2. personalize parser + handler forwarding
    args_pers = parser.parse_args(
        [
            "personalize",
            "--hla",
            "HLA-A*02:01",
            "--cta",
            "MAGEA4",
            "--ms-condition-scope",
            "unperturbed_control_only",
            "-o",
            str(tmp_path / "p.csv"),
        ]
    )
    assert args_pers.ms_condition_scope == "unperturbed_control_only"
    with patch(
        "tsarina.personalize.personalized_targets",
        return_value=pd.DataFrame(columns=["peptide", "category", "source"]),
    ) as mock_p:
        cli_personalize.handle(args_pers)
    assert mock_p.call_args.kwargs["ms_condition_scope"] == "unperturbed_control_only"

    # 3. panel (spanning) parser + handler forwarding
    args_pan = parser.parse_args(
        [
            "panel",
            "--ctas",
            "MAGEA4",
            "--alleles",
            "HLA-A*02:01",
            "--ms-condition-scope",
            "exclude_perturbed",
            "-o",
            str(tmp_path / "pan.csv"),
        ]
    )
    assert args_pan.ms_condition_scope == "exclude_perturbed"
    with patch(
        "tsarina.spanning.spanning_pmhc_set",
        return_value=pd.DataFrame(columns=["cta", "HLA-A*02:01"]),
    ) as mock_s:
        cli_spanning.handle(args_pan)
    assert mock_s.call_args.kwargs["ms_condition_scope"] == "exclude_perturbed"

    # 4. vaccine parser + handler forwarding into VaccineConfig
    args_vac_default = parser.parse_args(["vaccine", "-o", str(tmp_path / "v1")])
    assert args_vac_default.ms_condition_scope == "endogenous_only"
    args_vac = parser.parse_args(
        ["vaccine", "-o", str(tmp_path / "v2"), "--ms-condition-scope", "exclude_perturbed"]
    )
    captured: list[tsarina.VaccineConfig] = []

    def _fake_design(config, **kw):
        captured.append(config)
        return {"design": None, "status": "no_ms_supported_construct"}

    with patch("tsarina.vaccine.design_vaccine", side_effect=_fake_design):
        cli_vaccine.handle(args_vac)
    assert len(captured) == 1
    assert captured[0].ms_condition_scope == "exclude_perturbed"


def test_tiers_import_does_not_require_legacy_oncoref_cta():
    """Cold-importing tsarina.tiers never imports legacy oncoref.cta."""
    import subprocess
    import sys

    code = (
        "import sys, oncoref; "
        "sys.modules['oncoref.cta'] = None; "
        "sys.modules['oncoref._legacy.cta'] = None; "
        "import tsarina.tiers as t; "
        "assert t.MS_RESTRICTION_VALUES[0] == 'CANCER_ONLY'"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr


def test_status_surfaces_overlay_condition_policy():
    """tsarina status JSON and terminal output include ms_overlay_condition_policy."""
    from tsarina.cli_catalog import collect_status, format_status

    status = collect_status()
    assert status["oncoref"]["ms_overlay_condition_policy"] == (
        "exclude_unprofiled_and_engineered_antigen"
    )
    rendered = format_status(status)
    assert "exclude_unprofiled_and_engineered_antigen" in rendered


def test_vaccine_report_surfaces_ms_condition_scope_and_rejections():
    """summarize_condition_rejections formats condition rejection counts distinctly from modality."""
    from tsarina.vaccine_report import summarize_condition_rejections

    empty_res = {"source_tables": {}}
    assert summarize_condition_rejections(empty_res) == "0 condition-rejected observations"

    mixed_res = {
        "source_tables": {
            "rejected_ms_observations": pd.DataFrame(
                {
                    "peptide": ["P1", "P2", "P3", "P4"],
                    "rejection_reason": [
                        "binding_assay",
                        "exogenous_pulsed_antigen",
                        "unprofiled_arm",
                        "exogenous_pulsed_antigen",
                    ],
                }
            )
        }
    }
    summary = summarize_condition_rejections(mixed_res)
    assert summary == (
        "3 condition-rejected observation(s): exogenous_pulsed_antigen=2, unprofiled_arm=1"
    )


def test_hitlist_2155_arm_linkage_schema_and_native_preservation():
    """enrich_ms_conditions aligns with Hitlist 2.155.0 OBSERVATION_ARM_LINKAGE_COLUMNS (#1570/#1605)."""
    obs = pd.DataFrame(
        [
            {
                "peptide": "NATIVECTRL",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": "111",
                "arm_id": "arm_ctrl",
                "condition_id": "arm_ctrl",
                "supported_condition_ids": "arm_ctrl",
                "arm_condition_linkage": "direct_sample_condition",
                "intervention_type": "unperturbed_control",
                "intervention_types": "",
                "is_control_arm": True,
                "control_role": "vehicle",
                "condition_status": "resolved",
                "profiled": "true",
                "antigen_expression_mode": "endogenous",
            },
            {
                "peptide": "SHAREDARM1",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": "39475096",
                "arm_id": "",
                "condition_id": "",
                "supported_condition_ids": "arm_ctrl;arm_ifng",
                "arm_condition_linkage": "shared_multi_arm",
                "intervention_type": "",
                "intervention_types": "",
                "is_control_arm": False,
                "control_role": "",
                "condition_status": "shared",
                "profiled": "true",
                "antigen_expression_mode": "endogenous",
            },
            {
                "peptide": "SYNTHCTRL1",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": "222",
                "intervention_type": "unperturbed_control",
                "is_control_arm": True,
                "antigen_expression_mode": "endogenous",
            },
        ]
    )
    enriched = enrich_ms_conditions(obs)
    required_hitlist_2155_cols = {
        "arm_id",
        "condition_id",
        "supported_condition_ids",
        "arm_condition_linkage",
        "intervention_type",
        "intervention_types",
        "is_control_arm",
        "control_role",
        "condition_status",
        "profiled",
    }
    assert required_hitlist_2155_cols <= set(enriched.columns)
    assert enriched["arm_condition_linkage"].astype(str).str.strip().ne("").all()
    assert enriched.loc[0, "arm_condition_linkage"] == "direct_sample_condition"
    assert enriched.loc[1, "arm_condition_linkage"] == "shared_multi_arm"
    assert enriched.loc[1, "supported_condition_ids"] == "arm_ctrl;arm_ifng"
    assert enriched.loc[2, "arm_condition_linkage"] == "native"
    assert enriched.loc[2, "intervention_type"] == "unperturbed_control"

    attr = attribute_ms_evidence(
        ["NATIVECTRL", "SHAREDARM1", "SYNTHCTRL1"],
        obs,
        requested_alleles=["HLA-A*02:01"],
    )
    summ = summarize_ms_attribution(attr).set_index("peptide")
    assert int(summ.loc["NATIVECTRL", "n_unperturbed_control_observations"]) == 1
    assert int(summ.loc["SYNTHCTRL1", "n_unperturbed_control_observations"]) == 1
    assert int(summ.loc["SHAREDARM1", "n_unperturbed_control_observations"]) == 0
    assert int(summ.loc["SHAREDARM1", "n_ms_observations"]) == 1


def test_native_shared_multi_arm_and_ambiguous_study_perturbation_flags():
    """All-perturbed shared_multi_arm rows are filtered by exclude_perturbed and native rows keep study_has_perturbed_arms."""
    from hitlist.perturbation_schema import extract_structured_perturbation_contrasts

    contrasts = extract_structured_perturbation_contrasts(include_unprofiled=True)
    perturbed_multi_pmid = None
    for pmid, grp in contrasts.groupby("pmid"):
        types = set(grp["intervention_type"].astype(str).str.lower())
        if (
            len(grp) >= 2
            and "unperturbed_control" in types
            and (types & PERTURBED_INTERVENTION_TYPES)
        ):
            perturbed_multi_pmid = str(int(pmid))
            break
    assert perturbed_multi_pmid is not None

    obs = pd.DataFrame(
        [
            # All supporting arms perturbed with different intervention classes
            # (e.g. Hitlist 2.156+ shared_multi_arm with cytokine;maturation).
            {
                "peptide": "SHAREDALLPERT",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": "99999901",
                "arm_id": "",
                "condition_id": "",
                "supported_condition_ids": "arm_cyto;arm_mat",
                "arm_condition_linkage": "shared_multi_arm",
                "intervention_type": "",
                "intervention_types": "cytokine;maturation",
                "is_control_arm": False,
                "control_role": "",
                "condition_status": "resolved",
                "profiled": "true",
                "antigen_expression_mode": "endogenous",
            },
            # Shared across perturbed and unperturbed control arms.
            {
                "peptide": "SHAREDCTRLPERT",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": "99999902",
                "arm_id": "",
                "condition_id": "",
                "supported_condition_ids": "arm_dmso;arm_dac",
                "arm_condition_linkage": "shared_multi_arm",
                "intervention_type": "",
                "intervention_types": "small_molecule_drug;unperturbed_control",
                "is_control_arm": False,
                "control_role": "",
                "condition_status": "resolved",
                "profiled": "true",
                "antigen_expression_mode": "endogenous",
            },
            # Native multi_arm_ambiguous observation from a real perturbed multi-arm study.
            {
                "peptide": "NATIVEAMBIG1",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": perturbed_multi_pmid,
                "arm_id": "",
                "condition_id": "",
                "supported_condition_ids": "",
                "arm_condition_linkage": "multi_arm_ambiguous",
                "intervention_type": "",
                "intervention_types": "",
                "is_control_arm": False,
                "control_role": "",
                "condition_status": "",
                "profiled": "",
                "antigen_expression_mode": "endogenous",
            },
            # Native unperturbed control arm from that same perturbed multi-arm study.
            {
                "peptide": "NATIVECTRLINPERT",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": perturbed_multi_pmid,
                "arm_id": "arm_ctrl",
                "condition_id": "arm_ctrl",
                "supported_condition_ids": "arm_ctrl",
                "arm_condition_linkage": "direct_sample_condition",
                "intervention_type": "unperturbed_control",
                "intervention_types": "unperturbed_control",
                "is_control_arm": True,
                "control_role": "vehicle",
                "condition_status": "resolved",
                "profiled": "true",
                "antigen_expression_mode": "endogenous",
            },
            # Unregistered PMID stays study_has_perturbed_arms=False.
            {
                "peptide": "UNREGNATIVE1",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": True,
                "src_cancer": True,
                "pmid": "99999999",
                "arm_id": "",
                "condition_id": "",
                "supported_condition_ids": "",
                "arm_condition_linkage": "unregistered_pmid",
                "intervention_type": "",
                "intervention_types": "",
                "is_control_arm": False,
                "control_role": "",
                "condition_status": "",
                "profiled": "",
                "antigen_expression_mode": "endogenous",
            },
        ]
    )

    enriched = enrich_ms_conditions(obs).set_index("peptide")
    assert bool(enriched.loc["SHAREDALLPERT", "is_perturbed_arm"]) is True
    assert bool(enriched.loc["SHAREDALLPERT", "study_has_perturbed_arms"]) is True
    assert bool(enriched.loc["SHAREDCTRLPERT", "is_perturbed_arm"]) is False
    assert bool(enriched.loc["SHAREDCTRLPERT", "is_unperturbed_control_arm"]) is False
    assert bool(enriched.loc["SHAREDCTRLPERT", "study_has_perturbed_arms"]) is True
    assert bool(enriched.loc["NATIVEAMBIG1", "is_perturbed_arm"]) is False
    assert bool(enriched.loc["NATIVEAMBIG1", "study_has_perturbed_arms"]) is True
    assert bool(enriched.loc["NATIVECTRLINPERT", "is_unperturbed_control_arm"]) is True
    assert bool(enriched.loc["NATIVECTRLINPERT", "study_has_perturbed_arms"]) is True
    assert bool(enriched.loc["UNREGNATIVE1", "study_has_perturbed_arms"]) is False

    kept_nopert, rej_nopert = filter_ms_conditions(
        obs, condition_scope="exclude_perturbed", return_rejected=True
    )
    assert set(kept_nopert["peptide"]) == {
        "SHAREDCTRLPERT",
        "NATIVEAMBIG1",
        "NATIVECTRLINPERT",
        "UNREGNATIVE1",
    }
    assert list(rej_nopert["peptide"]) == ["SHAREDALLPERT"]
    assert list(rej_nopert["rejection_reason"]) == ["perturbed_ms_arm"]

    kept_ctrl, _ = filter_ms_conditions(
        obs, condition_scope="unperturbed_control_only", return_rejected=True
    )
    assert list(kept_ctrl["peptide"]) == ["NATIVECTRLINPERT"]

    attr = attribute_ms_evidence(
        ["SHAREDALLPERT", "SHAREDCTRLPERT", "NATIVEAMBIG1", "NATIVECTRLINPERT"],
        obs,
        requested_alleles=["HLA-A*02:01"],
    )
    attr_by_pep = attr.set_index("peptide")
    assert bool(attr_by_pep.loc["SHAREDALLPERT", "is_perturbed_arm"]) is True
    assert bool(attr_by_pep.loc["SHAREDALLPERT", "study_has_perturbed_arms"]) is True
    assert bool(attr_by_pep.loc["SHAREDCTRLPERT", "is_perturbed_arm"]) is False
    assert bool(attr_by_pep.loc["SHAREDCTRLPERT", "study_has_perturbed_arms"]) is True
    assert bool(attr_by_pep.loc["NATIVEAMBIG1", "study_has_perturbed_arms"]) is True
    assert bool(attr_by_pep.loc["NATIVECTRLINPERT", "study_has_perturbed_arms"]) is True

    summ = summarize_ms_attribution(attr).set_index("peptide")
    assert int(summ.loc["SHAREDALLPERT", "n_perturbed_arm_observations"]) == 1
    assert bool(summ.loc["SHAREDALLPERT", "has_perturbed_arm_evidence"]) is True
    assert bool(summ.loc["SHAREDALLPERT", "has_only_perturbed_or_engineered_ms"]) is True
    assert int(summ.loc["SHAREDCTRLPERT", "n_perturbed_arm_observations"]) == 0
    assert bool(summ.loc["SHAREDCTRLPERT", "has_only_perturbed_or_engineered_ms"]) is False

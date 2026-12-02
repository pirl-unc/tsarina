from types import SimpleNamespace

import pandas as pd
import pytest

from tsarina.mutations import HOTSPOT_MUTATIONS


def test_hotspot_mutations_nonempty():
    assert len(HOTSPOT_MUTATIONS) >= 15


def test_all_mutations_have_required_fields():
    required = {
        "gene",
        "gene_id",
        "transcript_id",
        "protein_position",
        "ref_aa",
        "alt_aa",
        "label",
        "cancer_types",
        "frequency_note",
    }
    for i, mut in enumerate(HOTSPOT_MUTATIONS):
        assert required.issubset(mut.keys()), f"Mutation {i} missing: {required - mut.keys()}"


def test_amino_acids_are_single_letter():
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    for mut in HOTSPOT_MUTATIONS:
        assert mut["ref_aa"] in valid_aa, f"{mut['label']}: invalid ref_aa {mut['ref_aa']}"
        assert mut["alt_aa"] in valid_aa, f"{mut['label']}: invalid alt_aa {mut['alt_aa']}"
        assert mut["ref_aa"] != mut["alt_aa"], f"{mut['label']}: ref == alt"


def test_kras_g12d_present():
    labels = {m["label"] for m in HOTSPOT_MUTATIONS}
    assert "KRAS G12D" in labels


def test_braf_v600e_present():
    labels = {m["label"] for m in HOTSPOT_MUTATIONS}
    assert "BRAF V600E" in labels


def test_idh1_r132h_present():
    labels = {m["label"] for m in HOTSPOT_MUTATIONS}
    assert "IDH1 R132H" in labels


def test_all_have_cancers():
    for mut in HOTSPOT_MUTATIONS:
        assert len(mut["cancer_types"]) > 0, f"{mut['label']} has no cancer types"


def test_gene_ids_are_ensembl():
    for mut in HOTSPOT_MUTATIONS:
        assert mut["gene_id"].startswith("ENSG"), f"{mut['label']}: bad gene_id"


def test_transcript_ids_are_ensembl():
    for mut in HOTSPOT_MUTATIONS:
        assert mut["transcript_id"].startswith("ENST"), f"{mut['label']}: bad transcript_id"


@pytest.fixture
def mutation_reference(monkeypatch):
    """Ensembl 112 sequence windows reproducing the PLK1/RHOT2 overlaps."""
    from tsarina.mutations import HOTSPOT_MUTATIONS

    sequences = {
        "ENST00000646891": "A" * 589 + "VKIGDFGLATVKSRWSGSHQFEQLSG",
        "ENST00000256078": "MTEYKLVVVGAGGVGKSALTIQLIQNHFVD",
    }

    def transcript(sequence, biotype="protein_coding"):
        return SimpleNamespace(protein_sequence=sequence, biotype=biotype)

    genes = [
        SimpleNamespace(biotype="protein_coding", transcripts=[transcript(seq)])
        for seq in sequences.values()
    ]
    # The overlapping protein is not the first isoform: screen every coding
    # transcript, rather than just one representative translation per gene.
    genes.append(
        SimpleNamespace(
            biotype="protein_coding",
            transcripts=[
                transcript("AAAAAAA"),
                transcript("NLFLNEDLEVKIGDFGLATKVEYDGERKKTLCGTPNYIAP"),
                transcript("GQTQRSVLLCKVVGARGVGKSAFLQAFLGRGLGHQDTREQPPGYA"),
            ],
        )
    )

    class Reference:
        def __init__(self, release):
            assert release == 112

        def transcript_by_id(self, transcript_id):
            return transcript(sequences[transcript_id])

        def genes(self):
            return iter(genes)

    monkeypatch.setattr("pyensembl.EnsemblRelease", Reference)
    return SimpleNamespace(
        genes=genes,
        transcript=transcript,
        mutations=[m for m in HOTSPOT_MUTATIONS if m["label"] in {"BRAF V600K", "KRAS G12R"}],
        self_peptides={"KIGDFGLATK", "VKIGDFGLATK", "VVGARGVGK", "VVGARGVGKSA"},
    )


def test_mutant_peptides_exclude_other_human_proteins(mutation_reference):
    from tsarina.mutations import mutant_peptides

    out = mutant_peptides(mutations=mutation_reference.mutations)
    assert not out.empty
    assert mutation_reference.self_peptides.isdisjoint(out.peptide)
    assert "KIGDFGLATKK" in set(out.peptide)
    assert (out.peptide != out.wildtype_peptide).all()


def test_mutant_raw_enumeration_is_explicit(mutation_reference):
    from tsarina.mutations import mutant_peptides

    raw = mutant_peptides(mutations=mutation_reference.mutations, require_human_exclusive=False)
    assert mutation_reference.self_peptides <= set(raw.peptide)


def test_mutant_self_screen_includes_ig_transcripts(mutation_reference):
    from tsarina.mutations import mutant_peptides

    mutation_reference.genes.append(
        SimpleNamespace(
            biotype="IG_V_gene",
            transcripts=[mutation_reference.transcript("KIGDFGLATKK", biotype="IG_V_gene")],
        )
    )
    out = mutant_peptides(mutations=mutation_reference.mutations)
    assert "KIGDFGLATKK" not in set(out.peptide)


def test_mutant_background_errors_propagate(mutation_reference, monkeypatch):
    def broken_genes(self):
        raise RuntimeError("reference unavailable")

    monkeypatch.setattr("pyensembl.EnsemblRelease.genes", broken_genes)
    from tsarina.mutations import mutant_peptides

    with pytest.raises(RuntimeError, match="reference unavailable"):
        mutant_peptides(mutations=mutation_reference.mutations)


def test_mutant_self_peptides_never_reach_personalized_ranking(mutation_reference, monkeypatch):
    from tsarina.personalize import personalized_targets

    def score(peptides, alleles, **kwargs):
        assert mutation_reference.self_peptides.isdisjoint(peptides)
        return pd.DataFrame(
            {"peptide": peptides, "allele": alleles[0], "presentation_percentile": 0.01}
        )

    monkeypatch.setattr("tsarina.scoring.score_presentation", score)
    out = personalized_targets(
        hla_alleles=["HLA-A*03:01"],
        mutations=["BRAF V600K", "KRAS G12R"],
        skip_ms_evidence=True,
        show_progress=False,
    )
    assert not out.empty
    assert out.tier.eq(1).all()
    assert mutation_reference.self_peptides.isdisjoint(out.peptide)


def test_unified_targets_screen_mutant_self_peptides(mutation_reference):
    from tsarina.targets import target_peptides

    out = target_peptides(cta=False, mutations=True)
    assert not out.empty
    assert mutation_reference.self_peptides.isdisjoint(out.peptide)


def test_mutant_iedb_overlap_uses_public_ms_loader(monkeypatch):
    from tsarina.mutations import mutant_iedb_overlap

    calls = {}
    monkeypatch.setattr(
        "tsarina.mutations.mutant_peptides",
        lambda **kw: pd.DataFrame(
            {
                "peptide": ["MSPEPTIDE", "NOEVIDENC"],
                "mutation": ["G12D", "G12D"],
            }
        ),
        raising=True,
    )

    def _fake_load_public_ms_hits(peptides, **kwargs):
        calls["peptides"] = peptides
        calls["kwargs"] = kwargs
        return pd.DataFrame(
            {
                "peptide": ["MSPEPTIDE"],
                "mhc_restriction": ["HLA-A*02:01"],
            }
        )

    monkeypatch.setattr(
        "tsarina.ms_evidence.load_public_ms_hits",
        _fake_load_public_ms_hits,
        raising=True,
    )

    out = mutant_iedb_overlap()

    assert calls["peptides"] == {"MSPEPTIDE", "NOEVIDENC"}
    assert calls["kwargs"]["drop_binding_assays"] is True
    hit_row = out[out["peptide"] == "MSPEPTIDE"].iloc[0]
    assert bool(hit_row["has_iedb_hit"]) is True
    assert hit_row["iedb_alleles"] == "HLA-A*02:01"


def test_mutant_iedb_overlap_propagates_cedar_and_antigen_provenance(monkeypatch):
    from tsarina.mutations import mutant_iedb_overlap

    monkeypatch.setattr(
        "tsarina.mutations.mutant_peptides",
        lambda **kw: pd.DataFrame(
            {
                "peptide": ["VVVGADGVGK", "HMTEVVRHC"],
                "mutation": ["G12D", "R175H"],
            }
        ),
        raising=True,
    )
    obs = pd.DataFrame(
        [
            {
                "peptide": "VVVGADGVGK",
                "mhc_restriction": "HLA-A*11:01",
                "is_monoallelic": True,
                "is_ms_observation": True,
                "src_cancer": True,
                "src_ex_vivo": True,
                "antigen_expression_mode": "endogenous",
                "epitope_mutation_raw": "G12D",
                "pmid": "30000001",
            },
            {
                "peptide": "HMTEVVRHC",
                "mhc_restriction": "HLA-A*02:01",
                "is_monoallelic": False,
                "is_ms_observation": True,
                "src_cancer": True,
                "src_cell_line": True,
                "antigen_expression_mode": "minigene",
                "epitope_mutation_raw": "R175H",
                "pmid": "30000002",
            },
        ]
    )

    out = mutant_iedb_overlap(
        requested_alleles=["HLA-A*11:01", "HLA-A*02:01"],
        observations=obs,
    ).set_index("peptide")

    assert bool(out.loc["VVVGADGVGK", "is_cedar_mutant"]) is True
    assert out.loc["VVVGADGVGK", "cedar_mutation_raw"] == "G12D"
    assert int(out.loc["VVVGADGVGK", "n_endogenous_observations"]) == 1
    assert int(out.loc["VVVGADGVGK", "n_engineered_antigen_observations"]) == 0
    assert int(out.loc["HMTEVVRHC", "n_endogenous_observations"]) == 0
    assert int(out.loc["HMTEVVRHC", "n_engineered_antigen_observations"]) == 1


def test_discover_mutant_ligands_normalizes_inputs_and_filters_endogenous(monkeypatch):
    from tsarina import discover_mutant_ligands

    captured = {}
    sample = pd.DataFrame(
        [
            {
                "peptide": "VVVGADGVGK",
                "wt_peptide": "VVVGAGGVGK",
                "gene": "KRAS",
                "mutation": "G12D",
                "n_rows": 4,
                "n_pmids": 2,
                "n_ex_vivo_observations": 1,
                "n_cell_line_observations": 3,
                "n_healthy_observations": 0,
                "n_endogenous_observations": 1,
                "n_engineered_antigen_observations": 0,
                "alleles": "HLA-A*11:01",
                "is_cedar_mutant": True,
                "cedar_mutation_raw": "G12D",
                "wt_n_rows": 3,
                "wt_n_healthy_observations": 2,
                "wt_alleles": "HLA-A*11:01",
            },
            {
                "peptide": "HMTEVVRHC",
                "wt_peptide": "HMTEVVRRC",
                "gene": "TP53",
                "mutation": "R175H",
                "n_rows": 2,
                "n_pmids": 1,
                "n_ex_vivo_observations": 0,
                "n_cell_line_observations": 2,
                "n_healthy_observations": 0,
                "n_endogenous_observations": 0,
                "n_engineered_antigen_observations": 2,
                "alleles": "HLA-A*02:01",
                "is_cedar_mutant": False,
                "cedar_mutation_raw": "",
                "wt_n_rows": 0,
                "wt_n_healthy_observations": 0,
                "wt_alleles": "",
            },
            {
                "peptide": "YMDGTMSQV",
                "wt_peptide": "YMNGTMSQV",
                "gene": "TYR",
                "mutation": "N371D",
                "c_flank": "QGSA",
                "n_rows": 2,
                "n_pmids": 2,
                "n_ex_vivo_observations": 2,
                "n_cell_line_observations": 0,
                "n_healthy_observations": 0,
                "n_endogenous_observations": 2,
                "n_engineered_antigen_observations": 0,
                "alleles": "HLA-A*02:01",
                "is_cedar_mutant": False,
                "cedar_mutation_raw": "",
                "wt_n_rows": 0,
                "wt_n_healthy_observations": 0,
                "wt_alleles": "",
            },
        ]
    )

    def _fake_find(**kwargs):
        captured.clear()
        captured.update(kwargs)
        df = sample.copy()
        if kwargs.get("endogenous_only"):
            df = df[df["n_endogenous_observations"] > 0].reset_index(drop=True)
        return df

    monkeypatch.setattr("hitlist.find_mutant_ligands", _fake_find)

    all_hits = discover_mutant_ligands(
        mutations=["KRAS G12D", "TP53:R175H", HOTSPOT_MUTATIONS[5]],
        host_species="human",
        requested_alleles=["HLA-A*11:01"],
        exclude_isobaric_il=False,
    )
    assert captured["mutations"] == ["KRAS:G12D", "TP53:R175H", "BRAF:V600E"]
    assert captured["species"] == "Homo sapiens"
    assert captured["mhc_class"] == "I"
    assert captured["requested_alleles"] == ["HLA-A*11:01"]
    assert captured["exclude_isobaric_il"] is False
    assert len(all_hits) == 3
    by_pep = all_hits.set_index("peptide")
    assert by_pep.loc["VVVGADGVGK", "deamidation_disposition"] == "not_applicable"
    assert by_pep.loc["YMDGTMSQV", "deamidation_disposition"] == "ngly1_motif_only"
    assert all_hits.attrs["species_context"]["host_species"] == "Homo sapiens"

    endog = discover_mutant_ligands(mutations="KRAS G12D, TP53 R175H", endogenous_only=True)
    assert captured["mutations"] == ["KRAS:G12D", "TP53:R175H"]
    assert captured["endogenous_only"] is True
    assert endog["peptide"].tolist() == ["VVVGADGVGK", "YMDGTMSQV"]

    discover_mutant_ligands(
        host_species="mouse", min_pmids=3, mhc_class="II", evidence_package="/tmp/pkg"
    )
    assert captured["mutations"] is None
    assert captured["species"] == "Mus musculus"
    assert captured["min_pmids"] == 3
    assert captured["mhc_class"] == "II"
    assert str(captured["package"]) == "/tmp/pkg"

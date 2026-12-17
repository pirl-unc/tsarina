from pathlib import Path

import pandas as pd
import pytest

from tsarina.ms_evidence import (
    aggregate_ms_hits_by_peptide,
    aggregate_ms_hits_for_iedb_columns,
    load_public_ms_hits,
)


def test_load_public_ms_hits_raw_path_drops_binding_assays(monkeypatch):
    calls = {}

    def _fake_resolve(iedb_path, cedar_path, require_iedb=True):
        calls["resolve"] = (iedb_path, cedar_path, require_iedb)
        return Path("iedb.csv"), None

    def _fake_scan_public_ms(**kwargs):
        calls["scan"] = kwargs
        return pd.DataFrame(
            {
                "peptide": ["MSPEPTIDE", "BINDPEPTD"],
                "mhc_restriction": ["HLA-A*02:01", "HLA-A*02:01"],
                "is_binding_assay": [False, True],
            }
        )

    monkeypatch.setattr("tsarina.datasources.resolve_dataset_paths", _fake_resolve, raising=True)
    monkeypatch.setattr("tsarina.iedb.scan_public_ms", _fake_scan_public_ms, raising=True)

    out = load_public_ms_hits(
        peptides={"MSPEPTIDE", "BINDPEPTD"},
        iedb_path="iedb.csv",
        mhc_class="I",
    )

    assert calls["resolve"] == ("iedb.csv", None, True)
    assert calls["scan"]["mhc_species"] == "Homo sapiens"
    assert out["peptide"].tolist() == ["MSPEPTIDE"]


def test_aggregate_ms_hits_by_peptide_carries_source_flags_and_cell_lines():
    hits = pd.DataFrame(
        {
            "peptide": ["MSPEPTIDE", "MSPEPTIDE"],
            "mhc_restriction": ["HLA-A*02:01", "HLA-B*07:02"],
            "src_cancer": [True, False],
            "src_healthy_tissue": [False, True],
            "cell_line_name": ["A375", ""],
        }
    )

    out = aggregate_ms_hits_by_peptide(hits)

    row = out.iloc[0]
    assert row["ms_hit_count"] == 2
    assert row["ms_alleles"] == "HLA-A*02:01;HLA-B*07:02"
    assert row["ms_allele_count"] == 2
    assert bool(row["ms_cancer"]) is True
    assert bool(row["ms_healthy_tissue"]) is True
    assert row["ms_cell_lines"] == "A375"


def test_aggregate_ms_hits_by_peptide_ignores_blank_and_missing_strings():
    hits = pd.DataFrame(
        {
            "peptide": ["MSPEPTIDE", "MSPEPTIDE", "MSPEPTIDE"],
            "mhc_restriction": ["HLA-A*02:01", None, ""],
            "cell_line_name": ["A375", None, ""],
        }
    )

    out = aggregate_ms_hits_by_peptide(hits)

    row = out.iloc[0]
    assert row["ms_hit_count"] == 3
    assert row["ms_alleles"] == "HLA-A*02:01"
    assert row["ms_allele_count"] == 1
    assert row["ms_cell_lines"] == "A375"


def test_aggregate_ms_hits_by_peptide_splits_pooled_donor_contexts_before_deduping():
    """Regression pin: a row's own mhc_restriction can itself be a
    semicolon-joined multi-donor context (a pooled-sample study reporting
    its whole cohort's typing), not a single allele. Two overlapping
    pooled contexts must collapse to their union of distinct alleles, not
    paste both raw strings together with duplicates."""
    hits = pd.DataFrame(
        {
            "peptide": ["MSPEPTIDE", "MSPEPTIDE"],
            "mhc_restriction": [
                "HLA-A*01:01;HLA-A*02:01;HLA-B*07:02",
                "HLA-A*01:01;HLA-A*03:01;HLA-B*07:02",
            ],
        }
    )

    out = aggregate_ms_hits_by_peptide(hits)

    row = out.iloc[0]
    assert row["ms_allele_count"] == 4
    assert row["ms_alleles"] == "HLA-A*01:01;HLA-A*02:01;HLA-A*03:01;HLA-B*07:02"


def test_aggregate_ms_hits_by_peptide_drops_uninformative_class_only_labels():
    """A bare 'HLA class I' token carries no allele information and would
    just be noise in the alleles list -- unlike a coarse-but-real serotype
    like 'HLA-B7', which is kept."""
    hits = pd.DataFrame(
        {
            "peptide": ["MSPEPTIDE", "MSPEPTIDE"],
            "mhc_restriction": ["HLA class I", "HLA-B7"],
        }
    )

    out = aggregate_ms_hits_by_peptide(hits)

    row = out.iloc[0]
    assert row["ms_alleles"] == "HLA-B7"
    assert row["ms_allele_count"] == 1


def test_aggregate_ms_hits_for_iedb_columns_keeps_legacy_shape():
    hits = pd.DataFrame(
        {
            "peptide": ["MSPEPTIDE"],
            "mhc_restriction": ["HLA-A*02:01"],
        }
    )

    out = aggregate_ms_hits_for_iedb_columns(hits)

    assert out.to_dict(orient="records") == [
        {
            "peptide": "MSPEPTIDE",
            "iedb_hit_count": 1,
            "iedb_alleles": "HLA-A*02:01",
        }
    ]


def test_cta_healthy_tissue_ms_hits_surfaces_tissue_allele_pmid_vital(monkeypatch):
    """Per-peptide healthy-somatic MS hits with vital-organ flag (tsarina#76)."""
    import tsarina.indexing

    rows = pd.DataFrame(
        {
            "peptide": ["HEARTPEP", "BLOODPEP", "CANCERPEP", "TESTISPEP"],
            "mhc_restriction": ["HLA-B*49:01", "HLA-B*44:03", "HLA-A*02:01", "HLA-A*01:01"],
            "mhc_allele_set": ["HLA-B*49:01", "HLA-B*44:03", "HLA-A*02:01", "HLA-A*01:01"],
            "mhc_allele_provenance": ["exact", "sample_allele_match", "exact", "exact"],
            "pmid": ["33858848", "38920720", "111", "222"],
            "source_tissue": ["Heart", "Blood", "Melanoma", "Testis"],
            "cell_name": ["", "", "", ""],
            # only the first two are healthy somatic
            "src_healthy_tissue": [True, True, False, False],
        }
    )
    monkeypatch.setattr(tsarina.indexing, "load_ms_evidence", lambda **kw: rows, raising=True)

    from tsarina import cta_healthy_tissue_ms_hits

    out = cta_healthy_tissue_ms_hits("MAGEA4")
    # Only the two healthy-somatic rows survive (cancer/testis dropped).
    assert list(out["peptide"]) == ["HEARTPEP", "BLOODPEP"]
    assert list(out["tissue"]) == ["Heart", "Blood"]
    assert list(out["pmid"]) == ["33858848", "38920720"]
    # Heart is a vital organ; blood is not.
    assert list(out["vital_organ"]) == [True, False]
    assert set(out.columns) == {
        "peptide",
        "tissue",
        "allele",
        "allele_set",
        "provenance",
        "pmid",
        "vital_organ",
        "antigen_expression_mode",
        "intervention_type",
        "is_control_arm",
        "arm_condition_linkage",
    }


def test_cta_healthy_tissue_ms_hits_empty_when_no_healthy_hits(monkeypatch):
    import tsarina.indexing

    rows = pd.DataFrame(
        {
            "peptide": ["CANCERPEP"],
            "mhc_restriction": ["HLA-A*02:01"],
            "source_tissue": ["Melanoma"],
            "src_healthy_tissue": [False],
        }
    )
    monkeypatch.setattr(tsarina.indexing, "load_ms_evidence", lambda **kw: rows, raising=True)

    from tsarina import cta_healthy_tissue_ms_hits

    out = cta_healthy_tissue_ms_hits("PRAME")
    assert out.empty


# ── Vital-organ matcher (_is_vital_organ_tissue) ──────────────────────────────


def test_vital_organ_matcher_covers_safety_source_of_truth():
    """The MS screen must flag every tissue in the RNA-side vital vocabulary.

    Guards against drift: if a tissue is added to SAFETY_TISSUE_GROUPS or
    VITAL_TISSUE_MS_NAMES, this fails until the MS screen covers it too.
    """
    from tsarina.ms_evidence import _is_vital_organ_tissue
    from tsarina.tiers import SAFETY_TISSUE_GROUPS, VITAL_TISSUE_MS_NAMES

    source_of_truth = set().union(*SAFETY_TISSUE_GROUPS.values()) | set(VITAL_TISSUE_MS_NAMES)
    missed = sorted(name for name in source_of_truth if not _is_vital_organ_tissue(name))
    assert missed == []


@pytest.mark.parametrize(
    "tissue",
    [
        # heart
        "Heart",
        "heart muscle",
        "Cardiac muscle",
        "myocardium",
        "left ventricle myocardium",
        # lung
        "Lung",
        "pulmonary",
        # liver
        "Liver",
        "livers",
        "hepatic tissue",
        "hepatocyte",
        # pancreas
        "Pancreas",
        "pancreatic islets",
        "islets of Langerhans",
        # brain / CNS (incl. cortex spellings and subregions)
        "Brain",
        "midbrain",
        "brainstem",
        "Cerebellum",
        "cerebellar cortex",
        "Cerebral cortex",
        "frontal cortex",
        "visual cortex",
        "Central nervous system (CNS)",
        "CNS",
        "spinal cord",
        "Hippocampus",
        "hippocampal formation",
        "amygdala",
        "thalamus",
        "hypothalamus",
        "pons",
        "basal ganglia",
        "choroid plexus",
        "medulla oblongata",
        "white matter",
        "retina",
    ],
)
def test_vital_organ_matcher_true(tissue):
    from tsarina.ms_evidence import _is_vital_organ_tissue

    assert _is_vital_organ_tissue(tissue) is True


@pytest.mark.parametrize(
    "tissue",
    [
        "",
        "Blood",
        "Bone Marrow",
        "Skin",
        "Breast",
        "Colon",
        "Kidney",
        "Stomach",
        "Lymph Node",
        # non-CNS cortices must NOT masquerade as brain
        "adrenal cortex",
        "renal cortex",
        "kidney cortex",
        "ovarian cortex",
        "lymph node cortex",
        "thymic cortex",
        # bare "medulla" names adrenal/renal medulla, not brain
        "adrenal medulla",
        "renal medulla",
        # expected-tissue / unrelated
        "thymus",
        "testis",
        "ovary",
        "placenta",
        # substring traps
        "delivery",
        "striated muscle",
        "skeletal muscle",
        "gastric cardia",
        "melanoma",
    ],
)
def test_vital_organ_matcher_false(tissue):
    from tsarina.ms_evidence import _is_vital_organ_tissue

    assert _is_vital_organ_tissue(tissue) is False


def test_filter_positive_ms_observations_separates_ms_binding_and_other():
    """tsarina#199: generic positive-MS admission rejects structural, unknown,
    conflicting, negative, and binding rows by default, and keeps binding
    separate from other/structural/unknown rows."""
    from tsarina.ms_evidence import filter_positive_ms_observations

    raw = pd.DataFrame(
        [
            {
                "peptide": "MSPOS0001",
                "assay_method": "cellular MHC/mass spectrometry",
                "response_measured": "ligand presentation",
                "qualitative_measurement": "Positive",
                "source": "iedb",
                "is_binding_assay": False,
            },
            {
                "peptide": "MSLEGACY1",
                "assay_method": "cellular MHC/mass spectrometry",
                "response_measured": "ligand presentation",
                "qualitative_measurement": "Positive",
                "source": "iedb",
                "is_binding_assay": True,
            },
            {
                "peptide": "SUPPL0001",
                "assay_method": "",
                "response_measured": "",
                "qualitative_measurement": "",
                "source": "supplement",
                "is_binding_assay": False,
            },
            {
                "peptide": "GVYDGREHTV",
                "assay_method": "x-ray crystallography",
                "response_measured": "3D structure",
                "qualitative_measurement": "Positive",
                "source": "iedb",
                "is_binding_assay": False,
            },
            {
                "peptide": "MSUNK0001",
                "assay_method": "mass spectrometry",
                "response_measured": "ligand presentation",
                "qualitative_measurement": "unknown",
                "source": "iedb",
                "is_binding_assay": False,
            },
            {
                "peptide": "MSNEG0001",
                "assay_method": "mass spectrometry",
                "response_measured": "ligand presentation",
                "qualitative_measurement": "Negative",
                "source": "iedb",
                "is_binding_assay": False,
            },
            {
                "peptide": "BIND00001",
                "assay_method": "purified MHC/direct/fluorescence",
                "response_measured": "dissociation constant KD",
                "qualitative_measurement": "Positive",
                "source": "iedb",
                "is_binding_assay": True,
            },
        ]
    )

    ms_only = filter_positive_ms_observations(raw)
    assert set(ms_only["peptide"]) == {"MSPOS0001", "MSLEGACY1", "SUPPL0001"}

    ms_and_binding = filter_positive_ms_observations(raw, include_binding=True)
    assert set(ms_and_binding["peptide"]) == {"MSPOS0001", "MSLEGACY1", "SUPPL0001", "BIND00001"}
    assert "GVYDGREHTV" not in set(ms_and_binding["peptide"])
    assert "MSUNK0001" not in set(ms_and_binding["peptide"])
    assert "MSNEG0001" not in set(ms_and_binding["peptide"])

    ms_and_other = filter_positive_ms_observations(raw, include_other=True)
    assert set(ms_and_other["peptide"]) == {
        "MSPOS0001",
        "MSLEGACY1",
        "SUPPL0001",
        "GVYDGREHTV",
        "MSUNK0001",
        "MSNEG0001",
    }
    assert "BIND00001" not in set(ms_and_other["peptide"])

    all_rows = filter_positive_ms_observations(raw, include_binding=True, include_other=True)
    assert set(all_rows["peptide"]) == set(raw["peptide"])


def test_load_public_ms_hits_raw_path_uses_positive_ms_admission(monkeypatch):
    from tsarina.ms_evidence import load_public_ms_hits

    raw = pd.DataFrame(
        [
            {
                "peptide": "MSPOS0001",
                "assay_method": "mass spectrometry",
                "qualitative_measurement": "Positive",
                "source": "iedb",
            },
            {
                "peptide": "GVYDGREHTV",
                "assay_method": "x-ray crystallography",
                "qualitative_measurement": "Positive",
                "source": "iedb",
            },
            {
                "peptide": "BIND00001",
                "assay_method": "purified MHC/direct/fluorescence",
                "response_measured": "half maximal inhibitory concentration (IC50)",
                "qualitative_measurement": "Positive",
                "source": "iedb",
            },
        ]
    )
    monkeypatch.setattr("tsarina.iedb.scan_public_ms", lambda **kwargs: raw.copy())

    default_hits = load_public_ms_hits(
        peptides={"MSPOS0001", "GVYDGREHTV", "BIND00001"},
        iedb_path="/tmp/fake.csv",
    )
    assert list(default_hits["peptide"]) == ["MSPOS0001"]

    with_binding = load_public_ms_hits(
        peptides={"MSPOS0001", "GVYDGREHTV", "BIND00001"},
        iedb_path="/tmp/fake.csv",
        drop_binding_assays=False,
    )
    assert set(with_binding["peptide"]) == {"MSPOS0001", "BIND00001"}

    with_other = load_public_ms_hits(
        peptides={"MSPOS0001", "GVYDGREHTV", "BIND00001"},
        iedb_path="/tmp/fake.csv",
        include_other_assays=True,
    )
    assert set(with_other["peptide"]) == {"MSPOS0001", "GVYDGREHTV"}


def test_nonhuman_bulk_proteomics_catalog_and_species_loader(monkeypatch):
    from tsarina.ms_evidence import (
        load_species_bulk_proteomics,
        nonhuman_bulk_proteomics_catalog,
    )

    mouse_sources = nonhuman_bulk_proteomics_catalog("mouse")
    assert len(mouse_sources) >= 2
    assert all(row["species"] == "Mus musculus" for row in mouse_sources)

    dog_sources = nonhuman_bulk_proteomics_catalog("dog", granularity="peptide")
    assert len(dog_sources) >= 1
    assert all(row["species"] == "Canis lupus familiaris" for row in dog_sources)

    captured: dict = {}

    def _fake_load_bulk(**kwargs):
        captured.update(kwargs)
        return pd.DataFrame(
            [
                {
                    "gene_name": "Magea4",
                    "species": "Mus musculus",
                    "abundance_percentile": 85.0,
                }
            ]
        )

    monkeypatch.setattr("hitlist.load_bulk_proteomics", _fake_load_bulk)
    df = load_species_bulk_proteomics("mouse", gene_name="Magea4", abundance_percentile_min=50.0)
    assert captured["species"] == "Mus musculus"
    assert captured["gene_name"] == "Magea4"
    assert captured["abundance_percentile_min"] == 50.0
    assert df.attrs["species_context"]["host_species"] == "Mus musculus"
    assert len(df) == 1

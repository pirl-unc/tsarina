import pandas as pd
import pytest

from tsarina.hpa import enrich_hpa_evidence


@pytest.mark.parametrize("option", ["hpa_rna_path", "hpa_protein_path"])
def test_unsupported_hpa_file_is_rejected(option, tmp_path):
    with pytest.raises(ValueError, match=option):
        enrich_hpa_evidence(pd.DataFrame(), **{option: tmp_path / "unused.tsv"})


def test_reject_unsupported_paths_before_reading_bulk_file(tmp_path):
    with pytest.raises(ValueError, match=r"hpa_rna_path.*hpa_protein_path"):
        enrich_hpa_evidence(
            pd.DataFrame(),
            hpa_bulk_path=tmp_path / "missing.tsv",
            hpa_rna_path="",
            hpa_protein_path="unused.tsv",
        )


def test_preloaded_hpa_columns_still_work():
    genes = pd.DataFrame(
        {"gene_name": ["X"], "gene_id_stripped": ["ID1"], "RNA tissue specific nTPM": ["testis: 2"]}
    )
    result = enrich_hpa_evidence(genes)
    assert result.loc[0, "rna_tissue_ntpm_map"] == {"testis": 2.0}

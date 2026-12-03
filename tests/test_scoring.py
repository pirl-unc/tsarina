import shutil
import sys
from types import SimpleNamespace

import pandas as pd
import pytest

from tsarina.scoring import (
    AFFINITY_THRESHOLDS_NM,
    PRESENTATION_PERCENTILE_THRESHOLDS,
    PRESENTATION_SCORE_THRESHOLDS,
)


def test_affinity_thresholds_are_sorted():
    assert list(AFFINITY_THRESHOLDS_NM) == sorted(AFFINITY_THRESHOLDS_NM)


def test_presentation_score_thresholds_are_sorted():
    assert list(PRESENTATION_SCORE_THRESHOLDS) == sorted(PRESENTATION_SCORE_THRESHOLDS)


def test_presentation_percentile_thresholds_are_sorted():
    assert list(PRESENTATION_PERCENTILE_THRESHOLDS) == sorted(PRESENTATION_PERCENTILE_THRESHOLDS)


def test_mhcflurry_import_error(monkeypatch):
    """Verify that score_presentation raises ImportError with helpful
    message if MHCflurry is not installed."""
    import builtins

    import tsarina.scoring as scoring

    monkeypatch.setattr(scoring, "_MHCFLURRY_PRESENTATION_PREDICTOR", None)
    real_import = builtins.__import__

    def _block_mhcflurry(name, *args, **kwargs):
        if name == "mhcflurry" or name.startswith("mhcflurry."):
            raise ImportError("No module named 'mhcflurry'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_mhcflurry)
    from tsarina.scoring import score_presentation

    with pytest.raises(ImportError, match="MHCflurry is required") as excinfo:
        score_presentation(peptides=["SLYNTVATL"], alleles=["HLA-A*02:01"])
    assert sys.executable in str(excinfo.value)


def test_non_mhcflurry_predictor_import_error_mentions_topiary(monkeypatch):
    """Non-MHCflurry predictors still use topiary/mhctools."""
    import builtins

    real_import = builtins.__import__

    def _block_topiary(name, *args, **kwargs):
        if name == "topiary" or name.startswith("topiary."):
            raise ImportError("No module named 'topiary'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_topiary)
    from tsarina.scoring import score_presentation

    with pytest.raises(ImportError, match="Topiary is required") as excinfo:
        score_presentation(
            peptides=["SLYNTVATL"],
            alleles=["HLA-A*02:01"],
            predictor="netmhcpan",
        )
    assert sys.executable in str(excinfo.value)


def test_mhcflurry_direct_path_batches_and_falls_back_on_missing_affinity_percentile(monkeypatch):
    """Requests affinity percentiles by default, falling back cleanly when an allele lacks calibration."""
    import tsarina.scoring as scoring

    # 1. Standard alleles: include_affinity_percentile=True succeeds in a single call.
    ok_calls = []

    class CalibratedMHCflurryPredictor:
        def predict(self, *, peptides, alleles, include_affinity_percentile, verbose):
            ok_calls.append(include_affinity_percentile)
            rows = []
            for sample_name in alleles:
                for peptide in peptides:
                    rows.append(
                        {
                            "peptide": peptide,
                            "sample_name": sample_name,
                            "best_allele": sample_name,
                            "affinity": 35.4,
                            "affinity_percentile": 0.42 if include_affinity_percentile else pd.NA,
                            "presentation_score": 0.78,
                            "presentation_percentile": 0.31,
                        }
                    )
            return pd.DataFrame(rows)

    monkeypatch.setattr(
        scoring,
        "_load_mhcflurry_presentation_predictor",
        lambda: CalibratedMHCflurryPredictor(),
    )
    calibrated = scoring.score_presentation(
        peptides=["SLYNTVATL"],
        alleles=["HLA-A*02:01"],
    )
    assert ok_calls == [True]
    assert calibrated.iloc[0]["affinity_percentile"] == 0.42

    # 2. Uncalibrated exotic allele: falls back to include_affinity_percentile=False.
    calls = []

    class FakeMHCflurryPresentationPredictor:
        def predict(
            self,
            *,
            peptides,
            alleles,
            include_affinity_percentile,
            verbose,
        ):
            calls.append(
                {
                    "peptides": list(peptides),
                    "alleles": dict(alleles),
                    "include_affinity_percentile": include_affinity_percentile,
                    "verbose": verbose,
                }
            )
            if include_affinity_percentile:
                raise ValueError("missing affinity percentile calibration")
            rows = []
            for sample_name, sample_alleles in alleles.items():
                assert sample_alleles == [sample_name]
                for peptide in peptides:
                    rows.append(
                        {
                            "peptide": peptide,
                            "sample_name": sample_name,
                            "best_allele": sample_name,
                            "affinity": 86.7 if sample_name == "HLA-C*15:05" else 35.4,
                            "presentation_score": 0.78,
                            "presentation_percentile": 0.31,
                        }
                    )
            return pd.DataFrame(rows)

    monkeypatch.setattr(
        scoring,
        "_load_mhcflurry_presentation_predictor",
        lambda: FakeMHCflurryPresentationPredictor(),
    )

    out = scoring.score_presentation(
        peptides=["SLYNTVATL", "SLYNTVATL", "GILGFVFTL"],
        alleles=["HLA-A*02:01", "HLA-C*15:05", "HLA-C*15:05"],
    )

    assert len(calls) == 2
    assert calls[0]["include_affinity_percentile"] is True
    assert calls[1] == {
        "peptides": ["SLYNTVATL", "GILGFVFTL"],
        "alleles": {
            "HLA-A*02:01": ["HLA-A*02:01"],
            "HLA-C*15:05": ["HLA-C*15:05"],
        },
        "include_affinity_percentile": False,
        "verbose": 0,
    }
    assert list(out.columns) == [
        "peptide",
        "allele",
        "presentation_score",
        "presentation_percentile",
        "affinity_nm",
        "affinity_percentile",
    ]
    assert set(out["allele"]) == {"HLA-A*02:01", "HLA-C*15:05"}
    assert len(out) == 4
    assert out["affinity_percentile"].isna().all()


def test_topiary_pivot_preserves_affinity_percentile():
    import tsarina.scoring as scoring

    topiary_result = pd.DataFrame(
        [
            {
                "peptide": "SLYNTVATL",
                "allele": "HLA-A*02:01",
                "kind": "pMHC_presentation",
                "score": 0.91,
                "percentile_rank": 0.42,
                "value": pd.NA,
            },
            {
                "peptide": "SLYNTVATL",
                "allele": "HLA-A*02:01",
                "kind": "pMHC_affinity",
                "score": pd.NA,
                "percentile_rank": 0.18,
                "value": 72.5,
            },
        ]
    )

    out = scoring._pivot_topiary(topiary_result)

    assert list(out.columns) == [
        "peptide",
        "allele",
        "presentation_score",
        "presentation_percentile",
        "affinity_nm",
        "affinity_percentile",
    ]
    row = out.iloc[0]
    assert row["presentation_percentile"] == 0.42
    assert row["affinity_nm"] == 72.5
    assert row["affinity_percentile"] == 0.18


@pytest.mark.parametrize("predictor", ["netmhcpan", "netmhcpan_el", "netmhcpan_ba"])
def test_netmhcpan_selectors_use_version_detecting_factory(monkeypatch, predictor):
    """The factory's two output kinds must keep their distinct score units."""
    from tsarina.scoring import score_presentation

    calls = []
    model = object()

    def factory(**kwargs):
        calls.append(kwargs)
        return model

    class Topiary:
        def __init__(self, models, alleles):
            assert models == [model]
            assert alleles == ["HLA-A*02:01"]

        def predict_from_named_peptides(self, peptides):
            assert list(peptides.values()) == ["SLYNTVATL"]
            return pd.DataFrame(
                [
                    {
                        "peptide": "SLYNTVATL",
                        "allele": "HLA-A*02:01",
                        "kind": "pMHC_presentation",
                        "score": 0.9,
                        "percentile_rank": 0.1,
                        "value": float("nan"),
                    },
                    {
                        "peptide": "SLYNTVATL",
                        "allele": "HLA-A*02:01",
                        "kind": "pMHC_affinity",
                        "score": 0.7,
                        "percentile_rank": 0.8,
                        "value": 75.0,
                    },
                ]
            )

    monkeypatch.setitem(sys.modules, "mhctools", SimpleNamespace(NetMHCpan=factory))
    monkeypatch.setitem(sys.modules, "topiary", SimpleNamespace(TopiaryPredictor=Topiary))
    out = score_presentation(["SLYNTVATL"], ["HLA-A*02:01"], predictor=predictor)
    assert calls == [{"alleles": ["HLA-A*02:01"], "default_peptide_lengths": [9]}]
    assert out.iloc[0]["presentation_percentile"] == 0.1
    assert out.iloc[0]["affinity_nm"] == 75.0
    assert out.iloc[0]["affinity_percentile"] == 0.8


@pytest.mark.parametrize("predictor", ["netmhcpan", "netmhcpan_el"])
def test_netmhcpan_real_backend_when_installed(predictor):
    """Catch adapter API drift with the actual optional stack and binary."""
    pytest.importorskip("mhctools")
    pytest.importorskip("topiary")
    if shutil.which("netMHCpan") is None:
        pytest.skip("optional NetMHCpan executable is not installed")
    from tsarina.scoring import score_presentation

    out = score_presentation(
        ["SLYNTVATL", "AAAAAAAAA"], ["HLA-A*02:01"], predictor=predictor
    ).set_index("peptide")
    assert set(out.index) == {"SLYNTVATL", "AAAAAAAAA"}
    assert out["presentation_percentile"].between(0, 100).all()
    assert (out["affinity_nm"] > 0).all()
    assert (
        out.loc["SLYNTVATL", "presentation_percentile"]
        < out.loc["AAAAAAAAA", "presentation_percentile"]
    )

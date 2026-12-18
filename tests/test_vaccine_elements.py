"""Tests for tsarina.vaccine_elements UTR constants and codon_optimize adapter."""

from __future__ import annotations

import importlib.util
import sys
from types import SimpleNamespace

import pytest

from tsarina.vaccine_elements import UTR_3P_HBB, UTR_5P_HBB, UTRS_3P, UTRS_5P, codon_optimize


def test_hbb_utr_constants_match_refseq_lengths_and_tandem_3p():
    assert len(UTR_5P_HBB) == 50
    assert len(UTR_3P_HBB) == 134
    assert set(UTR_5P_HBB) <= set("ACGT")
    assert set(UTR_3P_HBB) <= set("ACGT")
    assert UTRS_5P == {"HBB": UTR_5P_HBB}
    assert UTRS_3P == {"HBB": UTR_3P_HBB, "HBB_FI": UTR_3P_HBB * 2}


def test_codon_optimize_wires_dnachisel_constraints_and_objective(monkeypatch):
    calls: dict[str, object] = {}

    class FakeProblem:
        def __init__(self, *, sequence, constraints, objectives, logger):
            calls["init"] = {
                "sequence": sequence,
                "constraints": constraints,
                "objectives": objectives,
                "logger": logger,
            }
            self.sequence = "ATGGCCGAG"

        def resolve_constraints(self):
            calls["resolved"] = True

        def optimize(self):
            calls["optimized"] = True

    fake_dnachisel = SimpleNamespace(
        reverse_translate=lambda aa: f"RAW_{aa}",
        EnforceTranslation=lambda: "ENFORCE_TRANSLATION",
        CodonOptimize=lambda *, species, method: ("CODON_OPT", species, method),
        DnaOptimizationProblem=FakeProblem,
    )
    monkeypatch.setitem(sys.modules, "dnachisel", fake_dnachisel)

    dna = codon_optimize("MAE", species="m_musculus")
    assert dna == "ATGGCCGAG"
    assert calls["init"] == {
        "sequence": "RAW_MAE",
        "constraints": ["ENFORCE_TRANSLATION"],
        "objectives": [("CODON_OPT", "m_musculus", "use_best_codon")],
        "logger": None,
    }
    assert calls["resolved"] is True
    assert calls["optimized"] is True


@pytest.mark.skipif(
    importlib.util.find_spec("dnachisel") is None,
    reason="dnachisel optional [vaccine] extra not installed",
)
def test_codon_optimize_real_dnachisel_preserves_exact_translation():
    from Bio.Seq import Seq

    peptide = "MAGEASLLQHLIGL"
    dna = codon_optimize(peptide, species="h_sapiens")
    assert len(dna) == 3 * len(peptide)
    assert set(dna.upper()) <= set("ACGT")
    assert str(Seq(dna).translate()) == peptide

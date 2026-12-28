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

"""Tests for `tsarina status`, `tsarina catalog`, CLI flag symmetry, and top-level exports."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

import pandas as pd
import pytest

import tsarina


def _run(*args, cache_dir):
    env = {**os.environ, "HITLIST_DATA_DIR": str(cache_dir)}
    return subprocess.run(
        [sys.executable, "-m", "tsarina.cli", *args],
        capture_output=True,
        text=True,
        env=env,
    )


def test_status_text_and_json_are_read_only(tmp_path):
    r_text = _run("status", cache_dir=tmp_path)
    assert r_text.returncode == 0, r_text.stderr
    assert f"tsarina {tsarina.__version__}" in r_text.stdout
    assert "OncoRef:" in r_text.stdout
    assert "Hitlist:" in r_text.stdout
    assert "MHCflurry:" in r_text.stdout
    assert list(tmp_path.iterdir()) == []

    r_json = _run("status", "--json", cache_dir=tmp_path)
    assert r_json.returncode == 0, r_json.stderr
    payload = json.loads(r_json.stdout)
    assert payload["tsarina_version"] == tsarina.__version__
    assert payload["oncoref"]["human_cta_count"] > 0
    assert payload["hitlist"]["observations_built"] is False
    assert payload["hitlist"]["observations_current"] is None
    assert "not built" in r_text.stdout
    assert list(tmp_path.iterdir()) == []


def test_status_inspects_pyensembl_without_initializing_a_database(monkeypatch):
    from tsarina.cli_catalog import _check_pyensembl_releases

    opened = []

    class Release:
        def __init__(self, release, species):
            self.key = (species, release)

        def installed(self):
            return self.key == ("human", 112)

        @property
        def db(self):
            opened.append(self.key)
            raise AssertionError("Opening a missing Ensembl database can download references")

    monkeypatch.setattr("pyensembl.EnsemblRelease", Release)
    status = _check_pyensembl_releases()
    assert opened == []
    assert status["cached_releases"] == {"human:112": True, "mouse:115": False}


@pytest.mark.parametrize("current,label", [(False, "stale"), (None, "unverified"), (True, "ready")])
def test_status_distinguishes_hitlist_freshness_from_selection(
    tmp_path, monkeypatch, current, label
):
    from tsarina.cli_catalog import collect_status, format_status
    from tsarina.loader import ms_evidence_provenance

    obs = tmp_path / "mhc_ligand_ms_observations.parquet"
    obs.touch()
    obs.with_name("observations_meta.json").write_text('{"n_rows": 1010, "artifact_version": 12}')
    monkeypatch.setenv("HITLIST_DATA_DIR", str(tmp_path))
    monkeypatch.setattr("hitlist.observations.observations_path", lambda: obs)
    monkeypatch.setattr("hitlist.mhc_bundle_is_current", lambda: current)
    status = collect_status()
    assert status["hitlist"]["observations_current"] is current
    text = format_status(status)
    assert f"Observations:   {label} (1,010 rows, artifact v12)" in text
    version = ms_evidence_provenance()["corpus"]["hitlist_version"]
    overlay_line = next(line for line in text.splitlines() if "MS overlay:" in line)
    assert f"Hitlist {version}" in overlay_line
    assert "selection" in overlay_line


def test_catalog_overview_and_subcommands(tmp_path):
    ov = _run("catalog", "--json", cache_dir=tmp_path)
    assert ov.returncode == 0, ov.stderr
    data = json.loads(ov.stdout)
    assert data["ctas"]["human_cta_count"] > 0
    assert "global54_abc" in data["panels"]
    assert data["mutations_count"] == len(tsarina.HOTSPOT_MUTATIONS)
    assert "hpv16" in data["viruses"]

    ctas = _run("catalog", "ctas", "--tier", "core", "--top", "5", "--json", cache_dir=tmp_path)
    assert ctas.returncode == 0, ctas.stderr
    cta_data = json.loads(ctas.stdout)
    assert cta_data["shown"] == 5
    assert all(row["tier"] == "core" for row in cta_data["ctas"])
    assert all("sex_restriction_code" in row for row in cta_data["ctas"])

    all_human = _run("catalog", "ctas", "--top", "500", "--json", cache_dir=tmp_path)
    assert all_human.returncode == 0, all_human.stderr
    human_by_label = {row["label"]: row for row in json.loads(all_human.stdout)["ctas"]}
    assert "SLLMWITQC" in human_by_label["CTAG2"].get("clinical_cleared_epitopes", [])
    assert float(human_by_label["MAGEA6"]["unsafe_near_self_1mm_pct"]) > 50.0

    for sp in ("mouse", "dog"):
        sp_res = _run("catalog", "ctas", "--species", sp, "--json", cache_dir=tmp_path)
        assert sp_res.returncode == 0, sp_res.stderr
        sp_data = json.loads(sp_res.stdout)
        assert sp_data["total"] >= 1
        assert sp_data["coverage"]["selection_status"] == "evaluated"
        assert all(row["category"] == "CTA" for row in sp_data["ctas"])

    panels = _run("catalog", "panels", cache_dir=tmp_path)
    assert panels.returncode == 0, panels.stderr
    assert "global54_abc" in panels.stdout

    panel_detail = _run("catalog", "panels", "--panel", "iedb27_ab", "--json", cache_dir=tmp_path)
    assert panel_detail.returncode == 0, panel_detail.stderr
    pd_json = json.loads(panel_detail.stdout)
    assert pd_json["panel"] == "iedb27_ab"
    assert len(pd_json["alleles"]) == 27

    bad_panel = _run("catalog", "panels", "--panel", "not_a_panel", cache_dir=tmp_path)
    assert bad_panel.returncode == 1
    assert "unknown panel" in bad_panel.stderr.lower()

    muts = _run("catalog", "mutations", "--json", cache_dir=tmp_path)
    assert muts.returncode == 0, muts.stderr
    assert any(m["label"] == "KRAS G12D" for m in json.loads(muts.stdout))

    virs = _run("catalog", "viruses", "--json", cache_dir=tmp_path)
    assert virs.returncode == 0, virs.stderr
    assert any(v["key"] == "hpv16" for v in json.loads(virs.stdout))


def test_cli_allele_flag_symmetry_and_grouped_panel_help():
    from tsarina import cli_hits, cli_personalize, cli_spanning

    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd")
    p_pers = cli_personalize.build_parser(sub)
    p_hits = cli_hits.build_parser(sub)
    p_panel = cli_spanning.build_parser(sub)

    assert p_pers.parse_args(["--alleles", "HLA-A02:01"]).hla == ["HLA-A02:01"]
    assert p_hits.parse_args(["--gene", "PRAME", "--hla", "HLA-A*02:01", "--top", "5"]).allele == [
        "HLA-A*02:01"
    ]
    assert p_hits.parse_args(["--gene", "PRAME", "--alleles", "HLA-A*02:01"]).allele == [
        "HLA-A*02:01"
    ]
    assert p_panel.parse_args(["--hla", "HLA-A*02:01"]).alleles == ["HLA-A*02:01"]

    panel_help = p_panel.format_help()
    assert "CTA selection and ranking:" in panel_help
    assert "HLA panel and peptide enumeration:" in panel_help
    assert "MS evidence tiers and presentation scoring:" in panel_help

    pers_help = p_pers.format_help()
    assert "Target inputs:" in pers_help
    assert "Species, sex, and safety gates:" in pers_help
    assert "MS evidence and presentation scoring:" in pers_help
    assert "Output and formatting:" in pers_help

    hits_help = p_hits.format_help()
    assert "Target protein:" in hits_help
    assert "Restriction and assay filters:" in hits_help
    assert "MS evidence sources and scoring:" in hits_help
    assert "Mode switches and output:" in hits_help


def test_top_level_docstring_and_cli_help_are_structured(tmp_path):
    doc = tsarina.__doc__ or ""
    assert "Headline workflows" in doc
    assert "Target & allele catalogs" in doc
    assert "personalized_targets" in doc
    assert "spanning_pmhc_set" in doc
    assert "oncoref" in doc and "hitlist" in doc

    top_help = _run("--help", cache_dir=tmp_path)
    assert top_help.returncode == 0
    assert "fusion" in top_help.stdout.lower()


def test_top_level_headline_exports_are_available_and_in_all():
    for name in (
        "spanning_pmhc_set",
        "design_vaccine",
        "VaccineConfig",
        "CTA_selection_coverage",
        "discover_mutant_ligands",
        "nonhuman_bulk_proteomics_catalog",
        "load_species_bulk_proteomics",
    ):
        assert name in tsarina.__all__
        assert hasattr(tsarina, name)


def test_build_mhc_bundle_and_observations_alias_cli(monkeypatch, capsys, tmp_path):
    from tsarina.cli import main

    calls: list[dict] = []

    def _fake_ensure(*, force=False, verbose=True, report_current=False):
        calls.append({"force": force, "verbose": verbose, "report_current": report_current})
        return tmp_path / "mhc_ligand_ms_observations.parquet"

    monkeypatch.setattr("tsarina.indexing.ensure_index_built", _fake_ensure)

    monkeypatch.setattr("sys.argv", ["tsarina", "build", "mhc-bundle", "--force"])
    main()
    out1 = capsys.readouterr().out
    assert "MHC bundle index:" in out1
    assert calls[-1] == {"force": True, "verbose": True, "report_current": True}

    monkeypatch.setattr("sys.argv", ["tsarina", "build", "observations"])
    main()
    out2 = capsys.readouterr().out
    assert "MHC bundle index:" in out2
    assert calls[-1] == {"force": False, "verbose": True, "report_current": True}


def test_catalog_mutations_discover_and_targeted_cli(monkeypatch, capsys):
    from tsarina.cli import main

    sample = pd.DataFrame(
        [
            {
                "peptide": "VVVGADGVGK",
                "wt_peptide": "VVVGAGGVGK",
                "gene": "KRAS",
                "mutation": "G12D",
                "n_pmids": 2,
                "n_ex_vivo_observations": 1,
                "n_endogenous_observations": 1,
                "n_engineered_antigen_observations": 0,
                "n_healthy_observations": 0,
                "wt_n_healthy_observations": 2,
                "wt_n_vital_organ_observations": 1,
                "is_isobaric_il": False,
                "deamidation_disposition": "not_applicable",
                "is_cedar_mutant": True,
                "alleles": "HLA-A*11:01",
            }
        ]
    )
    seen = {}

    def _fake_discover(**kwargs):
        seen.clear()
        seen.update(kwargs)
        return sample.copy()

    monkeypatch.setattr("tsarina.mutations.discover_mutant_ligands", _fake_discover)

    monkeypatch.setattr(
        "sys.argv",
        [
            "tsarina",
            "catalog",
            "mutations",
            "--mutation",
            "KRAS G12D",
            "--class",
            "I",
            "--allele",
            "HLA-A*11:01",
            "--no-exclude-isobaric-il",
            "--endogenous-only",
            "--evidence-package",
            "/tmp/pkg",
        ],
    )
    main()
    out = capsys.readouterr().out
    assert "VVVGADGVGK" in out
    assert "KRAS" in out
    assert "wt_vital" in out
    assert "il_iso" in out
    assert "deam" in out
    assert seen["mutations"] == ["KRAS G12D"]
    assert seen["mhc_class"] == "I"
    assert seen["requested_alleles"] == ["HLA-A*11:01"]
    assert seen["exclude_isobaric_il"] is False
    assert seen["endogenous_only"] is True
    assert seen["evidence_package"] == "/tmp/pkg"

    monkeypatch.setattr(
        "sys.argv",
        ["tsarina", "catalog", "mutations", "--discover", "--min-pmids", "3", "--format", "csv"],
    )
    main()
    csv_out = capsys.readouterr().out
    assert "peptide,wt_peptide,gene,mutation" in csv_out
    assert "VVVGADGVGK,VVVGAGGVGK,KRAS,G12D" in csv_out
    assert seen["mutations"] is None
    assert seen["mhc_class"] == "I"
    assert seen["requested_alleles"] is None
    assert seen["exclude_isobaric_il"] is None
    assert seen["min_pmids"] == 3
    assert seen["exclude_healthy"] is True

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

"""Generate peptides from CTA protein sequences and check CTA exclusivity.

Requires the ``pyensembl`` package (install with ``pip install tsarina[peptides]``).

Typical usage::

    from tsarina.peptides import cta_peptides, cta_exclusive_peptides

    # All 8-11mer peptides from expressed CTAs
    df = cta_peptides()

    # Only peptides found exclusively in CTA proteins (not in any non-CTA protein)
    exclusive = cta_exclusive_peptides()
"""

from __future__ import annotations

import sys
from collections.abc import Callable, Iterable, Iterator
from functools import lru_cache
from typing import TextIO, Union

import pandas as pd

AA20 = set("ACDEFGHIKLMNPQRSTVWY")

DEFAULT_PEPTIDE_LENGTHS = (8, 9, 10, 11)


def canonical_transcript_rank(transcript: object, sequence: str) -> tuple[int, int, int]:
    """Rank a translated coding transcript for canonical-isoform selection.

    Prefers PyEnsembl 2.47+ GTF tags in biological priority order:
    ``MANE_Select`` > ``Ensembl_canonical`` > longest coding sequence.
    Falls back cleanly to longest coding sequence on older PyEnsembl releases,
    unannotated releases, or mock transcript objects lacking tag properties.
    """
    return (
        1 if bool(getattr(transcript, "is_mane_select", False)) else 0,
        1 if bool(getattr(transcript, "is_ensembl_canonical", False)) else 0,
        len(sequence),
    )


def _report_progress(on_progress: Callable[[str], None] | None, message: str) -> None:
    if on_progress is not None:
        on_progress(message)


def _progress_iter(
    values: Iterable,
    *,
    desc: str,
    progress_bar: bool,
    progress_file: TextIO | None,
) -> Iterator:
    if not progress_bar:
        yield from values
        return

    from tqdm import tqdm

    yield from tqdm(values, desc=desc, unit="gene", file=progress_file or sys.stderr, leave=False)


def _split_semicolon_values(value: object) -> list[str]:
    if not isinstance(value, str):
        return []
    return [part.strip() for part in value.split(";") if part.strip()]


def _cta_gene_ids_for_names(gene_names: Iterable[str] | None) -> list[str]:
    from .gene_sets import CTA_gene_ids

    all_cta_ids = CTA_gene_ids()
    if gene_names is None:
        return sorted(all_cta_ids)

    wanted = {str(name).strip() for name in gene_names if str(name).strip()}
    if not wanted:
        return []

    from .loader import cta_dataframe

    df = cta_dataframe()
    if "Symbol" not in df.columns or "Ensembl_Gene_ID" not in df.columns:
        return []

    selected: set[str] = set()
    for symbol_cell, id_cell in df[["Symbol", "Ensembl_Gene_ID"]].itertuples(
        index=False,
        name=None,
    ):
        if wanted.isdisjoint(_split_semicolon_values(symbol_cell)):
            continue
        selected.update(
            gene_id for gene_id in _split_semicolon_values(id_cell) if gene_id in all_cta_ids
        )
    return sorted(selected)


@lru_cache(maxsize=4)
def non_cta_gene_ids_for_release(ensembl_release: int) -> frozenset[str]:
    """Cached frozenset of non-CTA Ensembl gene IDs for a release.

    Pre-building the frozenset means downstream
    :func:`hitlist.proteome.proteome_kmer_set` calls reuse a single
    hashable instance rather than rebuilding from the mutable
    ``CTA_partition_gene_ids(...).non_cta`` set on every call.  The
    CTA / non-CTA partition is tsarina-specific so it stays here; the
    proteome walk itself is delegated to hitlist.
    """
    from .partition import CTA_partition_gene_ids

    return frozenset(CTA_partition_gene_ids(ensembl_release).non_cta)


@lru_cache(maxsize=4)
def cta_gene_ids_for_release(ensembl_release: int) -> frozenset[str]:
    """Cached frozenset of CTA Ensembl gene IDs for a release."""
    from .partition import CTA_partition_gene_ids

    return frozenset(CTA_partition_gene_ids(ensembl_release).cta)


def proteome_kmers(
    sequences: dict[str, str] | list[str] | tuple[str, ...],
    lengths: tuple[int, ...],
) -> frozenset[str]:
    """Extract all contiguous k-mers of ``lengths`` from *sequences*."""
    values = sequences.values() if isinstance(sequences, dict) else sequences
    kmers: set[str] = set()
    for seq in values:
        if not seq:
            continue
        seq_str = str(seq)
        n = len(seq_str)
        for k in lengths:
            for i in range(n - k + 1):
                kmers.add(seq_str[i : i + k])
    return frozenset(kmers)


def gene_peptides(
    gene_ids: Iterable[str],
    ensembl_release: int = 112,
    lengths: tuple[int, ...] = DEFAULT_PEPTIDE_LENGTHS,
    flank_length: int = 15,
    progress_bar: bool = False,
    progress_file: TextIO | None = None,
    progress_desc: str = "Genes",
    *,
    species: str = "human",
) -> pd.DataFrame:
    """Generate all peptides from the canonical coding protein of each gene.

    Prefers OncoRef's representative transcript when present, then PyEnsembl
    ``MANE_Select`` > ``Ensembl_canonical`` > longest coding sequence.
    Membership-agnostic counterpart of :func:`cta_peptides`: the caller names
    the genes, so evidence can be computed for genes outside the current CTA
    selection without implying they are CTAs. Genes absent from the release or
    without a coding protein contribute no rows.

    Returns the same columns as :func:`cta_peptides`.
    """
    from pyensembl import EnsemblRelease

    from .gene_sets import is_coding_transcript

    is_human = str(species).strip().lower() in ("human", "homo_sapiens", "homo sapiens")
    ensembl = (
        EnsemblRelease(ensembl_release)
        if is_human
        else EnsemblRelease(ensembl_release, species=species)
    )
    from .cta_selection import selection_representative_transcripts

    symbols: dict[str, str] = {}
    rep_transcripts_by_gene: dict[str, tuple[str, ...]] = {}
    if is_human:
        from .loader import cta_dataframe

        evidence = cta_dataframe()
        symbols = dict(zip(evidence.Ensembl_Gene_ID, evidence.Symbol))
        rep_transcripts_by_gene = selection_representative_transcripts(species="human")
    else:
        try:
            rep_transcripts_by_gene = selection_representative_transcripts(species=species)
        except (ValueError, KeyError):
            rep_transcripts_by_gene = {}

    rows: list[dict] = []
    for gene_id in _progress_iter(
        list(gene_ids),
        desc=progress_desc,
        progress_bar=progress_bar,
        progress_file=progress_file,
    ):
        try:
            gene = ensembl.gene_by_id(gene_id)
        except ValueError:
            continue

        # Prefer OncoRef's representative / clinically cleared coding transcript
        # when present in the requested Ensembl release (e.g., CTAG2 LAGE-1a
        # ENST00000369585 carrying SLLMWITQC over longer unverified LAGE-1b
        # ENST00000247306); otherwise prefer MANE_Select > Ensembl_canonical >
        # longest coding transcript.
        preferred_ids = set(rep_transcripts_by_gene.get(gene_id, ()))
        best_transcript = None
        best_rank: tuple[int, int, int, int] | None = None
        for t in gene.transcripts:
            if not is_coding_transcript(t):
                continue
            try:
                seq = t.protein_sequence
            except (ValueError, KeyError, TypeError):
                # pyensembl raises these for transcripts lacking a usable
                # translation; let unexpected errors surface rather than
                # silently dropping the transcript.
                continue
            if not seq:
                continue
            tid = str(getattr(t, "id", "")).split(".")[0]
            rank = (1 if tid in preferred_ids else 0, *canonical_transcript_rank(t, seq))
            if best_rank is None or rank > best_rank:
                best_transcript = t
                best_rank = rank

        if best_transcript is None:
            continue

        protein = best_transcript.protein_sequence
        if not protein:
            continue

        for k in lengths:
            for i in range(len(protein) - k + 1):
                pep = protein[i : i + k]
                if not set(pep).issubset(AA20):
                    continue
                n_flank = protein[max(0, i - flank_length) : i]
                c_flank = protein[i + k : i + k + flank_length]
                rows.append(
                    {
                        "gene_name": symbols.get(gene_id) or gene.name or gene_id,
                        "gene_id": gene_id,
                        "transcript_id": best_transcript.id,
                        "peptide": pep,
                        "length": k,
                        "start": i + 1,
                        "end": i + k,
                        "n_flank": n_flank,
                        "c_flank": c_flank,
                    }
                )

    return pd.DataFrame(rows)


def cta_peptides(
    ensembl_release: int = 112,
    lengths: tuple[int, ...] = DEFAULT_PEPTIDE_LENGTHS,
    flank_length: int = 15,
    gene_names: Iterable[str] | None = None,
    on_progress: Callable[[str], None] | None = None,
    progress_bar: bool = False,
    progress_file: TextIO | None = None,
) -> pd.DataFrame:
    """Generate all peptides from expressed CTA canonical protein sequences.

    Parameters
    ----------
    ensembl_release
        Ensembl release for protein sequences (default 112).
    lengths
        Peptide lengths to generate (default 8, 9, 10, 11).
    flank_length
        Number of flanking residues to include for processing prediction
        (default 15).
    gene_names
        Optional CTA gene symbols to enumerate. Defaults to all expressed CTAs.
    on_progress
        Optional progress callback.
    progress_bar
        If True, show a tqdm bar while walking CTA genes.
    progress_file
        File handle for tqdm output. Defaults to ``sys.stderr``.

    Returns
    -------
    pd.DataFrame
        Columns: ``gene_name``, ``gene_id``, ``transcript_id``,
        ``peptide``, ``length``, ``start`` (1-based), ``end``,
        ``n_flank``, ``c_flank``.
    """
    cta_ids = _cta_gene_ids_for_names(gene_names)
    _report_progress(
        on_progress,
        f"Generating CTA peptide candidates from {len(cta_ids)} CTA genes "
        f"(Ensembl {ensembl_release})...",
    )
    out = gene_peptides(
        cta_ids,
        ensembl_release=ensembl_release,
        lengths=lengths,
        flank_length=flank_length,
        progress_bar=progress_bar,
        progress_file=progress_file,
        progress_desc="CTA genes",
    )
    from .cta_selection import selection_provenance

    out.attrs.update(selection_provenance(ensembl_release=ensembl_release))
    _report_progress(
        on_progress,
        f"Generated {len(out)} CTA peptide rows "
        f"({out['peptide'].nunique() if not out.empty else 0} unique peptides).",
    )
    return out


def _non_cta_overlapping_peptides(
    candidate_peptides: set[str],
    *,
    ensembl_release: int,
    lengths: tuple[int, ...],
    on_progress: Callable[[str], None] | None = None,
    progress_bar: bool = False,
    progress_file: TextIO | None = None,
) -> set[str]:
    """Find candidate peptides that appear in non-CTA protein-coding transcripts.

    This intentionally streams non-CTA proteins and checks membership in the
    CTA candidate set. It avoids building hitlist's full human k-mer posting
    index when tsarina only needs to subtract a much smaller set of CTA
    candidate peptides.
    """
    if not candidate_peptides:
        return set()

    non_cta_gene_ids = sorted(non_cta_gene_ids_for_release(ensembl_release))
    _report_progress(
        on_progress,
        f"Scanning {len(non_cta_gene_ids)} non-CTA genes for overlapping "
        f"{','.join(str(length) for length in lengths)}-mers...",
    )
    seen = reference_overlapping_peptides(
        candidate_peptides,
        ensembl_release=ensembl_release,
        lengths=lengths,
        gene_ids=non_cta_gene_ids,
        progress_bar=progress_bar,
        progress_file=progress_file,
    )
    _report_progress(
        on_progress,
        f"Found {len(seen)} CTA candidate peptides that also occur in non-CTA proteins.",
    )
    return seen


def reference_overlapping_peptides(
    candidate_peptides: set[str],
    *,
    ensembl_release: int,
    lengths: tuple[int, ...],
    gene_ids: Iterable[str] | None = None,
    exclude_gene_ids: set[str] | frozenset[str] | None = None,
    species: str = "human",
    progress_bar: bool = False,
    progress_file: TextIO | None = None,
) -> set[str]:
    """Stream coding translations and retain only overlaps with the candidates.

    With no gene subset, screen every coding gene (minus ``exclude_gene_ids``
    when provided), including germline IG/TR segments. Memory scales with the
    candidate set rather than the full k-mer universe. Every coding isoform is
    checked.
    """
    if not candidate_peptides:
        return set()

    from pyensembl import EnsemblRelease

    from .gene_sets import CODING_GENE_BIOTYPES, is_coding_gene, is_coding_transcript

    is_human = str(species).strip().lower() in ("human", "homo_sapiens", "homo sapiens")
    ensembl = (
        EnsemblRelease(ensembl_release)
        if is_human
        else EnsemblRelease(ensembl_release, species=species)
    )
    excluded = frozenset(exclude_gene_ids) if exclude_gene_ids else frozenset()
    allowed_genes = frozenset(gene_ids) if gene_ids is not None else None

    # Fast bulk path for real pyensembl releases: one SQLite CDS query + direct
    # protein FASTA scan (avoids ~20k per-gene SQLite round-trips, ~100x faster).
    db_obj = getattr(ensembl, "db", None)
    db_path = getattr(db_obj, "local_db_path", None) if db_obj is not None else None
    prot_seqs_obj = getattr(ensembl, "protein_sequences", None)
    fasta_dict = (
        getattr(prot_seqs_obj, "fasta_dictionary", None) if prot_seqs_obj is not None else None
    )
    if isinstance(db_path, str) and isinstance(fasta_dict, dict) and fasta_dict:
        import sqlite3

        try:
            con = sqlite3.connect(db_path)
            try:
                cds_rows = con.execute(
                    "SELECT DISTINCT protein_id, gene_id, gene_biotype, transcript_biotype "
                    "FROM CDS WHERE protein_id != ''"
                ).fetchall()
            finally:
                con.close()
        except sqlite3.Error:
            cds_rows = None

        if cds_rows is not None:
            target_pids: set[str] = set()
            for pid, gid, g_bio, t_bio in cds_rows:
                if excluded and gid in excluded:
                    continue
                if allowed_genes is not None:
                    if gid not in allowed_genes:
                        continue
                elif str(g_bio) not in CODING_GENE_BIOTYPES:
                    continue
                if str(t_bio) not in CODING_GENE_BIOTYPES:
                    continue
                target_pids.add(pid)
                if "." in pid:
                    target_pids.add(pid.split(".", 1)[0])

            seqs_to_scan = [
                seq
                for pid, seq in fasta_dict.items()
                if seq and (pid in target_pids or pid.split(".", 1)[0] in target_pids)
            ]
            seen: set[str] = set()
            try:
                import importlib

                ac = importlib.import_module("ahocorasick")
            except ImportError:
                ac = None

            if ac is not None:
                automaton = ac.Automaton()
                for pep in candidate_peptides:
                    if pep and len(pep) in lengths:
                        automaton.add_word(pep, pep)
                automaton.make_automaton()
                for protein in seqs_to_scan:
                    for _, matched in automaton.iter(protein):
                        seen.add(matched)
                    if len(seen) == len(candidate_peptides):
                        break
            else:
                for protein in seqs_to_scan:
                    protein_len = len(protein)
                    for length in lengths:
                        end = protein_len - length + 1
                        for i in range(end):
                            peptide = protein[i : i + length]
                            if peptide in candidate_peptides:
                                seen.add(peptide)
                    if len(seen) == len(candidate_peptides):
                        break
            return seen

    def reference_genes():
        if gene_ids is None:
            for gene in ensembl.genes():
                if excluded and gene.id in excluded:
                    continue
                if is_coding_gene(gene):
                    yield gene
        else:
            for gene_id in gene_ids:
                if excluded and gene_id in excluded:
                    continue
                try:
                    yield ensembl.gene_by_id(gene_id)
                except ValueError:
                    continue

    seen: set[str] = set()
    for gene in _progress_iter(
        reference_genes(),
        desc=f"{species} genes" if gene_ids is None else "Non-CTA genes",
        progress_bar=progress_bar,
        progress_file=progress_file,
    ):
        for transcript in gene.transcripts:
            if not is_coding_transcript(transcript):
                continue
            try:
                protein = transcript.protein_sequence
            except (ValueError, KeyError, TypeError):
                # pyensembl raises these for transcripts lacking a usable
                # translation. Narrowed deliberately: silently swallowing every
                # error here could let a reference-human peptide pass as
                # exclusive when it is not.
                continue
            if not protein:
                continue
            protein_len = len(protein)
            for length in lengths:
                end = protein_len - length + 1
                for i in range(end):
                    peptide = protein[i : i + length]
                    if peptide in candidate_peptides:
                        seen.add(peptide)
        if len(seen) == len(candidate_peptides):
            break

    return seen


def cta_exclusive_peptides(
    ensembl_release: int = 112,
    lengths: tuple[int, ...] = DEFAULT_PEPTIDE_LENGTHS,
    gene_names: Iterable[str] | None = None,
    on_progress: Callable[[str], None] | None = None,
    progress_bar: bool = False,
    progress_file: TextIO | None = None,
) -> pd.DataFrame:
    """Return CTA peptides that do NOT appear in any non-CTA protein.

    This filters the output of :func:`cta_peptides` to only include
    peptides whose sequence is exclusive to CTA proteins -- i.e., the
    peptide is not found as a substring of any non-CTA protein-coding
    transcript sequence.

    Parameters
    ----------
    ensembl_release
        Ensembl release (default 112).
    lengths
        Peptide lengths to generate (default 8, 9, 10, 11).
    gene_names
        Optional CTA gene symbols to enumerate. Defaults to all expressed CTAs.
    on_progress
        Optional progress callback.
    progress_bar
        If True, show tqdm bars while walking CTA and non-CTA genes.
    progress_file
        File handle for tqdm output. Defaults to ``sys.stderr``.

    Returns
    -------
    pd.DataFrame
        Same columns as :func:`cta_peptides`, filtered to exclusive peptides.

    Notes
    -----
    The non-CTA background scan is candidate-driven: tsarina first generates
    CTA k-mers, then streams non-CTA protein-coding transcripts and records
    only overlaps with those CTA candidates. This avoids building a full human
    k-mer posting index when the caller only needs to subtract CTA overlaps.
    """
    cta_df = cta_peptides(
        ensembl_release=ensembl_release,
        lengths=lengths,
        gene_names=gene_names,
        on_progress=on_progress,
        progress_bar=progress_bar,
        progress_file=progress_file,
    )
    if cta_df.empty:
        return cta_df

    candidate_peptides = set(cta_df["peptide"])
    noncta_peptides = _non_cta_overlapping_peptides(
        candidate_peptides,
        ensembl_release=ensembl_release,
        lengths=tuple(lengths),
        on_progress=on_progress,
        progress_bar=progress_bar,
        progress_file=progress_file,
    )
    mask = ~cta_df["peptide"].isin(noncta_peptides)
    out = cta_df[mask].reset_index(drop=True)
    _report_progress(
        on_progress,
        f"CTA exclusivity filter kept {len(out)} peptide rows "
        f"({out['peptide'].nunique() if not out.empty else 0} unique peptides).",
    )
    return out


def build_pmhc_table(
    peptide_df: pd.DataFrame,
    alleles: Union[list[str], None] = None,
) -> pd.DataFrame:
    """Combine a peptide DataFrame with an allele panel to produce a pMHC table.

    Parameters
    ----------
    peptide_df
        DataFrame with at least a ``peptide`` column (and typically
        ``gene_name``, ``gene_id``, etc.).
    alleles
        List of HLA allele names.  If None, uses the IEDB-27 panel.

    Returns
    -------
    pd.DataFrame
        Cross-product of peptides and alleles, with an ``allele`` column added.
    """
    if alleles is None:
        from .alleles import IEDB27_AB

        alleles = IEDB27_AB

    allele_df = pd.DataFrame({"allele": alleles, "_key": 1})
    peptide_cross = peptide_df.assign(_key=1)
    result = peptide_cross.merge(allele_df, on="_key").drop(columns="_key")
    return result

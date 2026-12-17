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

"""CTA helpers.

Default membership follows OncoRef's unified :mod:`oncoref.antigens` catalog
via :mod:`tsarina.cta_selection`. Historical HPA-axis and low-expression
helpers remain lazy compatibility aliases of ``oncoref.cta`` so modern code
paths never eagerly import ``oncoref._legacy.cta``.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import TYPE_CHECKING

import pandas as pd
from hitlist.proteome import ENSEMBL_CODING_GENE_BIOTYPES as _hitlist_coding_gene_biotypes

from .cta_selection import (
    resolve_antigen_symbol,
    selection_flag_gene_ids,
    selection_flag_gene_names,
    selection_gene_ids,
    selection_gene_names,
    selection_symbol_for_alias,
)
from .loader import cta_dataframe

if TYPE_CHECKING:
    from oncoref.cta import (
        cta_clinical_target_gene_ids as CTA_clinical_target_gene_ids,
    )
    from oncoref.cta import (
        cta_clinical_target_gene_names as CTA_clinical_target_gene_names,
    )
    from oncoref.cta import (
        cta_never_expressed_gene_ids as CTA_never_expressed_gene_ids,
    )
    from oncoref.cta import (
        cta_never_expressed_gene_names as CTA_never_expressed_gene_names,
    )
    from oncoref.cta import (
        cta_placental_restricted_gene_ids as CTA_placental_restricted_gene_ids,
    )
    from oncoref.cta import (
        cta_placental_restricted_gene_names as CTA_placental_restricted_gene_names,
    )
    from oncoref.cta import (
        cta_relaxed_reproductive_gene_ids as CTA_relaxed_reproductive_gene_ids,
    )
    from oncoref.cta import (
        cta_relaxed_reproductive_gene_names as CTA_relaxed_reproductive_gene_names,
    )
    from oncoref.cta import (
        cta_testis_restricted_gene_ids as CTA_testis_restricted_gene_ids,
    )
    from oncoref.cta import (
        cta_testis_restricted_gene_names as CTA_testis_restricted_gene_names,
    )

__all__ = [
    "CODING_GENE_BIOTYPES",
    "CTA_by_axes",
    "CTA_by_tier",
    "CTA_cancer_antigen_gene_ids",
    "CTA_cancer_antigen_gene_names",
    "CTA_clinical_target_gene_ids",
    "CTA_clinical_target_gene_names",
    "CTA_excluded_gene_ids",
    "CTA_excluded_gene_names",
    "CTA_filtered_gene_ids",
    "CTA_filtered_gene_names",
    "CTA_gene_ids",
    "CTA_gene_names",
    "CTA_never_expressed_gene_ids",
    "CTA_never_expressed_gene_names",
    "CTA_placental_restricted_gene_ids",
    "CTA_placental_restricted_gene_names",
    "CTA_relaxed_reproductive_gene_ids",
    "CTA_relaxed_reproductive_gene_names",
    "CTA_reproductive_antigen_gene_ids",
    "CTA_reproductive_antigen_gene_names",
    "CTA_target_candidate_gene_ids",
    "CTA_target_candidate_gene_names",
    "CTA_testis_restricted_gene_ids",
    "CTA_testis_restricted_gene_names",
    "CTA_unfiltered_gene_ids",
    "CTA_unfiltered_gene_names",
    "cta_symbol_for_alias",
    "is_coding_gene",
    "is_coding_transcript",
]

#: Ensembl biotypes whose genes tsarina treats as coding — the one definition of
#: "a human protein a peptide could have come from", aliased from hitlist rather
#: than restated so the two cannot drift.
#:
#: It is deliberately wider than ``protein_coding``: germline IG and TR segments
#: are translated and presented, which is why hitlist widened
#: ``proteome_kmer_set`` in 1.55.8. tsarina picked that up in the viral
#: self-subtraction path while three other sites still said ``protein_coding``,
#: so ``human_exclusive_viral_peptides`` subtracted a 20,500-gene self set while
#: the CTA / non-CTA partition covered 20,089 — a peptide matching only an IG_V
#: segment was dropped as human by one function and invisible to the other.
#:
#: Both consequences of the wider set run the safe way for a target screen: more
#: viral peptides drop out as human, and a CTA peptide that also occurs in an
#: IG/TR segment fails specificity instead of passing it.
CODING_GENE_BIOTYPES: frozenset[str] = frozenset(_hitlist_coding_gene_biotypes)


def is_coding_gene(gene: object) -> bool:
    """Whether a pyensembl gene belongs to the coding universe."""
    return str(getattr(gene, "biotype", "")) in CODING_GENE_BIOTYPES


def is_coding_transcript(transcript: object) -> bool:
    """Whether a pyensembl transcript should be translated for peptide work.

    Ensembl gives an IG_V gene's transcripts the biotype ``IG_V_gene``, not
    ``protein_coding``, so a ``protein_coding``-only transcript filter excludes
    every germline IG/TR segment even when its gene is in the universe. That
    asymmetry is why the gene-level and transcript-level filters have to share
    one vocabulary.
    """
    return str(getattr(transcript, "biotype", "")) in CODING_GENE_BIOTYPES


# Current membership is projected from upstream decisions. Explicit HPA helpers
# remain lazy compatibility aliases for historical reproducibility.
CTA_gene_names = selection_gene_names
CTA_gene_ids = selection_gene_ids
CTA_filtered_gene_names = selection_gene_names
CTA_filtered_gene_ids = selection_gene_ids


def CTA_unfiltered_gene_names():
    return selection_gene_names(category=None)


def CTA_unfiltered_gene_ids():
    return selection_gene_ids(category=None)


def CTA_excluded_gene_names():
    """Genes classified Unsafe; CA-only, RA-only, Other and unassigned stay distinct."""
    return selection_gene_names(category="Unsafe")


def CTA_excluded_gene_ids():
    return selection_gene_ids(category="Unsafe")


def CTA_by_tier(tier: str | Iterable[str], *, column: str = "Symbol") -> set[str]:
    """Return current CTA genes belonging to one or more OncoRef ``cta_tier`` values.

    Valid tiers are :data:`CTA_TIERS` (``core``, ``core_with_extended_exposure``,
    ``extended_only``).
    """
    if column == "Symbol":
        return selection_gene_names(category="CTA", cta_tier=tier)
    if column == "Ensembl_Gene_ID":
        return selection_gene_ids(category="CTA", cta_tier=tier)
    raise ValueError(f"Unsupported column {column!r}; expected 'Symbol' or 'Ensembl_Gene_ID'")


def CTA_cancer_antigen_gene_names() -> set[str]:
    """All Cancer Antigen member gene symbols (CTA + Cancer Antigen only)."""
    return selection_flag_gene_names("selection_is_cancer_antigen")


def CTA_cancer_antigen_gene_ids() -> set[str]:
    """All Cancer Antigen member Ensembl gene IDs (CTA + Cancer Antigen only)."""
    return selection_flag_gene_ids("selection_is_cancer_antigen")


def CTA_reproductive_antigen_gene_names() -> set[str]:
    """All Reproductive Antigen member gene symbols (CTA + Reproductive Antigen only)."""
    return selection_flag_gene_names("selection_is_reproductive_antigen")


def CTA_reproductive_antigen_gene_ids() -> set[str]:
    """All Reproductive Antigen member Ensembl gene IDs (CTA + Reproductive Antigen only)."""
    return selection_flag_gene_ids("selection_is_reproductive_antigen")


def CTA_target_candidate_gene_names() -> set[str]:
    """All candidate antigen member gene symbols (CA | RA union)."""
    return selection_flag_gene_names("selection_is_target_candidate")


def CTA_target_candidate_gene_ids() -> set[str]:
    """All candidate antigen member Ensembl gene IDs (CA | RA union)."""
    return selection_flag_gene_ids("selection_is_target_candidate")


_LEGACY_ONCOREF_CTA_ALIASES: dict[str, str] = {
    "CTA_never_expressed_gene_names": "cta_never_expressed_gene_names",
    "CTA_never_expressed_gene_ids": "cta_never_expressed_gene_ids",
    "CTA_relaxed_reproductive_gene_names": "cta_relaxed_reproductive_gene_names",
    "CTA_relaxed_reproductive_gene_ids": "cta_relaxed_reproductive_gene_ids",
    "CTA_testis_restricted_gene_names": "cta_testis_restricted_gene_names",
    "CTA_testis_restricted_gene_ids": "cta_testis_restricted_gene_ids",
    "CTA_placental_restricted_gene_names": "cta_placental_restricted_gene_names",
    "CTA_placental_restricted_gene_ids": "cta_placental_restricted_gene_ids",
    #: Historical clinical-target compatibility tier. It may overlap current CTA
    #: membership (for example CTAG2); subtract the current set when using a fallback.
    "CTA_clinical_target_gene_names": "cta_clinical_target_gene_names",
    "CTA_clinical_target_gene_ids": "cta_clinical_target_gene_ids",
}


def __getattr__(name: str):
    upstream_name = _LEGACY_ONCOREF_CTA_ALIASES.get(name)
    if upstream_name is not None:
        from oncoref import cta as _oncoref_cta

        value = getattr(_oncoref_cta, upstream_name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted({*globals(), *_LEGACY_ONCOREF_CTA_ALIASES})


def cta_symbol_for_alias(name):
    """Resolve current identities first, then OncoRef curated antigen aliases."""
    return selection_symbol_for_alias(name) or resolve_antigen_symbol(name)


def _filter_values(values: str | Iterable[str] | None) -> set[str] | None:
    if values is None:
        return None
    if isinstance(values, str):
        values = {values}
    return {str(value).upper() for value in values}


def _extract_values(df: pd.DataFrame, column: str) -> set[str]:
    result: set[str] = set()
    if column not in df.columns:
        return result
    for value in df[column]:
        if isinstance(value, str):
            result.update(part.strip() for part in value.split(";") if part.strip())
    return result


def CTA_by_axes(
    *,
    restriction: str | Iterable[str] | None = None,
    protein_restriction: str | Iterable[str] | None = None,
    rna_restriction: str | Iterable[str] | None = None,
    rna_restriction_level: str | Iterable[str] | None = None,
    ms_restriction: str | Iterable[str] | None = None,
    restriction_confidence: str | Iterable[str] | None = None,
    column: str = "Symbol",
    filtered_only: bool = True,
) -> set[str]:
    """Return oncoref CTAs matching HPA axes and optional Tsarina MS evidence.

    Current selected members are the default universe. ``filtered_only=False``
    includes all current decisions. HPA/MS predicates are additional explicit
    filters and never define upstream admission.
    """
    df = cta_dataframe().copy()
    if column not in df.columns or "Ensembl_Gene_ID" not in df.columns:
        return set()

    allowed_ids = CTA_gene_ids() if filtered_only else CTA_unfiltered_gene_ids()
    gene_ids = df["Ensembl_Gene_ID"].astype(str).str.split(".").str[0]
    mask = gene_ids.isin(allowed_ids)

    for axis_col, values in (
        ("restriction", restriction),
        ("protein_restriction", protein_restriction),
        ("rna_restriction", rna_restriction),
        ("rna_restriction_level", rna_restriction_level),
        ("ms_restriction", ms_restriction),
        ("restriction_confidence", restriction_confidence),
    ):
        wanted = _filter_values(values)
        if wanted is None:
            continue
        if axis_col not in df.columns:
            return set()
        mask &= df[axis_col].astype(str).str.upper().isin(wanted)

    return _extract_values(df[mask], column)

# SPDX-License-Identifier: GPL-3.0-or-later
"""One function per remote endpoint: the URL, its parameters, and its cache key.

No parsing or selection logic lives here. The pipeline stages and
``scripts/record_fixtures.py`` both call these, so the offline fixture cache
and the pipeline always agree on cache keys.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

from wingman.http import Client, Key, Result, ncbi_params

ALLIANCE = "https://www.alliancegenome.org/api"
ENSEMBL = "https://rest.ensembl.org"
FLYBASE_API = "https://api.flybase.org/api/v1.0"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

VERSION_TTL = 24 * 3600.0
LOOKUP_CHUNK = 200  # POST /lookup/id accepts 1000; expanded records are large
SEQUENCE_CHUNK = 50  # POST /sequence/id accepts at most 50
ORTHOLOG_PAGE = 1000  # orthologs per Alliance page; no fly gene is known to need a second


# ------------------------------------------------------------------ release versions


def alliance_release_info(client: Client) -> Result:
    """``{"releaseVersion": "9.2.0", "releaseDate": ...}``."""
    return client.get(f"{ALLIANCE}/releaseInfo", Key("version", "alliance"), ttl=VERSION_TTL)


def alliance_release(client: Client) -> str:
    return str(alliance_release_info(client).data["releaseVersion"])


def ensembl_release(client: Client) -> str:
    """Ensembl and Ensembl Genomes versions as one namespace, e.g. ``116.63``."""
    ensembl = client.get(f"{ENSEMBL}/info/data", Key("version", "ensembl"), ttl=VERSION_TTL)
    genomes = client.get(f"{ENSEMBL}/info/eg_version", Key("version", "ensembl_genomes"),
                         ttl=VERSION_TTL)
    return f"{max(ensembl.data['releases'])}.{genomes.data['version']}"


# -------------------------------------------------------------------------- Alliance


def alliance_search(client: Client, query: str, limit: int = 50) -> Result:
    return client.get(
        f"{ALLIANCE}/search",
        Key("alliance.search", query, f"limit={limit}", alliance_release(client)),
        params={"category": "gene_search_result", "q": query, "limit": limit},
    )


def alliance_gene(client: Client, curie: str) -> Result:
    """The gene record. A bare ID without its CURIE prefix is a cached negative (HTTP 400)."""
    return client.get(f"{ALLIANCE}/gene/{curie}",
                      Key("alliance.gene", curie, "", alliance_release(client)))


def alliance_orthologs(client: Client, curie: str, stringency: str = "stringent",
                       page: int = 1, limit: int = ORTHOLOG_PAGE) -> Result:
    """One page of orthologs; pages are numbered from 1 and hold ``limit`` records.

    A zero-result answer has no ``results`` key at all, and so does a page past the end.
    """
    options = f"stringency={stringency};page={page}"
    if limit != ORTHOLOG_PAGE:
        options += f";limit={limit}"
    return client.get(
        f"{ALLIANCE}/gene/{curie}/orthologs",
        Key("alliance.orthologs", curie, options, alliance_release(client)),
        params={"filter.stringency": stringency, "limit": limit, "page": page},
    )


# --------------------------------------------------------------------------- Ensembl


def ensembl_lookup(client: Client, gene_ids: Iterable[str]) -> dict[str, Result]:
    """Gene records with transcripts and translations (``expand=1``), one result per ID."""
    namespace = ensembl_release(client)
    return client.post_ids(
        f"{ENSEMBL}/lookup/id", gene_ids,
        lambda gene_id: Key("ensembl.lookup", gene_id, "expand=1", namespace),
        dict, params={"expand": 1}, chunk=LOOKUP_CHUNK,
    )


def ensembl_sequence(client: Client, transcript_ids: Iterable[str],
                     seq_type: str) -> dict[str, Result]:
    """Sequences for unversioned transcript IDs. ``seq_type`` is "cds" or "protein"."""
    namespace = ensembl_release(client)
    return client.post_ids(
        f"{ENSEMBL}/sequence/id", transcript_ids,
        lambda tid: Key("ensembl.sequence", tid, f"type={seq_type}", namespace),
        _by_query, params={"type": seq_type}, chunk=SEQUENCE_CHUNK,
    )


def _by_query(rows: Any) -> dict[str, Any]:
    return {row["query"]: row for row in rows}


def ensembl_xref_symbol(client: Client, ensembl_species: str, external_id: str) -> Result:
    """``[{"type": "gene", "id": ...}]``; an empty list for an unknown or wrongly prefixed ID."""
    return client.get(
        f"{ENSEMBL}/xrefs/symbol/{ensembl_species}/{external_id}",
        Key("ensembl.xref_symbol", external_id, ensembl_species, ensembl_release(client)),
    )


# --------------------------------------------------------------------------- FlyBase


def flybase_cds(client: Client, fbgn: str, release: str) -> Result:
    """One CDS record per protein isoform. ``release`` is the FlyBase data version."""
    return client.get(f"{FLYBASE_API}/sequence/id/{fbgn}/CDS",
                      Key("flybase.cds", fbgn, "", release))


# ------------------------------------------------------------------------------ NCBI
# NCBI has no release identifier, so these entries have no namespace and are
# only replaced by --refresh. Credentials are sent only if the user set them.


def ncbi_refseq_rna_uids(client: Client, gene_id: str) -> Result:
    """elink gene -> nuccore RefSeq RNA. An unknown gene has no ``linksetdbs`` key."""
    return client.get(
        f"{EUTILS}/elink.fcgi", Key("ncbi.elink_refseqrna", gene_id),
        params={"dbfrom": "gene", "db": "nuccore", "linkname": "gene_nuccore_refseqrna",
                "id": gene_id, "retmode": "json", **ncbi_params()},
    )


def ncbi_nuccore_summary(client: Client, uid: str) -> Result:
    """esummary for one nuccore UID; ``result[uid].accessionversion`` is the accession."""
    return client.get(
        f"{EUTILS}/esummary.fcgi", Key("ncbi.nuccore_summary", uid),
        params={"db": "nuccore", "id": uid, "retmode": "json", **ncbi_params()},
    )


def ncbi_mane_select(client: Client, uids: Iterable[str]) -> Result:
    """esearch for those of the nuccore ``uids`` that carry the MANE Select keyword.

    ``esearchresult.idlist`` holds the matching UIDs (at most one per gene).
    """
    wanted = sorted(set(uids), key=int)
    term = f"({' OR '.join(f'{uid}[uid]' for uid in wanted)}) AND \"MANE Select\"[Keyword]"
    return client.get(
        f"{EUTILS}/esearch.fcgi", Key("ncbi.mane_select", ",".join(wanted)),
        params={"db": "nuccore", "term": term, "retmode": "json", **ncbi_params()},
    )


def ncbi_gene_summary(client: Client, gene_id: str) -> Result:
    """esummary for one gene. ``result[gene_id]`` has ``geneticsource`` ("genomic" or
    "mitochondrion") and ``genomicinfo[0].chraccver``, the genomic accession it lies on."""
    return client.get(
        f"{EUTILS}/esummary.fcgi", Key("ncbi.gene_summary", gene_id),
        params={"db": "gene", "id": gene_id, "retmode": "json", **ncbi_params()},
    )


def ncbi_cds_fasta(client: Client, accession: str) -> Result:
    """CDS FASTA for an mRNA accession, or every CDS on a genomic one (only ever a
    mitochondrial genome here). NCBI reports a bad ID as text in a 200."""
    return client.get(
        f"{EUTILS}/efetch.fcgi", Key("ncbi.cds_fasta", accession),
        params={"db": "nuccore", "id": accession, "rettype": "fasta_cds_na",
                "retmode": "text", **ncbi_params()},
        kind="text", validate=_fasta_or_reason,
    )


def _fasta_or_reason(text: str) -> str | None:
    return None if text.lstrip().startswith(">") else "ncbi_error"

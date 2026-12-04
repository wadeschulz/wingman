# SPDX-License-Identifier: GPL-3.0-or-later
"""Record the offline HTTP cache used by the tests (tests/fixtures/http).

Runs the pipeline for every test query against the live APIs, so the cache
holds exactly the requests the pipeline makes, plus a few extra items that no
fly query leads to. Items already in the cache are not requested again; use
--refresh to fetch everything anew. Needs the FlyBase tables in data/.

    python scripts/record_fixtures.py [--cache-dir DIR] [--refresh]
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
from collections import Counter
from pathlib import Path

from wingman import endpoints as ep
from wingman.config import load_env
from wingman.http import CACHE_FILENAME, Client
from wingman.idmap import map_orthologs
from wingman.models import Ortholog, PipelineOptions
from wingman.orthologs import fetch_orthologs
from wingman.pipeline import run_pipeline
from wingman.species import BY_TOKEN, ORTHOLOG_SPECIES

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DIR = ROOT / "tests" / "fixtures" / "http"
DATA_DIR = ROOT / "data"  # the FlyBase tables (scripts/download_reference.py)
FLYBASE_RELEASE = "fb_2026_03"  # the pinned release (SPEC.md section 7)

# (symbol, FBgn, stringency filters, also run with all_transcripts)
QUERIES = [
    ("Cdk1", "FBgn0004106", ("stringent",), True),  # primary: one ortholog per species
    ("tin", "FBgn0004110", ("stringent", "all"), False),  # one-to-many; NKX2-5 needs "all"
    ("mt:CoI", "FBgn0013674", ("stringent",), False),  # mitochondrial genetic codes
    ("rpr", "FBgn0011706", ("stringent", "all"), False),  # no orthologs at either filter
    # two rat genes (Arpp19, LOC100360828) share one Ensembl gene; rat Arpp19 has two
    # Ensembl cross-references; X. tropicalis arpp19 is reached by the NCBI route
    ("endos", "FBgn0061515", ("stringent",), False),
]
SEARCH_ONLY = ["Dl", "h"]  # ambiguous symbols; only the Alliance search fallback applies
EXTRA_GENES = {
    "ENSG00000233276": "human GPX1, a selenoprotein (U at an in-frame TGA)",
    "WBGene00010964": "worm ctc-1 on MtDNA (genetic code 5); mt:CoI has no worm ortholog",
}
NCBI_GENES = {"852457": "yeast CDC28, to exercise the forced NCBI route"}
# (symbol, species tokens, all_transcripts): pipeline runs with the NCBI route forced
NCBI_QUERIES = [
    ("Cdk1", None, False),  # human CDK1 has a MANE Select among five NM_
    ("Cdk1", ("human", "rat"), True),  # every RefSeq mRNA, ordered by CDS length
    ("mt:CoI", None, False),  # mitochondrial genes: no RefSeq RNA, CDS from the genome
    ("endos", ("mouse",), False),  # mouse Arpp19: six NM_, the longest CDS is not the lowest
]
NCBI_PARTIAL = {  # real partial X. tropicalis RefSeq mRNAs, for the header parsing
    "XM_031893897.1": "5' incomplete, location=<1..516",
    "XM_002938763.3": "3' incomplete, location=1..>900",
    "XM_031906400.1": "both ends incomplete, location=<1..>474",
}
UNKNOWN_FBGN = "FBgn9999999"  # no such gene: the Alliance answers 200 with total 0
UNKNOWN_SYMBOL = "notagene123"  # a search with no hits
SEARCH_FBGN = "FBgn0004106"  # the search fallback for an FBgn that the tables lack
PAGED = ("FBgn0004106", 3)  # Cdk1's seven orthologs in pages of three
# human HLA-A: /xrefs/symbol gives one gene on chromosome 6 and seven on MHC haplotypes
PATCH_GENE = ("human", "HGNC:4931", "HLA-A")


def record_sequences(client: Client, gene_ids: list[str]) -> None:
    """Lookup, CDS and protein for genes that no fly query leads to."""
    for result in ep.ensembl_lookup(client, gene_ids).values():
        transcript = result.data["canonical_transcript"]
        tid = transcript.split(".", 1)[0] if transcript.startswith("ENS") \
            else transcript.rstrip(".")
        for seq_type in ("cds", "protein"):
            ep.ensembl_sequence(client, [tid], seq_type)


def record_query(client: Client, symbol: str, fbgn: str, filters: tuple[str, ...],
                 every: bool) -> None:
    """Run the pipeline for one query, once per option set the tests use."""
    ep.alliance_search(client, symbol)  # the stage 1 fallback, not reached via the tables
    ep.flybase_cds(client, fbgn, FLYBASE_RELEASE)  # the reference fallback
    for stringency in filters:
        for all_transcripts in ((False, True) if every else (False,)):
            options = PipelineOptions(stringency=stringency, all_transcripts=all_transcripts,
                                      reference_dir=DATA_DIR, flybase_release=FLYBASE_RELEASE)
            result = run_pipeline(symbol, options, client=client)
            statuses = Counter(row["status"] for row in result.rows)
            print(f"{symbol:8} {stringency:9} all_transcripts={all_transcripts!s:5} "
                  f"rows={len(result.rows)} {dict(statuses)}")


def record_ncbi_query(client: Client, symbol: str, tokens: tuple[str, ...] | None,
                      every: bool) -> None:
    """Run the pipeline with only the NCBI route allowed."""
    species = tuple(BY_TOKEN[t] for t in tokens) if tokens else ORTHOLOG_SPECIES
    options = PipelineOptions(routes=("ncbi",), species=species, all_transcripts=every,
                              reference_dir=DATA_DIR, flybase_release=FLYBASE_RELEASE)
    result = run_pipeline(symbol, options, client=client)
    chosen = [f"{row['species']}:{row['transcript_id'] or row['reason']}"
              for row in result.rows if row["role"] == "ortholog"]
    print(f"{symbol:8} routes=ncbi all_transcripts={every!s:5} {' '.join(chosen)}")


def record_extras(client: Client) -> None:
    """Real cases of behaviour that no pipeline run on the test queries reaches."""
    for accession in NCBI_PARTIAL:
        ep.ncbi_cds_fasta(client, accession)
    ep.alliance_orthologs(client, f"FB:{UNKNOWN_FBGN}")
    ep.alliance_gene(client, f"FB:{UNKNOWN_FBGN}")
    for query in (UNKNOWN_SYMBOL, UNKNOWN_FBGN, SEARCH_FBGN):
        ep.alliance_search(client, query)
    fbgn, page_size = PAGED
    paged = fetch_orthologs(client, fbgn, page_size=page_size)
    token, curie, symbol = PATCH_GENE
    patch = Ortholog(BY_TOKEN[token], curie, symbol, True, True, None, True, True, (), 0)
    (mapping,) = map_orthologs(client, [patch], ("ensembl_xref",))
    print(f"extras: {len(NCBI_PARTIAL)} partial CDSs, {len(paged)} orthologs in pages of "
          f"{page_size}, {symbol} -> {mapping.source_gene_id} "
          f"(not {len(mapping.other_candidates)} others)")


def record_ncbi(client: Client, gene_id: str) -> None:
    links = ep.ncbi_refseq_rna_uids(client, gene_id).data["linksets"][0]
    uids = [uid for db in links.get("linksetdbs", []) for uid in db["links"]]
    for uid in uids:
        summary = ep.ncbi_nuccore_summary(client, uid).data["result"][uid]
        ep.ncbi_cds_fasta(client, summary["accessionversion"])
    print(f"NCBI gene {gene_id}: {len(uids)} RefSeq RNA")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_DIR)
    parser.add_argument("--refresh", action="store_true", help="fetch every item again")
    args = parser.parse_args(argv)
    load_env()

    with Client(args.cache_dir, refresh=args.refresh) as client:
        print(f"Alliance {ep.alliance_release(client)}, Ensembl {ep.ensembl_release(client)}, "
              f"FlyBase {FLYBASE_RELEASE}")
        for symbol, fbgn, filters, every in QUERIES:
            record_query(client, symbol, fbgn, filters, every)
        for symbol in SEARCH_ONLY:
            ep.alliance_search(client, symbol)
        record_sequences(client, list(EXTRA_GENES))
        for gene_id in NCBI_GENES:
            record_ncbi(client, gene_id)
        for symbol, tokens, every in NCBI_QUERIES:
            record_ncbi_query(client, symbol, tokens, every)
        record_extras(client)
        stats = dict(client.stats)

    path = args.cache_dir / CACHE_FILENAME
    conn = sqlite3.connect(path)
    conn.execute("VACUUM")
    entries, negative = conn.execute("SELECT count(*), sum(ok = 0) FROM entries").fetchone()
    conn.close()
    print(f"{path}: {entries} entries ({negative} negative), {path.stat().st_size / 1e6:.2f} MB; "
          f"this run: {stats}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""Record the offline HTTP cache used by the tests (tests/fixtures/http).

Makes the requests the pipeline will make for every test query, through
wingman.http and wingman.endpoints, so the cache keys match. Items already in
the cache are not requested again; use --refresh to fetch everything anew.

    python scripts/record_fixtures.py [--cache-dir DIR] [--refresh]
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
from pathlib import Path

from wingman import endpoints as ep
from wingman.config import load_env
from wingman.http import CACHE_FILENAME, Client
from wingman.species import BY_ENSEMBL_NAME, BY_TAXON, FLY

DEFAULT_DIR = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "http"
FLYBASE_RELEASE = "fb_2026_03"  # the pinned release (SPEC.md section 7)

# (symbol, FBgn, stringency filters, record every protein-coding transcript)
QUERIES = [
    ("Cdk1", "FBgn0004106", ("stringent",), True),  # primary: one ortholog per species
    ("tin", "FBgn0004110", ("stringent", "all"), False),  # one-to-many; NKX2-5 needs "all"
    ("mt:CoI", "FBgn0013674", ("stringent",), False),  # mitochondrial genetic codes
    ("rpr", "FBgn0011706", ("stringent", "all"), False),  # no orthologs at either filter
]
SEARCH_ONLY = ["Dl", "h"]  # ambiguous symbols; only the Alliance search fallback applies
EXTRA_GENES = {
    "ENSG00000233276": "human GPX1, a selenoprotein (U at an in-frame TGA)",
    "WBGene00010964": "worm ctc-1 on MtDNA (genetic code 5); mt:CoI has no worm ortholog",
}
NCBI_GENES = {"852457": "yeast CDC28, to exercise the forced NCBI route"}


def strip_version(transcript_id: str) -> str:
    """``ENST00000419783.3`` and ``FBtr0080051.`` to the unversioned ID."""
    return transcript_id.split(".", 1)[0] if transcript_id.startswith("ENS") \
        else transcript_id.rstrip(".")


def transcripts_to_fetch(gene: dict, every: bool) -> list[str]:
    coding = [t["id"] for t in gene.get("Transcript", [])
              if t.get("biotype") == "protein_coding" and "Translation" in t]
    canonical = strip_version(gene.get("canonical_transcript") or "")
    if every or canonical not in coding:
        return coding
    return [canonical]


def record_sequences(client: Client, gene_ids: list[str], every: bool) -> int:
    lookups = ep.ensembl_lookup(client, gene_ids)
    transcripts: list[str] = []
    for result in lookups.values():
        # Strain-assembly genes (rat) are looked up so the species filter can be
        # tested, but their sequences are not needed.
        if result.ok and result.data["species"] in BY_ENSEMBL_NAME:
            transcripts += transcripts_to_fetch(result.data, every)
    for seq_type in ("cds", "protein"):
        ep.ensembl_sequence(client, transcripts, seq_type)
    return len(transcripts)


def ensembl_ids_for(client: Client, curie: str, taxon: str) -> list[str]:
    """Stage 3 routes 1 and 2: Alliance cross-references, else Ensembl /xrefs/symbol."""
    gene = ep.alliance_gene(client, curie)
    if not gene.ok:
        return []
    refs = [x["referencedCurie"] for x in gene.data["gene"].get("crossReferences", [])]
    ids = sorted({r.split(":", 1)[1] for r in refs if r.startswith("ENSEMBL:")})
    if ids:
        return ids
    species = BY_TAXON[taxon]
    xref = ep.ensembl_xref_symbol(client, species.ensembl_name, species.xref_id(curie))
    return sorted({x["id"] for x in (xref.data or []) if x.get("type") == "gene"})


def record_query(client: Client, symbol: str, fbgn: str, filters: tuple[str, ...],
                 every: bool) -> None:
    curie = f"{FLY.prefix}{fbgn}"
    ep.alliance_search(client, symbol)
    ep.alliance_gene(client, curie)
    ep.flybase_cds(client, fbgn, FLYBASE_RELEASE)
    orthologs: dict[str, str] = {}
    for stringency in filters:
        page = ep.alliance_orthologs(client, curie, stringency).data
        if page["total"] != page["returnedRecords"]:
            raise SystemExit(f"{symbol} ({stringency}): paging needed, extend this script")
        for row in page.get("results", []):
            gene = row["geneToGeneOrthologyGenerated"]["objectGene"]
            if gene["taxon"]["curie"] in BY_TAXON:
                orthologs[gene["primaryExternalId"]] = gene["taxon"]["curie"]
    gene_ids = [fbgn]
    for ortholog, taxon in orthologs.items():
        gene_ids += ensembl_ids_for(client, ortholog, taxon)
    n = record_sequences(client, gene_ids, every)
    print(f"{symbol:8} {fbgn}  orthologs={len(orthologs)}  ensembl genes={len(gene_ids)}  "
          f"transcripts={n}")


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
        record_sequences(client, list(EXTRA_GENES), every=False)
        for gene_id in NCBI_GENES:
            record_ncbi(client, gene_id)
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

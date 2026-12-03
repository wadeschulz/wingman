# Phase 0 findings

Completed 2026-12-03 against Alliance 9.2.0, Ensembl 116 / Ensembl Genomes 63, and FlyBase FB2026_03. Each finding is folded into `SPEC.md`; this file is the record of what was checked and how.

## Checks

| Item | Result | How it was checked |
|---|---|---|
| Taxon IDs in the species table | Confirmed for all seven v1 species | The `Cdk1` ortholog response carries one gene per taxon |
| Worm mitochondrial seq region | `MtDNA` | Ensembl lookup of *ctc-1* (`WBGene00010964`) |
| Fly, yeast, vertebrate mitochondrial regions | `mitochondrion_genome`, `Mito`, `MT` | Ensembl lookups for *mt:CoI* and its orthologs |
| Mitochondrial genetic codes | Tables 2, 3, and 5 reproduce the Ensembl proteins with no internal stops; table 1 puts stops inside all eight | `tests/test_fixture_cache.py` |
| NCBI fallback, end to end | Works. elink → esummary → efetch for yeast CDC28 (gene 852457) gives `NM_001178508.3`, and its CDS is identical to the Ensembl CDS | Live, then recorded |
| No-ortholog test gene | `rpr` (FBgn0011706): zero orthologs at `stringent` and `all` | Live probe of eight candidates |
| Primary test gene | `Cdk1` (FBgn0004106): one stringent ortholog per species, all eight CDSs translate exactly to the source protein | Live probe of seven candidates; `tests/test_fixture_cache.py` |
| FlyBase CDS fallback | Returns one record for `Cdk1`, identical to the Ensembl CDS; `data_version` is `FB2026_03` | Recorded |
| Ensembl release endpoints | `/info/data` → `{"releases":[116]}`; `/info/eg_version` → `{"version":63}` | Live |
| Versioned FlyBase release folders | `…/releases/FB2026_03/precomputed_files/…` exists and lists the versioned tables | Live listing |
| Lock file | A fresh virtual environment built from `requirements.lock` passes `pip check` and the tests | Python 3.13 venv, Linux x86-64 |

## Not checked, by decision

| Item | Status |
|---|---|
| Ensembl 15 req/s ceiling and `Retry-After` behaviour | Not tested. The limiter uses 10 req/s; `Retry-After` handling is unit tested against a mock |
| NCBI 10 req/s with an API key | Not tested. No key was used; the default path sends no credentials |

## Things the spec did not know

| Finding | Consequence |
|---|---|
| A zero-result Alliance ortholog response has no `results` key | Read it with a default (section 2) |
| NCBI `efetch` reports a bad ID as text in an HTTP 200; `elink` omits `linksetdbs` for an unknown gene | The efetch endpoint has a validator that turns this into a cached negative (section 2) |
| NCBI `elink` returns nuccore UIDs, not accessions | One `esummary` call per UID to get the accession (stage 4) |
| Ensembl writes `M` for an alternative start codon (zebrafish *mt-co1* `GTG`, worm *ctc-1* `ATT`) | The translation check compares from residue 2 and accepts `M` at residue 1 (stage 5) |
| Worm *ctc-1* has no stop codon in its CDS; human *MT-CO1* ends `AGA` | `no_terminal_stop` stays informational; the stop test must use the sequence's own table (stage 5) |
| Two rat Ensembl IDs cross-referenced by Alliance are retired in Ensembl 116 | They are cached negatives with reason `not_returned`; a real case for the fall-through rule (stage 3) |
| Rat *Cdk1* cross-references one reference gene and three strain-assembly genes | Confirms the species filter in stage 3 |
| cairo-based SVG converters drop the logo's filters | `generate_logo.py --png` uses headless Firefox |

## What was built

| Piece | Where |
|---|---|
| HTTP layer: per-host limiter, retries with `Retry-After`, per-item SQLite cache, offline and refresh modes | `src/wingman/http.py`, `tests/test_http.py` |
| Endpoint functions that own the URLs and cache keys | `src/wingman/endpoints.py` |
| Species table | `src/wingman/species.py` |
| Reference-file downloader with release pinning | `src/wingman/reference.py`, `scripts/download_reference.py` |
| `.env` loading | `src/wingman/config.py`, `.env.example` |
| Fixture recorder | `scripts/record_fixtures.py` |

## Fixtures

`tests/fixtures/http/http_cache.sqlite`: 475 entries (2 negative), 0.66 MB, recorded with 132 requests in about 3.5 minutes.

| Query | Recorded |
|---|---|
| `Cdk1` | Search, gene, stringent orthologs (7), every ortholog's gene record and Ensembl lookup, CDS and protein for every protein-coding transcript (36) |
| `tin` | The same for `stringent` (12) and `all` (69), canonical transcripts only |
| `mt:CoI` | The same for `stringent` (7), canonical transcripts only |
| `rpr` | Search, gene, both ortholog filters (empty), the fly CDS |
| `Dl`, `h` | Alliance search only; the ambiguity comes from the FlyBase tables |
| Extras | Human GPX1, worm *ctc-1*, the NCBI route for yeast CDC28, the FlyBase CDS for all four fly genes |

Re-record with `python scripts/record_fixtures.py --refresh`. The FlyBase tables are not fixtures: they are downloaded into `data/` and pinned to `fb_2026_03`.

## Acceptance

| Criterion | Status |
|---|---|
| `PHASE0.md` findings table | This file |
| `http.py` tests pass offline | 44 tests pass, none touches the network |
| Fixtures committed | `tests/fixtures/http/`, plus the raw `Cdk1` responses in `tests/fixtures/alliance/` |
| `requirements.lock` committed and a fresh environment installs cleanly | Done |
| Decisions in section 9 | All settled |

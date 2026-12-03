# Test fixtures

Raw API responses saved during the spec review on 2026-12-03 (Alliance 9.2.0, Ensembl 116). They are unmodified response bodies, useful for building and testing the parsers in Phase 1.

These are not the offline HTTP cache described in `SPEC.md` section 7. That cache (`tests/fixtures/http/`) is recorded in Phase 0 once the HTTP layer exists.

| File | Request |
|---|---|
| `alliance/search_tin.json` | `GET /api/search?category=gene_search_result&q=tin&limit=50` (111 total, 50 returned) |
| `alliance/gene_FBgn0004110.json` | `GET /api/gene/FB:FBgn0004110` (*tin*) |
| `alliance/orthologs_FBgn0004110_stringent.json` | `GET /api/gene/FB:FBgn0004110/orthologs`, stringent filter (12 records) |
| `alliance/orthologs_FBgn0004110_all.json` | Same gene, `filter.stringency=all&limit=1000` (69 records) |
| `alliance/orthologs_FBgn0013674_stringent.json` | `GET /api/gene/FB:FBgn0013674/orthologs`, stringent filter (*mt:CoI*, 7 records) |
| `alliance/openapi.json` | `GET https://www.alliancegenome.org/openapi` with `Accept: application/json` |
| `ensembl/lookup_ENSRNOG00055025483.json` | `GET /lookup/id/ENSRNOG00055025483`: a rat strain-assembly gene, for the species filter in stage 3 |

The exact query strings were not saved with the responses; the ones above are reconstructed from the review notes.

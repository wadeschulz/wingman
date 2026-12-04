# wingman spec: Drosophila gene symbol → ortholog CDSs, codon alignment, and viewer

Revision 12 (2026-12-04). The open items in `TODO.md` were gone through one by one and decided: gap-cell tooltips shortened, a shared transcript given to the better-supported gene, per-gene progress, print fixes, `--tree`, a Rows slider in the overview, the `live` test marker removed; the accepted limitations are recorded where they apply. All phases are complete: Phase 8 (polish) reviewed the error states, added size limits for large alignments and the licence notices, and brought the README up to date. Phases 5–7 were the optional views, and the gaps each phase left in `TODO.md` were worked through afterwards; what that found is folded in below. Phase 0 findings are in `PHASE0.md`; what Phase 1 learned from the real tables and recorded responses is folded in below and marked **[data]**. Revision 1 was reviewed against live APIs and by running the libraries; revision 2 folded in the corrections. Revision 3 moves the HTTP layer into Phase 0, defines the lock file, and adds the reference-file download script and the forced NCBI route. It also makes `Cdk1` the primary test gene and moves the logo script to `scripts/`. Facts marked **[live]** were confirmed by a live call on 2026-12-03 (Alliance 9.2.0, Ensembl 116 / Ensembl Genomes 63, FlyBase FB2026_03). Facts marked **[ran]** were confirmed by running Streamlit 1.68.0, pyfamsa 0.7.0 (FAMSA 2.5.2), and Biopython 1.88 on Python 3.13. Anything marked **[unverified]** comes from documentation and has not been checked live; Phase 0 step 1 says which of these are checked and which are deferred.

## 1. Overview

Input: a *D. melanogaster* gene symbol (e.g. `Cdk1`), annotation ID (`CG7895`), or FBgn.

Outputs:
1. CDS nucleotide sequences for the query gene and its orthologs in model organisms, plus a manifest describing each ortholog relationship (Part 1: library + CLI).
2. A codon-aware alignment of those CDSs and a read-only, Geneious-style viewer in Streamlit (Part 2).

Species in v1: human, mouse, rat, zebrafish, *X. tropicalis*, *C. elegans*, *S. cerevisiae*. *X. laevis* is deferred until after v1: it is not on Ensembl and would need the NCBI route for every gene.

The project is named **wingman**: package `wingman` (under `src/`), CLI `wingman`.

### Architecture

Two library entry points. No pipeline or alignment logic lives in the CLI or the Streamlit app.

```
symbol ─► [1 Resolve] ─► FBgn
                           │
                           ▼
                    [2 Orthologs] ─► (taxon, gene CURIE, flags, methods)
                           │
                           ▼
                    [3 Map IDs] ─► Ensembl gene ID, or NCBI Gene ID
                           │
                           ▼
                    [4 Select transcript] ─► transcript ID + reason
                           │
                           ▼
                    [5 Fetch CDS + QC] ─► PipelineResult ─► FASTA, manifest.tsv, run.log

PipelineResult.records ─► [6 Align] ─► CodonAlignment ─► aligned FASTA, viewer HTML
        (chosen rows, mode, params)
```

- `run_pipeline(query, options, on_progress=None) -> PipelineResult` covers stages 1–5 only. `PipelineResult` holds manifest rows, CDS records (including the Drosophila reference), QC flags, run metadata, and the log lines.
- `align(records, mode, params) -> CodonAlignment` is a separate pure function. It is re-run whenever the row selection, mode, pair, or parameters change. It never triggers a fetch.
- `on_progress(stage: str, done: int, total: int)` is called for resolve, orthologs, ID mapping, transcripts, CDS fetch.
- An ambiguous or unresolved query raises `AmbiguousSymbol(candidates)` or `UnresolvedSymbol`. `run_pipeline` accepts an FBgn directly, so a front end can show the candidates and re-run with the chosen one.

## 2. Reference tables

### Species

| Token | NCBITaxon | Alliance prefix | Ensembl name | Division | ID for `/xrefs/symbol` | Mito code |
|---|---|---|---|---|---|---|
| `human` | 9606 | `HGNC:` | `homo_sapiens` | Vertebrates | keep prefix (`HGNC:7835`) | 2 |
| `mouse` | 10090 | `MGI:` | `mus_musculus` | Vertebrates | keep prefix (`MGI:97350`) | 2 |
| `rat` | 10116 | `RGD:` | `rattus_norvegicus` | Vertebrates | strip (`620520`) | 2 |
| `zebrafish` | 7955 | `ZFIN:` | `danio_rerio` | Vertebrates | strip (`ZDB-GENE-…`) | 2 |
| `xtropicalis` | 8364 | `Xenbase:` | `xenopus_tropicalis` | Vertebrates | strip (`XB-GENE-…`) | 2 |
| `xlaevis` (deferred, not in v1) | 8355 | `Xenbase:` | not on Ensembl | n/a | NCBI route only | 2 |
| `worm` | 6239 | `WB:` | `caenorhabditis_elegans` | Metazoa | strip (`WBGene…`) | 5 |
| `yeast` | 559292 | `SGD:` | `saccharomyces_cerevisiae` | Fungi | strip (`S000…`) | 3 |
| `fly` (query) | 7227 | `FB:` | `drosophila_melanogaster` | Metazoa | n/a | 5 |

- Prefix rules, divisions, and taxon IDs are **[live]**: the `Cdk1` ortholog response carries all seven v1 taxa.
- Key everything on the taxon CURIE, not the species name. Alliance reports yeast as `Saccharomyces cerevisiae S288C`.
- Alliance IDs are CURIEs with exact-case prefixes. The gene endpoint rejects a bare `FBgn…` with HTTP 400 **[live]**.
- Metazoa and Fungi species are served by the same `rest.ensembl.org` host and can be mixed in one batch POST **[live]**. Their IDs are unversioned native IDs (`WBGene00000449`, `YCR097W`, `FBgn…`), and `canonical_transcript` comes back with a trailing dot that must be stripped.

### Rate limits

| Host | Limit | Notes |
|---|---|---|
| Alliance | none documented; use 3 req/s | No rate-limit headers |
| Ensembl REST | 55,000 per hour (`x-ratelimit-*` headers) **[live]**; 15 req/s ceiling **[unverified]** | Honour `Retry-After` on 429 |
| FlyBase API | 3 req/s, documented with a ban warning **[live]** | No headers |
| NCBI E-utilities | 3 req/s without a key **[live]**; 10 req/s with `api_key` **[unverified]** | See configuration |

### Silent-empty responses

Wrong parameters, unknown IDs, and genuine "no results" all return HTTP 200 with an empty body on these APIs **[live]**. Every client call must distinguish them:

- Alliance search and orthologs: `200 {"total":0}` for a wrong `category`, an unknown gene ID, or an unknown `filter.stringency` value. A zero-result ortholog response has no `results` key at all, so read it with a default.
- Ensembl `/xrefs/symbol`: `200 []` for a wrong prefix form.
- Ensembl `POST /sequence/id`: unknown or non-coding IDs are silently omitted. `POST /lookup/id` returns `null` for an unknown ID.
- NCBI: `efetch` answers a bad accession with HTTP 200 and a text body starting `Error:`; `elink` answers an unknown gene with a linkset that has no `linksetdbs` key **[live]**.
- Alliance and FlyBase S3 404 pages are HTML. Treat HTTP 200 with a non-JSON or empty body as a failure.

Rule: diff requested against returned IDs after every batch call, validate the gene ID with `GET /api/gene/{id}` before trusting an empty ortholog list, and record a reason for each miss.

## 3. Part 1: fetch pipeline

### Stage 1. Resolve query → FBgn

Primary source: FlyBase bulk tables (deterministic, offline after first download).
- `https://s3ftp.flybase.org/releases/current/precomputed_files/genes/fbgn_annotation_ID_fb_YYYY_MM.tsv.gz` **[live]** (an unversioned `fbgn_annotation_ID.tsv.gz` also exists; the versioned name is used so the release is on the file). Columns: `gene_symbol, organism_abbreviation, primary_FBgn#, secondary_FBgn#(s), annotation_ID, secondary_annotation_ID(s)`. It covers annotated genes only.
- Synonyms: `…/precomputed_files/synonyms/fb_synonym_fb_YYYY_MM.tsv.gz`. Only the versioned filename exists. Both filenames are discovered from the directory listings **[live]**. A specific release is read from its own folder, `…/releases/FB2026_03/precomputed_files/…` (`--release fb_2026_03`); a real download from there on 2026-12-04 gave files identical to those from `current` **[live]**. Columns: `primary_FBid, organism_abbreviation, current_symbol, current_fullname, fullname_synonym(s), symbol_synonym(s)`; it covers every FlyBase object type, so filter to `FBgn` and `Dmel`.
- Both files start with `##` comment lines, and the column header is itself a `##` line.
- The tables are read from a reference directory, which is a `run_pipeline` option (`data/` in a repository checkout). They are never committed and are not stored in the SQLite cache. `wingman.reference.ensure_reference()` downloads whatever is missing and makes no request for a file that is already present; `scripts/download_reference.py` is its command-line wrapper (`--update` fetches a newer release, `--release fb_YYYY_MM` fetches a specific one from `…/releases/FBYYYY_MM/` **[live]**, `--orthology` adds the Alliance file from stage 2, `--force` downloads again). The pipeline itself never downloads them: a missing table raises `ReferenceMissing` naming the script. With more than one release present, the newest is used unless a release is asked for (`flybase_tables(directory, release)`), and its release tag (`fb_2026_03`) is the FlyBase data version recorded in the manifest.

Fallback source: Alliance search **[live]**.
- `GET https://www.alliancegenome.org/api/search?category=gene_search_result&q={q}&limit=50`. The value `category=gene` returns zero results.
- Parameters: `category`, `q`, `limit` (default 10), `offset`, `sort_by`. An undocumented `species=Drosophila melanogaster` filter works. There is no field-query syntax.
- Result fields: `id` (`FB:FBgn0004110`), `symbol`, `species`, `synonyms[]`, `name`.
- Results are relevance-ranked, so do not page through short symbols (`q=h` has over 33,000 hits). Always filter to D. mel; zebrafish also has a gene called `tin`.

Matching rule, in order:
1. Input looks like an FBgn (case-insensitive, an `FB:` prefix is allowed): accept it, mapping a secondary FBgn to its primary.
2. Input is the current annotation ID of a gene (`CG…` or `CR…`): accept.
3. Case-sensitive match on a current D. mel symbol: accept. Then a secondary annotation ID: accept. The symbol goes first because in 35 cases a gene without a gene model has another gene's old annotation ID as its symbol (`CG15281`) **[data]**.
4. Otherwise collect case-sensitive synonym matches and case-insensitive symbol matches together, one candidate per gene. Accept only if there is exactly one candidate and it is a case-exact synonym. In every other case raise `AmbiguousSymbol` with the candidate list. A gene that matches both ways (`CDK1` is a synonym of `Cdk1` and matches its symbol by case) is one synonym candidate, so it is accepted; reading it as ambiguous would reject about 8,000 otherwise unique synonyms **[data]**.

Further rules **[data]**:
- A secondary FBgn or secondary annotation ID that belongs to more than one current gene (788 of 13,889 secondary FBgns, 535 of 3,801 secondary annotation IDs; `FBgn0052954` → *Adh* and *Adhr*) raises `AmbiguousSymbol`.
- Only the symbol-synonym column is searched, so a full name (`Cyclin-dependent kinase 1`) does not resolve from the tables.
- The Alliance fallback runs only when the tables give no match at all, and it is stricter: a gene whose symbol matches only by case is never accepted, even if the query is also its synonym. The search returns a ranked sample of at most 50 hits, so the other meaning can be missing (the search for `Dl` returns *dorsal* but not *Delta*). Offline, an unknown symbol therefore ends as a cache miss, not `UnresolvedSymbol`.
- Table format (`fb_2026_03`): 17,871 annotation rows, all `Dmel`; 32,192 `Dmel` genes in the synonym table, 14,321 of them without a gene model and so absent from the annotation table. Secondary IDs are comma-separated; synonyms are separated by `|`. Symbols contain `\`, `:`, `(`, `)`, `[`, `]`. Both tables load in about 0.3 s.

Why case-sensitive: `Dl` is a case-exact synonym of both *Delta* (FBgn0000463) and *dorsal* (symbol `dl`), and `h` of both *hairy* (symbol `hry`) and *Hairless* (`H`) **[data]**, so neither can be resolved by guessing. Current D. mel symbols have no case-insensitive collisions among themselves, so the hazard is synonym versus synonym or symbol.

### Stage 2. Orthologs

- `GET https://www.alliancegenome.org/api/gene/{curie}/orthologs` **[live]**. The paths `/homologs` and `/homologs-with-expression` do not exist.
- `filter.stringency`: `stringent` (default) or `all`. Any other value returns zero results with HTTP 200.
- `limit` defaults to 20, `page` to 1. Always send `limit=1000` and check `total == returnedRecords`; page if not.
- The `taxonID` parameter has no effect. Filter species client-side.
- Fields under `results[].geneToGeneOrthologyGenerated`:
  - `objectGene.primaryExternalId`, `objectGene.geneSymbol.displayText`, `objectGene.taxon.curie`
  - `isBestScore.name`, `isBestScoreReverse.name` (`Yes`/`No`)
  - `confidence.name`, `strictFilter`, `moderateFilter`
  - `predictionMethodsMatched[]`, `predictionMethodsNotMatched[]`, `predictionMethodsNotCalled[]`
- Method count is `len(Matched)`; total methods is `len(Matched) + len(NotMatched)`. There are no numeric fields.
- `--best-only` keeps records with `isBestScore = Yes`.
- One-to-many: keep all, ordered by (best, best-reverse, method count) descending.
- Bulk file (`--orthologs file`, `orthology_source="file"`): the ortholog list is read from the Alliance bulk orthology file in the reference directory instead of the API. Fetch it with `scripts/download_reference.py --orthology`; the endpoint is `https://fms.alliancegenome.org/api/datafile/by/ORTHOLOGY-ALLIANCE?latest=true`, a one-element list whose `s3Url` is the file and whose `md5Sum` is the checksum of the decompressed content, not of the `.gz` **[live]**.
  - Format **[live]**: a `#` header block (with `Orthology Filter: Stringent` and `Alliance Database Version`), a column line, then 13 tab-separated fields: gene 1 and gene 2 (ID, symbol, taxon, species name each), `Algorithms` (`|`-separated), `AlgorithmsMatch`, `OutOfAlgorithms`, `IsBestScore`, `IsBestRevScore`. Every pair appears in both directions; only rows whose first gene is a fly gene are read (95,506 rows, 9,376 fly genes, about 0.6 s to load).
  - It is stringent-only, so `--stringency all` with `--orthologs file` is a usage error. It has no confidence value, and it can lag the site (a 9.0.0 file against a 9.2.0 site), so symbols and sets can differ slightly from the API. For `Cdk1`, `tin`, `mt:CoI`, and `rpr` the file and the API give the same genes, scores, and method counts **[live]**. The manifest header records the file name, its release, and its date.
  - A gene absent from the file has no stringent orthologs; the file cannot distinguish that from an unknown gene, which is safe because stage 1 has already resolved the gene.
  - What it does not do: make a run fully offline. Stages 3–5 still need the Alliance gene record and Ensembl for every ortholog, so an offline run works only for genes already in the HTTP cache. The file saves one API call per query and pins the ortholog list to a file release, which is what matters for large batches.
- Provenance: `GET /api/releaseInfo` → `releaseVersion`, `releaseDate`.
- OpenAPI document: `https://www.alliancegenome.org/openapi`. It lists parameters but not useful response schemas, so fixtures are still required.
- Paging: pages count from 1 and keep a stable order, and a page past the end has no `results` **[live]** (checked with `Cdk1` in pages of 3; `fetch_orthologs` takes a `page_size`). No fly gene needs a second page of 1000: the largest stringent set in the bulk file is 175 (Cyp18a1) and the largest `all` total seen is 645 (crol).

### Stage 3. Map ortholog → CDS source ID

1. **Alliance cross-references (primary).** `GET /api/gene/{curie}` → `gene.crossReferences[].referencedCurie` with prefix `ENSEMBL:`. Present for human, mouse, rat, zebrafish, worm, *X. tropicalis*; absent for yeast **[live]**. The same record carries `NCBI_Gene:<id>` for every species. Exception **[data]**: not every record has `NCBI_Gene` (zebrafish *mt-co1* has none).
2. **Ensembl xref (secondary).** `GET /xrefs/symbol/{ensembl_species}/{id}` using the prefix rule in the species table. Do not use `/xrefs/name`, which returns xref records, not gene IDs.
3. **NCBI (fallback).** Use the `NCBI_Gene` ID from step 1. This is the route *X. laevis* would use after v1; v1 drops ortholog records with taxon 8355.

The routes are tried in this order by default. The mapping function takes the ordered route list as a parameter, so a test can force `ncbi` alone. The NCBI route is reached in normal use, though rarely **[data]**: in the `tin` (`all`) set, *X. tropicalis* `LOC100485697` has no Ensembl cross-reference and no `/xrefs/symbol` hit, and is fetched through NCBI.

One-to-many handling:
- Rat cross-references include strain assemblies (one reference gene plus three others for `RGD:620520`) **[live]**. Look each ID up and keep only those whose `species` equals the Ensembl name in the species table.
- If more than one gene remains (for example human alternate haplotypes), keep the one on a primary chromosome; if still tied, record all in the manifest and take the lowest stable ID.
- A cross-referenced ID that is retired in the current Ensembl release is a miss for that ID, with a note in the log. The gene falls through to the next route only if no other ID remains. In both recorded cases (two rat genes in the `tin` (`all`) set, such as `ENSRNOG00000060782`) the Alliance record also lists a current ID, so the gene still maps by `alliance_xref` **[data]**.
- "Primary chromosome" is judged from the seq region name, since the lookup record has no coordinate-system field: the species' mitochondrial region, or a name matching `\d{1,2}[LR]?|[XYWZ]|[IVX]+`. Recorded cases: human HLA-A by `ensembl_xref` (one gene on chromosome 6, seven on `HSCHR6_MHC_*` regions) and rat Arpp19 (two IDs on primary chromosomes, the lowest taken) **[data]**. `other_candidates` lists every same-species ID that was not chosen.

### Stage 4. Select transcript

- `GET /lookup/id/{gene_id}?expand=1`, or `POST /lookup/id` with `{"ids":[…]}` (max 1000 IDs) **[live]**. Transcripts carry `is_canonical`, `biotype`, and `Translation{id,length}` (length in amino acids).
- Ensembl flags exactly one canonical transcript per gene, so the fallback is for a canonical transcript that is not usable.
- Policy: the canonical transcript if its biotype is `protein_coding` and it has a `Translation`. Otherwise the `protein_coding` transcript with the greatest `Translation.length`; ties broken by complete CDS (start to stop), then by lexicographically smallest stable ID. Record the reason. The complete-CDS tie-break is not implemented: the lookup record does not say whether a CDS is complete, so a tie on length goes straight to the smallest ID **[data]**.
- A gene with no `protein_coding` transcript is skipped with reason `non_coding`.
- `--all-transcripts` returns every `protein_coding` transcript. Transcripts with identical CDSs are kept in the FASTA but collapsed to one row for alignment, with the others listed in the manifest.
- NCBI route: `elink.fcgi?dbfrom=gene&db=nuccore&linkname=gene_nuccore_refseqrna&id={gene_id}` returns nuccore UIDs, not accessions; `esummary.fcgi?db=nuccore&id={uid}` gives `accessionversion` **[live]**. Prefer MANE Select (human), then `NM_` over `XM_`, then longest CDS, then lowest accession (a curated `NM_` beats a longer predicted `XM_`; confirmed 2026-12-03). Never use `NR_`/`XR_`. MANE Select is not in `esummary`; it is a nuccore keyword, found with `esearch db=nuccore` and the term `({uid}[uid] OR …) AND "MANE Select"[Keyword]`, asked only for human genes with more than one `NM_` **[live]** (human CDK1: `NM_001786.5`). CDS length costs one `efetch` per candidate, so it is measured only among the best kind when there is no MANE Select, or for every mRNA with `--all-transcripts` (mouse Arpp19: `NM_001142655.1`, not the lowest accession). Transcript reasons: `mane_select`, `refseq_nm`, `refseq_xm`, `ncbi_mitochondrial_cds`.
- NCBI, mitochondrial genes: they have no RefSeq mRNA (`elink` returns no links), so a gene with no RefSeq RNA gets one `esummary db=gene` request; `geneticsource: "mitochondrion"` and `genomicinfo[0].chraccver` identify the genome, the CDS is picked by `GeneID` from the genome's `fasta_cds_na`, and it gets the species' mitochondrial code **[live]**. The nuccore `esummary.geneticcode` is the nuclear code even on a mitochondrial genome, and the CDS header has no `transl_table`; do not use either.
- The Drosophila reference uses the same policy through Ensembl (`drosophila_melanogaster`). FlyBase is its fallback: `GET https://api.flybase.org/api/v1.0/sequence/id/{FBgn}/CDS` returns one record per protein isoform (FBpp) with no canonical flag, so take the longest CDS, then the lowest FBpp, and de-duplicate identical sequences. Record FBtr and FBpp.
- Independently chosen canonical isoforms can differ in exon content. Large indels between orthologs may be isoform artefacts; say so in the viewer's help text.

### Stage 5. Fetch CDS and QC

- `GET /sequence/id/{transcript_id}?type=cds`, or `POST /sequence/id?type=cds` with `{"ids":[…]}` (max 50 IDs) **[live]**. The CDS includes the terminal stop.
- Also fetch `type=protein` for each transcript, for the translation check below.
- NCBI: `efetch.fcgi?db=nuccore&id={mRNA accession}&rettype=fasta_cds_na&retmode=text`. Pass mRNA accessions only; a genomic accession returns every CDS on it.
- The Drosophila reference is fetched by default (`--no-reference` skips it) and gets a manifest row with `role=query`.

Genetic code, chosen per sequence and recorded:
- Mitochondrial seq region (`MT` for vertebrates, `Mito` for yeast, `mitochondrion_genome` for fly, `MtDNA` for worm; all **[live]**): table 2 for vertebrates, 3 for yeast, 5 for fly and worm.
- Otherwise table 1.

Per-sequence fields derived from the upper-cased `cds_raw`:
- `codons`: complete frame-0 codons, excluding the terminal stop.
- `terminal_stop`: the codon string, or none. Set only when the length is divisible by 3 and the last codon is a stop in the sequence's genetic code.
- `leftover`: trailing 0–2 bases. Frame 0 is used throughout. Ensembl does not N-pad incomplete ends in practice **[data]**: none of the 116 recorded CDSs contains an `N`, and non-canonical transcripts that start or stop mid-CDS (`ENSXETT00000079119`, `ENST00000519078`) come back unpadded. Their frame-0 translations still equal the source protein.
- `protein_display`: translation of `codons` under the chosen table, first residue translated literally. May contain `*`, `X`, and `U`.
- Ensembl's source protein writes `M` for an alternative start codon (zebrafish *mt-co1* starts `GTG`, worm *ctc-1* starts `ATT`), where the literal translation is `V` or `I` **[live]**. Fly *mt:CoI* starts `TCG` and Ensembl gives `S`. The translation check therefore compares from the second residue on, and accepts a first-residue difference only when the source has `M`.
- A CDS can legitimately lack a stop codon: worm *ctc-1* ends `AAT`. Human *MT-CO1* ends `AGA`, a stop only in table 2 **[live]**.
- Selenocysteine: where the source protein has `U` at an in-frame `TGA`, display `U`.

QC flags, each with a severity:

| Flag | Meaning | Severity |
|---|---|---|
| `no_terminal_stop` | Last codon is not a stop | info |
| `nonstandard_start` | First codon is not a start codon in the chosen table; report the codon | info |
| `leftover_bases` | Length not divisible by 3; report the bases | warn |
| `internal_stop` | Stop codon inside `codons` under the chosen table | warn |
| `ambiguous_bases` | Characters other than A, C, G, T | warn |
| `cds_5prime_incomplete`, `cds_3prime_incomplete` | CDS starts or ends with `N`, or `<` / `>` in the NCBI header's `[location=…]` (the only marker; 70 real partial records carry no `[partial=]` tag) **[live]**. Ensembl REST exposes no `cds_start_NF` / `cds_end_NF` anywhere (`/lookup/id` and `/overlap/id`, JSON, XML, and GFF3) **[live]**. Ensembl's own partial-CDS flags are not in the lookup record, so a truncated Ensembl transcript shows up as `nonstandard_start`, or `no_terminal_stop` with `leftover_bases`, instead **[data]** | warn |
| `translation_mismatch` | `protein_display` differs from the source protein apart from recorded `U` overrides and an `M` at an alternative start | warn |
| `empty_cds` | No complete codon | exclude from alignment |

Flagged sequences stay in the outputs and the viewer unless the severity is "exclude".

### Outputs

A unique `seq_id` identifies every sequence everywhere (FASTA, manifest, alignment, filenames): `{species_code}_{transcript_id}`, sanitised to `[A-Za-z0-9_.-]`. If two Alliance genes map to the same transcript, one keeps the sequence: the gene with the better orthology evidence (methods that call it, then best score, then best reverse score), then a real symbol over a `LOC` placeholder, then the earlier one (decided 2026-12-03; for fly `RpS30` rat Fau keeps it, not LOC102548890, which sorts first). Each other gene gets a manifest row with status `skipped` and reason `same_transcript_as:{gene}` (recorded case: `endos`, where rat Arpp19 and LOC100360828 both map to `ENSRNOG00000023086` **[data]**). Species codes: `Dmel`, `Hsap`, `Mmus`, `Rnor`, `Drer`, `Xtro`, `Cele`, `Scer`. Output filenames use the FBgn, not the symbol, because fly symbols contain characters such as `:` and `(` (`mt:CoI`, `l(1)10Cb`).

1. `{FBgn}_ortholog_cds.fasta`. Header: `>{seq_id} species={token} gene={curie} symbol={symbol} transcript={id} best={Y|N} best_rev={Y|N} methods={matched}/{total}`. The first token is whitespace-free and unique.
2. `{FBgn}_manifest.tsv`. One row per (gene, selected transcript), plus the `role=query` row. Columns:
   - identity: `seq_id`, `role`, query as typed, resolved symbol, query FBgn, species token, taxon CURIE, gene CURIE, symbol
   - orthology: stringency class, confidence, best, best-reverse, methods matched (names), methods matched count, methods total
   - mapping: route (`alliance_xref`, `ensembl_xref`, `ncbi`), source gene ID, transcript ID and version, protein ID, assembly, other candidate IDs
   - sequence: transcript selection reason, genetic code table, CDS length, protein length, terminal stop present, QC flags
   - status: `ok` / `skipped` / `failed`, reason, source, retrieval date
   - A `#`-prefixed header block gives the Alliance release, Ensembl release, Ensembl Genomes version, FlyBase data version, and tool version. Lines are `# key: value`; run parameters are `# param.{name}: value`. Read the file with `wingman.writers.read_manifest`, or with pandas using `skiprows` for the header block; `comment="#"` is unsafe because pandas cuts a row at a `#` inside a value.
3. `{FBgn}_run.log`: parameters, release identifiers, requests made, cache hits, failures. The same lines are held in `PipelineResult` for the app.
4. With `--align`: `{FBgn}_protein_aligned.fasta`, `{FBgn}_codon_aligned.fasta`, or for pairwise `{FBgn}_{seqidA}_vs_{seqidB}_{protein|codon}_aligned.fasta`.
5. With `--align` and `--html`: `{FBgn}_alignment.html`, or for pairwise `{FBgn}_{seqidA}_vs_{seqidB}_alignment.html`: a standalone page with the whole alignment in the wrapped layout (section 5).

### CLI

```
wingman QUERY [--species TOKEN ...] [--stringency {stringent,all}] [--orthologs {api,file}]
             [--best-only]
             [--all-transcripts] [--no-reference]
             [--align {none,msa,pairwise}] [--pair SEQID_A SEQID_B]
             [--guide-tree {upgma,sl,slink,nj}] [--gap-open PENALTY] [--gap-extend PENALTY]
             [--html] [--html-layout … --html-highlight PERCENT]
             [--out DIR] [--reference-dir DIR] [--flybase-release fb_YYYY_MM]
             [--cache-dir DIR] [--refresh] [--offline] [-v]
wingman --batch FILE [same options]
```

- Batch file: one query per line, `#` comments allowed. Each query gets its own output files. An unresolved or ambiguous query is recorded in `batch_summary.tsv` and the batch continues.
- `-v` reports progress per gene within the mapping, transcript, and CDS stages (`on_progress(stage, done, total)`; a stage reports its end once).
- Where a run's time goes **[live]** (2026-12-03, empty cache): `wg` 21 s and `Cdk1` 36 s, of which 18 s and 32 s were inside 8–10 Ensembl requests (one batched request took 10–15 s; the mapping stage, which makes it, was 13–22 s). The Alliance answered 8–9 requests in 2–3 s, and waiting on wingman's own rate limiter cost under 2 s. The time is Ensembl's response time, not request count or limits, and it varies from run to run.
- Exit codes: 0 success; 1 at least one query failed or was ambiguous; 2 usage error; 130 interrupted (Ctrl-C; files already written are complete). A cache miss in offline mode and missing reference tables also exit 1.
- Error states (Phase 8 review) **[ran]**. Every one is a single line on stderr, with no traceback:
  - Usage errors (2), found before any request: an empty query, a batch file that is missing, is not UTF-8 text, or has no queries.
  - Setup errors (1), which end a batch because every query would fail: reference tables missing or unreadable (`ReferenceError`; a truncated or non-gzip table says to download again with `--force`), a cache that cannot be opened, read, or written (`http.CacheError`, which is deliberately not an `HttpError`), and an output directory that cannot be written (created before the first request, so a bad `--out` costs no fetch).
  - Query errors (1), which a batch continues past: unresolved, ambiguous, a request that failed after its retries, an offline cache miss, a bad `--pair`.
  - Any other exception from the pipeline is a bug: it is reported as that query's failure (`unexpected KeyError: …`), `--verbose` adds the traceback, and a batch goes on.
- `--guide-tree` goes with `--align msa`; `--gap-open` and `--gap-extend` go with `--align pairwise` and are positive penalties as in needle (defaults 10 and 0.5). The wrong mode or an invalid value is a usage error. The end-gap score is library-only.
- `--html` display options (`wingman.viewer.flags`), all needing `--html`: `--html-layout {scroll,wrapped,windowed}`, `--html-wrap CODONS`, `--html-window START WIDTH`, `--html-rows {both,aa,nt}`, `--html-compare {all,differences}`, `--html-level {aa,codon}`, `--html-scheme {clustal,hydrophobicity,colorblind,none}`, `--html-nt-colours`, `--html-highlight PERCENT`.
- `--reference-dir` defaults to `WINGMAN_REFERENCE_DIR`, then `./data` if it exists, then the per-user data directory (`platformdirs`); `wingman.reference.resolve_reference_dir` is the one place that decides. `python -m wingman.reference` is the download command for an installed copy (`scripts/download_reference.py` wraps it).
- `--html` needs `--align msa` or `--align pairwise` (usage error otherwise). `--pair` needs `--align pairwise` (usage error otherwise); without it the pair is the fly sequence and the first ortholog. A `--pair` ID that is not among the alignable records fails that query (exit 1) after its FASTA, manifest, and log are written. With fewer than two alignable sequences no alignment file is written and the query still succeeds. `--out` defaults to the current directory, `--reference-dir` to `./data`, and `--flybase-release` to the newest release present.
- FASTA header fields that do not apply to the query row are written as `NA`.
- Zero orthologs is a success: write the manifest with the query row only.

### Cross-cutting requirements

- **HTTP client:** `httpx`, with timeouts, exponential backoff, and `Retry-After` support. A generic User-Agent naming the tool and version only.
- **Rate limiting:** one limiter per host, shared across threads (Streamlit sessions are threads in one process). The pipeline makes requests sequentially per host in v1.
- **Cache:** on-disk SQLite, safe for concurrent processes. Location from `--cache-dir`, then `WINGMAN_CACHE_DIR`, then the `platformdirs` user cache directory.
  - Key per item, not per request: (endpoint, ID, options, release namespace). Batch POSTs are split into per-ID entries.
  - Release namespace: Alliance `releaseVersion`, Ensembl release, Ensembl Genomes version, FlyBase data version. Version endpoints are fetched with a 24-hour TTL.
  - Negative results are cached with their reason: a 4xx answer (`http_404`), an ID missing from a batch response (`not_returned`), or a 200 that an endpoint's validator rejects (`ncbi_error`). 429, 408, and 5xx responses, and an empty or non-JSON 200, are raised and never cached.
  - Implementation: one file, `http_cache.sqlite`, with zlib-compressed bodies and the default rollback journal (no WAL side files). Offline mode opens it read-only and never creates it. The Ensembl namespace is `{ensembl}.{ensembl genomes}` (`116.63`). NCBI has no release identifier, so its entries have no namespace and change only with `--refresh`. Offline mode ignores the 24-hour TTL on version entries. `api_key` and `email` are stripped from every URL before it is cached or logged.
  - `wingman.endpoints` has one function per remote endpoint and owns the cache keys; stages call those functions and never build URLs or keys themselves.
  - `--refresh` bypasses the cache; `--offline` raises on a miss. Offline mode with `WINGMAN_CACHE_DIR=tests/fixtures/http` is the test fixture mechanism.
- **Failure policy:** a failed ortholog never aborts the run. It gets a manifest row with status and reason.
- **Typed models** for each stage's output (dataclasses or pydantic), so stages are tested independently.
- **Configuration:** `NCBI_API_KEY` and `NCBI_EMAIL` are optional environment variables. Neither is sent unless set. Together with `WINGMAN_CACHE_DIR` they can be put in a git-ignored `.env` file; `.env.example` is the tracked template. The library reads `os.environ` only. Entry points (CLI, app, scripts that need settings) call `wingman.config.load_env()` at start-up, which loads `.env` from the current directory or a parent with `python-dotenv` and never overrides a variable that is already set.
- **Size guard:** proteins longer than 10,000 aa are excluded from pairwise alignment with a warning (time and memory grow with the product of the lengths).

## 4. Part 2: Stage 6, codon-aware alignment

CDSs from different species cannot be aligned reliably at the nucleotide level, so align proteins and back-translate (the PAL2NAL idea). Both modes share the translation and back-translation code and produce the same `CodonAlignment` type.

### Aligner input

- Alphabet: the 20 standard residues plus `X`, upper case.
- `protein_aligner` is `protein_display` with every other symbol replaced by `X`, recording the reason per residue (`stop`, `sec`, `ambiguous`). `X` is a neutral placeholder. Both aligners accept `*` but reject `U`, `O`, and `J` **[ran]**.
- Never pass `-` or an empty sequence to an aligner. pyfamsa silently deletes `-` from input, which would corrupt back-translation **[ran]**.
- Sort inputs by `seq_id` before aligning and re-order for display. Map results back by index, not by ID.
- Fewer than two sequences: return without calling an aligner.
- Left out of the alignment, each listed with a reason in `CodonAlignment.excluded`: a record with an excluding QC flag (no complete codon), and a transcript whose CDS is identical to an earlier transcript of the same gene (`duplicate_of`; only arises with `--all-transcripts`).

### Mode A: MSA with FAMSA (`pyfamsa`)

- `Aligner(guide_tree="upgma", threads=1).align([Sequence(id_bytes, seq_bytes), …])` **[ran]**. Set `guide_tree` explicitly; the default is `sl`. pyfamsa 0.7.0 accepts `upgma`, `sl`, `slink`, and `nj` only **[ran]**; `AlignParams` validates the guide tree and that gap scores are finite and ≤ 0. The default matrix is PFASUM43, not BLOSUM62.
- Output order equals input order, and duplicates are retained **[ran]**.
- About 0.1 s for ten 600-aa proteins **[ran]**.
- Licence: `GPL-3.0-or-later`. Wheels exist for Linux (glibc ≥ 2.34) x86-64 and ARM, macOS x86-64 and ARM, and Windows x86-64 only.
- Aligns the selected rows together, including the Drosophila reference when selected.

### Mode B: pairwise with Biopython

- `PairwiseAligner(mode="global", substitution_matrix=BLOSUM62, open_gap_score=-10, extend_gap_score=-0.5, end_gap_score=0)` **[ran]**. A gap of length n costs 10 + 0.5(n−1), matching EMBOSS needle; `end_gap_score=0` is required to match EMBOSS's free end gaps.
- Take `alignments[0]` only. Never call `len()` on or iterate the result: the count of co-optimal alignments can overflow **[ran]**.
- Gap placement inside repeats is arbitrary among co-optimal alignments, so an independent tool can legitimately differ there.
- Default pair: reference versus a chosen ortholog. Any two selected sequences are allowed.
- The pairwise alignment is optimal for that pair under BLOSUM62 and is not constrained by other sequences. For divergent pairs it can differ substantially from the MSA projection (fly–human `tin`/NKX2-5: 34% of pairwise residue pairs also appear in the 14-row MSA, 30% in the 70-row one, and 100% inside the homeodomain) **[ran]**.

### Back-translation and the data model

For every aligned residue insert its original codon; for every gap insert `---`.

```
CodonAlignment
  mode: "msa" | "pairwise"
  rows: list[AlignedRow]
  columns: ColumnStats                 # per-column statistics and reliability mask
  pairwise: PairwiseStats | None       # exactly two rows when set
  params: AlignParams                  # guide tree, gap scores, end-gap policy
  aligner: str                         # aligner name and version, matrix, and the parameters, as text
  excluded: (seq_id, reason) pairs     # records left out, see "Aligner input"
  warnings: list[str]                  # low identity, low coverage, size guard

AlignedRow
  record: CdsRecord                    # species, IDs, qc_flags, genetic_code, terminal_stop, leftover
  is_reference: bool
  cells: list[Cell]
  seq_id, label, protein_aligned, codons_aligned   # derived

Cell
  codon: str            # "---" for a gap
  aa_display: str       # "-" for a gap; may be "*", "U", "X"
  aa_aligner: str       # what the aligner saw
  reason: str | None    # stop, sec, ambiguous
  pos: int | None       # 1-based codon index in the ungapped sequence; None for a gap
```

Cache key for `align()` (`alignment_key`): sorted sequence checksums, mode, pair, params. A subset MSA is recomputed; it is not the full MSA with rows dropped.

Rows keep the order of the input records. The reference is the query row, or the first row when there is none; in pairwise mode it is sequence A of the pair. `CdsRecord.ortholog` carries the stage 2 evidence (best, best-reverse, methods) so the statistics can pick one representative per species without the manifest.

### Invariants (unit tested in both modes)

- I1: all rows have the same column count C; each nucleotide row has length 3C; no column is all-gap.
- I2a: the degapped `aa_aligner` row equals `protein_aligner`.
- I2b: translating the non-gap codons with the row's genetic code equals `protein_display`, apart from recorded overrides.
- I3: `"".join(non-gap codons) + (terminal_stop or "") + leftover == cds_raw`.
- I4: `pos` is strictly increasing and gap cells have `pos = None`.

Degapping is codon-wise (drop `---` cells), never character-wise. `_protein_aligned.fasta` contains `aa_display` characters.

### Statistics

Per column, computed over the displayed rows and recomputed on selection change:
- **Occupancy:** non-gap rows / rows.
- **Identity fraction:** count of the modal non-gap residue / rows. A column with any gap is never fully conserved.
- **Consensus:** the modal non-gap residue if occupancy ≥ 0.5, else `-`. Ties go to the reference's residue if it is among the tied ones, else the highest summed BLOSUM62 score, else alphabetical. `X` never wins.
- **Conservation score:** (1 − normalised Shannon entropy over non-gap residues) × occupancy. Descriptive only with this few sequences.
- **Codon class relative to the reference:** identical codon, synonymous, non-synonymous, gap. Also per-base identity.
- **Reliability mask:** a column is unreliable if occupancy < 0.5, or if the mean BLOSUM62 score against the reference in a ±5 column window is ≤ 0. Unreliable columns are greyed out and excluded from conservation highlighting. Outside conserved domains, columns between distant orthologs are not reliable homology statements.
- With all co-orthologs kept, the MSA is vertebrate-heavy. Column statistics use one representative per species (best, then best-reverse, then method count); all rows are still displayed.

Pairwise (`PairwiseStats`):
- Identity % = identical columns / alignment length (EMBOSS-compatible headline). Also identity over aligned (non-gap) columns, and coverage of each sequence.
- Similarity % = columns with BLOSUM62 > 0, including identities, over the same denominator.
- Columns where either residue is a placeholder `X`, `*`, or `U` are never identical or similar. Do not use Biopython's `counts()` directly: it scores `X`/`X` as an identity **[ran]**.
- Gaps = gap columns, plus the number of gap openings. Score as reported.
- The identity bar in pairwise mode is a 10-codon sliding window.
- Show a low-identity warning when identity over aligned columns is below 30%. Together with the low-coverage warning it misses about 7% of unrelated pairs (over half of one sequence aligned at 30–35% identity); accepted on 2026-12-03, because a score-based rule would also flag real distant orthologs and the warnings are a hint, not a test of homology. Real orthologs rarely trip it: fly `tin` against human NKX2-5 is 37% over aligned columns (18% over the alignment length), and the lowest fly–ortholog pair in the recorded queries is 33% **[ran]**. With free end gaps, two unrelated proteins can also score above 30% over a handful of aligned columns (fly Cdk1 against human MT-CO1: 3 aligned columns, 33%), so there is a second warning.
- Show a low-coverage warning when neither sequence has half of its residues in aligned columns (`max(coverage_a, coverage_b) < 0.5`). Across the 95 fly–ortholog pairs of the recorded queries the better-covered sequence is never below 0.58 (fly `tin` vs mouse Nkx2-6), so none warns; the lower coverage is no use as a rule (0.39 among stringent `tin` orthologs, 0.09 for mouse Zfhx4, where only the homeodomain aligns). Of 1357 unrelated pairs among the recorded sequences, 72% get this warning, 59% the low-identity one, and 93% at least one **[ran]**. The rest align over more than half of one sequence at 30–35% identity; the warnings do not detect non-homology.

### Agreement test

- Close pair (human versus mouse NKX2-5): at least 95% of residue pairs in the pairwise alignment are also paired in the MSA projection (measured 98.7% against the stringent `tin` rows plus human NKX2-5, and against all 70 rows of `--stringency all`), and identity differs by less than 2 points (87.7% pairwise, 87.3% projected).
- Divergent pair (fly versus human): assert at least 90% agreement inside the annotated homeodomain only (human NKX2-5 residues 138–197; measured 100% of 60 pairs); log the figure elsewhere.

## 5. Part 2: viewer and Streamlit app

A read-only viewer. It does not replicate Geneious editing, annotation, or primer tools.

### Codon detail viewer (required)

`wingman.viewer.render(alignment, options) -> str` is a pure function returning an HTML fragment (a `<style>` element and one `div.wm-view`) with inline CSS and no JavaScript; `options` is a `RenderOptions`. `render_document(alignment, options, title)` wraps the same fragment in a standalone page. The app displays it with `st.html`, which keeps `<style>`, `title`, `data-*`, and `position: sticky` and strips scripts **[ran]**.

Requirements on the renderer:
- Escape all interpolated text with `html.escape`.
- Prefix every CSS class (`st.html` styles are global to the page).
- Set an explicit monospace font, and explicit foreground and background colours that work in light and dark themes. The view is a fixed light panel (dark text on white) whatever the page theme, so the residue colours always sit on the background they were chosen for.
- Fixed-width cells: each codon cell is a fixed-width item of its row (`3ch` plus a gap), with the amino acid centred beneath it.

Layout:
- Ruler along the top, tick every 10 codons.
- Name column at the left showing species and symbol, with the reference first.
- Per sequence, two stacked lines: nucleotides in codons, amino acid beneath.
- Consensus row and per-column identity bar at the bottom.
- QC-flagged rows get a badge with text (not colour alone) and a tooltip.
- Tooltip per codon via `title`: species, gene ID, transcript ID, amino acid name, codon, alignment column, ungapped position. A gap cell's tooltip is only `gap | column N` (decided 2026-12-03): large alignments are mostly gaps, and the row's name has the rest.
- Above the alignment: a summary line (mode, sequence and column counts, aligner and parameters), the pairwise statistics, warnings, and excluded records. Below it: the reference, what dots and highlights mean, and reading notes, including the isoform caveat of stage 4. Both can be switched off (`header`, `notes`).
- The view's layout class is `wm-layout-{layout}`; `wm-scroll` is the scrolling container only.
- Structure for tests and tools: each block is `div.wm-block[data-start][data-end]` (1-based columns); each sequence row is `div.wm-row.wm-seq[data-seq]`; each codon is a `<b>` directly inside its row, with the nucleotides as its own text (each base in `<u class="wm-nX">` when nucleotide colours are on) and the amino acid in a child `<i>` carrying the residue class `wm-r…`. Cells have no class of their own (styled as `.wm-row>b`), which keeps the HTML small; a cell's only classes are `wm-u` (unreliable column) and `wm-h` (highlighted). The identity bar is the bottom border of its cell (`wm-b0`…`wm-b10`). `st.html` keeps this markup **[ran]**.
- Printing the standalone page: the print rules keep blocks whole (`break-inside: avoid`), print the residue colours, remove the scroll container, and size the font so the widest block fits between 10 mm margins on A4 and Letter (portrait down to 8 px, then landscape, floor 6 px). They are prefixed with `body` because the fragment's `<style>` comes later and would otherwise win **[ran]** (Firefox only). A block taller than a page (about 70 sequences with both rows shown) cannot be kept whole, so then only the rows are kept whole and the block breaks across pages; a 70-row page went from 10 pages with a nearly empty first page to 7 full ones **[ran]**. A layout wider than the paper at the smallest font (the scroll layout) is still cut off at the right edge; the page then prints a note, hidden on screen, that says to use the wrapped layout **[ran]**.

Layouts:

| Layout | Behaviour | When |
|---|---|---|
| Scroll | Whole alignment in one `overflow-x: auto` container, sticky names | Default up to 50,000 codon cells |
| Wrapped | Blocks of 30 codons stacked vertically; all blocks | On request; used for the HTML export and printing |
| Windowed | Start codon and width inputs | Default above 50,000 codon cells |

Size limits **[ran]**: computing is not the constraint, the size of the HTML is (about 135 bytes per residue cell and 60 per gap cell; measured before gap tooltips were shortened: 15 MB at 123,000 cells, 133 MB at 1.16 million, each rendered in under a second. `tin` at `--stringency all`, 90% gaps, is 18.5 MB with the short gap tooltips). `render()` draws what it is asked to. A view that is redrawn on every change (the app) passes its options through `fit_options()`, which allows at most `MAX_FULL_CELLS` = 200,000 codon cells: a scroll or wrapped layout of a larger alignment becomes windowed, and a window is narrowed to `200,000 // rows` columns (never below 10). The app says so when it happens (`summary.fit_notes`). The standalone page always holds the whole alignment; the app's Downloads tab and the CLI state its approximate size above the same limit. Measured on synthetic alignments: FAMSA takes 1.2 s for 60 × 2,000 residues and 15 s for 300 × 3,000. The largest recorded case is `tin` at `--stringency all`: 70 × 3,956 = 276,920 cells.

Rendering 50,000 codon cells takes well under a second and gives about 5.8 MB of HTML (115–140 bytes per cell; 75–85 of them are the tooltip, of which about 50 are the species, gene, and transcript repeated on every cell) **[ran]**, so the whole alignment is rendered in the common case. The layout can always be set explicitly; the 50,000-cell rule only picks the default. The window defaults to 150 codons and out-of-range starts are clamped.

Controls (independent):
- Rows shown: nucleotides + amino acids, amino acids only, nucleotides only.
- Compare: all residues, or differences versus the reference (matches shown as dots; the reference row is shown in full; gaps stay dashes).
- Difference level: amino acid or codon. The level decides what counts as a match, and a matching cell is dotted on both lines: at amino-acid level a synonymous codon is a match and is hidden; at codon level only an identical codon is a match, so synonymous changes show their codon and amino acid. The tooltip always has the real codon.
- Colour scheme: Clustal-like (the Clustal X colours by residue group, without its conservation rules), hydrophobicity (Kyte–Doolittle, blue to red), a colour-blind-safe scheme (Okabe–Ito by residue group), none. Text is black or white, whichever contrasts more; every pair is at least 4.5:1. An internal stop is white on black and `U`/`X` are grey in every scheme. Optional nucleotide colours (text colour per base).
- Highlight columns at or above an identity threshold (reliable columns only): a tinted cell with an underline, which stays visible under coloured residues.
- In amino-acids-only mode the cells are one character wide.

Reference: the Drosophila row in MSA mode, or the first displayed row if it is absent or deselected. In pairwise mode the reference is sequence A.

### Optional sub-views

| Sub-view | Status | Notes |
|---|---|---|
| Overview (BioJS MSAViewer) | Built (the Phase 5 spike was a go) | Protein alignment with logo and conservation bars; `wingman.viewer.msa_overview` |
| Single sequence (SeqViz) | Built; the package is an optional extra | `st-seqviz>=0.1.7` (not `streamlit-seqviz`, which is abandoned) |
| Tree | Built | MSA mode with at least three rows only; `wingman.align.tree`, `wingman.viewer.tree` |

MSAViewer facts **[ran]**:
- Upstream `wilzbach/msa` is archived and unmaintained, `cdn.bio.sh` is dead, and npm `msa@1.0.3` throws on construction.
- The fork `@jlab-contrib/msa@1.1.2` (Boost Software License 1.0, 468 KB) renders, and `msa.io.fasta.parse` and `m.g.colorscheme.addStaticScheme` work. The logo and conservation bars need `vis: {conserv: true, seqlogo: true}`.
- Its model is one character per column, so it cannot replace the codon view.
- Its FASTA parser splits headers on spaces and `|`. Build the `{name, id, seq}` objects as JSON directly; do not round-trip the output FASTA.
- It has no tree integration.
- Embedding: `st.iframe` (a one-way iframe; `st.components.v1.html` is deprecated). Serve the vendored file from `app/static/` with `[server] enableStaticServing = true` in `.streamlit/config.toml`, launching as `streamlit run app/streamlit_app.py`. Put data in a `<script type="application/json">` node.
- Spike results (headless Firefox, 2026-12-03) **[ran]**: renders from the vendored file alone with no network request; names, order, and rows match the codon view; logo and conservation bars show; the wingman colour schemes are applied with `addStaticScheme` (the viewer draws them at 60% opacity); a 10 × 1500-column alignment loads in 0.2 s and a scroll step takes about 1 ms. The FlyBase domain-feature check was not attempted (it was the optional one).
- The viewer scrolls only by dragging the canvas, so the page adds two range sliders: Columns, bound to the viewer's `_alignmentScrollLeft`, and Rows, bound to `_alignmentScrollTop` and shown only when there are more sequences than fit the 420 px the rows get (27) **[ran]**.
- `overview_document(alignment, script_src=… | script_text=…, scheme=, logo=)` returns the whole page. Row data go in a `<script type="application/json">` node with `<`, `>`, and `&` escaped; the app passes the HTML string to `st.iframe` with `script_src="/app/static/msa/msa.js"`, which resolves against the app's origin.
- The vendored files and their sha256 are listed in `app/static/msa/README.md`; a test checks the hashes. The bundle also carries third-party code under permissive licences (html2canvas, MIT).
- Alternatives if the spike fails: `@nightingale-elements/nightingale-msa` (actively released) or pyMSAviz (static, no JavaScript).

### App structure

- **Branding:** `st.set_page_config(page_icon=…)` with `assets/logo-icon.svg`, and `st.logo` with `assets/logo-lockup.svg` and `icon_image=assets/logo-icon-transparent.svg`. Streamlit 1.68 accepts the SVG paths **[ran]**. The logo uses `size="large"`.
- **Sidebar:** query input; species multiselect; stringency selector (`stringent` by default, or `all`, passed through to the Alliance filter); best-only; all-transcripts; Run button. Controls are disabled during a run.
- **Settings:** the app has no flags. `wingman.config.app_settings()` reads `WINGMAN_OFFLINE` (use only the cache), `WINGMAN_REFERENCE_DIR`, and `WINGMAN_FLYBASE_RELEASE` from the environment or `.env`; `WINGMAN_CACHE_DIR` works as elsewhere. `.streamlit/config.toml` turns off Streamlit's usage statistics.
- **Front-end helpers:** `wingman.summary` (no Streamlit in it) builds the manifest table, the default row selection, the notices about failed or missing sequences, and the QC summary.
- **Run:** call `run_pipeline` with a callback feeding `st.status`. Partial failures show as warnings. Every `status.update` must pass `expanded=True`; without it Streamlit 1.68 closes the box and hides the per-stage lines **[ran]**. Progress is per stage (0/n, then n/n).
- The Advanced expander has a `key`, which keeps it open or closed as the user left it; without one it closed itself whenever a sidebar element appeared or disappeared above it **[ran]**. A browser run on 2026-12-04 (headless Firefox, app online on a copy of the recorded cache) confirmed the two paths that only `AppTest` had covered: `Dl` live, picking Delta, with `Dl → Delta (FBgn0000463)` under the box and with the result; and `Cdk1` with orthologs from the real bulk file (`ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz`).
- **Advanced (sidebar expander):** ignore the cache for one run (the CLI's `--refresh`; disabled offline, and it resets itself after the run), orthologs from the bulk file (`orthology_source="file"`; off and disabled when the filter is `all`; a missing file shows the `ReferenceMissing` message), and leave out the fly reference. `wingman.config.pipeline_options()` builds the `PipelineOptions` from the form and `app_settings()`.
- **State:** the current `PipelineResult` lives in `st.session_state`. Cross-session reuse comes from the on-disk HTTP cache. Do not put `st.cache_data` on `run_pipeline` (the callback is unhashable and is skipped on a cache hit **[ran]**). Use `st.cache_data` for `align()` and statistics only; the cache key is `alignment_key` and the records are passed unhashed.
- **Widget state:** Streamlit drops a widget's value when the widget is not drawn (a closed lazy tab) or is redrawn disabled (the sidebar during a run) **[ran]**. The app therefore assigns every state key through `st.session_state` at the top of each run, which keeps the value. Without this the sidebar empties after a run and the mode and pair reset when another tab is opened.
- **Tabs:**
  1. *Orthologs*: manifest as `st.dataframe` with `on_select="rerun"`, `selection_mode="multi-row"`, and `selection_default` set to every row with a CDS. Map row positions to `seq_id`. Fewer than two selected rows shows a message.
  2. *Alignment*: mode selector (MSA or pairwise), pair selectors with a stats panel in pairwise mode, display controls, and sub-tabs. Wrap it in `@st.fragment` so display changes rerun only the viewer. Changing mode, pair, or row selection re-runs `align()` only.
  3. *Downloads*: CDS FASTA, aligned protein and codon FASTA, manifest TSV, run log, standalone HTML. Use callable `data` with `on_click="ignore"`. The alignment files are of the alignment on the Alignment tab (selection, mode, pair, display settings).
  4. *Run info*: log, release versions, QC summary.
- Expensive tab bodies render lazily: `st.tabs(..., key=, on_change="rerun")` and each tab's `.open` **[ran]**. The Orthologs tab is always drawn, because the other tabs read its row selection. `AppTest` opens a tab by setting the tabs key in session state, and sets a row selection by assigning `{"selection": {"rows": [...]}}` to the dataframe's key **[ran]**.
- A `None` option in `st.selectbox` shows as "Choose an option"; the automatic layout is the string `auto` in the app **[ran]**.
- The Alignment tab's sub-views are chosen with a segmented control (`view`: Codons, Overview, Single sequence, Tree) rather than nested `st.tabs`, so only the chosen one is computed. Switching views inside the fragment does not pass through `main`, so the fragment re-assigns the tab's own widget keys (`ALIGNMENT_KEYS`) at its top; without that, settings made in one view were lost on the way through another **[ran]**.
- Single sequence: `st-seqviz` (MIT) shows the CDS with a translation track, linear view, `disable_external_fonts=True`; it made no request outside the app in the browser check **[ran]**. SeqViz translates with the standard code, so for a mitochondrial code or a selenoprotein the translation track is left out and wingman's own translation, shown beneath in every case, is the one to read (`summary.sequence_view`). Without the package the view shows the sequences as text and says how to install it.
- Tree: `st.html` removes `<svg>` when it sanitises **[ran]**, so the tree is shown with `st.iframe` (`viewer.tree.tree_document`). In pairwise mode or below three rows the view shows a message instead. "Order rows by tree" reorders the codon view, the overview, and the downloads through `align.reorder()`, which changes the row order only.
- Standalone HTML export: the full alignment in wrapped layout with the current mode, colour scheme, and row selection, from the same `render()` function. The CLI `--html` flag uses it too, with the `--html-*` flags for the display options.
- Handled states: ambiguous query (show candidates and let the user pick; the text box keeps what was typed, the chosen FBgn is run and remembered for that text, shown as `Dl → Delta (FBgn0000463)` under the box and with the result, and "Choose another gene" re-offers the candidates), unresolved query, zero orthologs, a species with no CDS, reference fetch failed (warning; first row becomes the reference), very large alignment (windowed layout; see the size limits above), a selection of which fewer than two sequences can be aligned (a message naming the excluded ones, instead of an empty view).
- Run failures in the app (Phase 8 review) **[ran]**: each kind has its own message. Offline cache miss: says the app is offline and to run the query once online. Request failure: says to press Run again, since fetched responses are cached. Setup (reference tables, cache): the library's message, which names the fix. Anything else is caught as a bug, reported with its type, and its traceback goes to the terminal. In every case the form is usable again; before this review an unexpected exception left `running` set, so every rerun repeated the failing run with the sidebar disabled.

### Tree

- Build a `MultipleSeqAlignment` with index-based IDs (`r0…`; the distance matrix is keyed by ID) and placeholders as `X` (`aa_aligner`). Biopython 1.88 also accepts the newer `Alignment` class **[ran]** (the first draft of this section said it failed).
- Distances are those of `DistanceCalculator("blosum62")` (1 − score / best self-score over the columns where neither row has a gap), computed with numpy in `tree.distances`: the Biopython loop took 6.7 s for 60 × 2,056 and would take minutes for a few hundred rows; the numpy version takes 0.05 s and gives identical values **[ran]** (tests compare the two). Then neighbour joining only. UPGMA assumes a molecular clock, which does not hold here.
- Neighbour joining (Biopython) is cubic: 0.6 s for 150 rows, 4.8 s for 300. The tree is offered for 3 to `MAX_ROWS` = 300 rows (`tree_problem()` gives the reason otherwise); `build_tree` itself has no upper limit.
- Clamp distances to 0..1: `X` scores -1 against itself in BLOSUM62, so placeholder-heavy pairs fall outside **[ran]**. Rows sharing no ungapped column are at distance 1.
- Clamp negative branch lengths to 0, then root at the midpoint and ladderize (smaller clade first, ties by `seq_id`). Do not use Biopython's `Tree.root_at_midpoint`: in 1.88 it raises `UnboundLocalError` when all distances are 0 and misplaces the root on the `Cdk1` tree **[ran]**; `wingman.align.tree` roots the tree itself.
- Rows are sorted by `seq_id` first, so the tree does not depend on row order.
- "Order rows by tree" keeps the reference first and orders the rest by the tree.
- Label it as a quick distance-based tree, not a phylogeny. The distance ignores gapped columns, and the branches carry no support values.
- The CLI writes the tree with `--tree` (needs `--align msa`): `{FBgn}_tree.svg`, the same SVG as the app shows, and `{FBgn}_tree.nwk`, Newick with `seq_id` leaf names and the tree's branch lengths (`tree.newick`, `writers.write_tree`). Fewer than three aligned sequences is not an error: the run says there is no tree. The overview stays app-only.
- `build_tree`, `tree_order`, and `tree_available` are in `wingman.align.tree`; `render_tree` (inline SVG, no JavaScript, drawn without matplotlib), `tree_document`, and `TREE_CAPTION` are in `wingman.viewer.tree`. `Cdk1` (8 × 336) takes 0.02 s.

## 6. Module layout

```
src/
  wingman/
    models.py                         # typed models for every stage
    http.py                           # client, per-host limiter, SQLite cache, offline mode
    endpoints.py                      # one function per remote endpoint: URL, parameters, cache key
    config.py                         # load_env(): optional .env defaults for environment variables
    species.py                        # the species table
    reference.py                      # reference files: locate in the reference directory, download if missing
    resolve.py  orthologs.py  idmap.py  transcripts.py  cds.py  qc.py
    pipeline.py                       # run_pipeline(...)
    writers.py                        # FASTA, manifest, log
    align/
      translate.py                    # genetic codes, translation, back-translation, CodonAlignment
      msa.py                          # pyfamsa wrapper
      pairwise.py                     # Biopython wrapper
      stats.py                        # column and pairwise statistics, reliability mask
      tree.py                         # distance tree: NJ, midpoint root, row order
    viewer/
      render.py                       # CodonAlignment -> HTML (pure)
      flags.py                        # the CLI's --html-* flags -> RenderOptions
      colors.py
      msa_overview.py                 # the MSAViewer overview page (for an iframe)
      tree.py                         # Tree -> SVG
    cli.py
app/
  streamlit_app.py                  # thin front end
  static/msa/                       # vendored MSAViewer (msa.js, LICENSE, README with sha256)
scripts/
  generate_logo.py                  # writes the logo SVGs to assets/ (or a directory given as an argument); deterministic. --png adds social-preview.png
  download_reference.py             # downloads the FlyBase tables (and optionally the Alliance orthology file) into data/
  record_fixtures.py                # Phase 0: records tests/fixtures/http through wingman.http
.streamlit/config.toml
assets/                             # tracked logos: logo-icon, logo-icon-transparent, logo-lockup, social-preview (.svg), and social-preview.png
data/                               # generated inputs, outputs, and downloaded reference files; contents git-ignored
tests/
  fixtures/alliance/  fixtures/ensembl/   # raw API responses saved during the spec review
  fixtures/http/                    # the offline cache (http_cache.sqlite), recorded by scripts/record_fixtures.py
.env.example                        # template for the optional .env (NCBI credentials, cache directory)
README.md                           # overview, quick start, usage, error messages
pyproject.toml                      # dependencies, extras, pytest and ruff settings
environment.yml                     # conda env; installs the package with `pip install -e .[dev]`
requirements.lock                   # exact pins for a reproducible install (written in Phase 0)
LICENSE                             # GPL-3.0-or-later
THIRD_PARTY_NOTICES.md              # licences of dependencies and the vendored script; data sources' terms
```

## 7. Testing

- **Fixtures:** raw Alliance and Ensembl responses from the spec review are in `tests/fixtures/alliance/` and `tests/fixtures/ensembl/` (see `tests/fixtures/README.md`) for parser tests. For everything else, the on-disk cache is the fixture format. `scripts/record_fixtures.py` records it by running the pipeline itself for every test query and option set against the live APIs, so the cache holds exactly the requests the pipeline makes; run it again whenever a stage adds or changes a request (cached items are not fetched again). Tests run with `--offline`. No test touches the network by default.
- **FlyBase tables:** not committed, in full or trimmed. Resolver unit tests write small synthetic tables in the real format to a temporary directory (rows defined in the test code, including the `Dl`/`dl` and `h`/`H` collision sets). Tests that run the whole pipeline read the real tables from `data/`, pinned to one FlyBase release (`fb_2026_03`, the release the HTTP fixtures were recorded against; one constant in `tests/conftest.py`). They fail with the `ReferenceMissing` message, which names `scripts/download_reference.py --release fb_2026_03`, if that release is not there; they never download and never skip. Bump the pin only when re-recording the fixtures. The download code is tested with a mock transport.
- **No live contract tests** (decided 2026-12-04; the `live` marker was removed). `scripts/record_fixtures.py` re-records every request live, and the fixture tests then show any change in a response's shape. The default run is `-m 'not emboss'`.
- **Viewer:** structural assertions, plus a round-trip test that parses the rendered HTML back into per-row codon strings and compares them with the `CodonAlignment`, for all three layouts. Avoid whole-file snapshots.
- **App:** Streamlit `AppTest` smoke tests against the offline cache. `AppTest` reads the `st.html` body but runs no browser, so sticky positioning, tooltips, and colours need a manual checklist. A headless-Firefox check on 2026-12-03 covered the dark theme (the light alignment panel reads well) and one live run (`wg`: 6 ortholog rows, 7 sequences, about 51 s on an empty cache).
- **Independent check:** align the exported protein FASTA with EMBOSS needle (pairwise) and compare column registration in the homeodomain and one flanking region. Done by hand on 2026-12-03 with EMBOSS 6.6.0 (`needle -gapopen 10 -gapextend 0.5 -datafile EBLOSUM62`) for fly `tin` vs human NKX2-5 and mouse vs human NKX2-5: both alignments are identical to wingman's in every column, with the same length, identity, similarity, gap count, and score (246.5 and 1469.0) **[ran]**. Automated as `pytest -m emboss` (`tests/test_align.py`), deselected by default; it compares every column and needle's length, identity, similarity, gaps, and score, and fails, not skips, if `needle` is not on PATH. EMBOSS is not a dependency.
- **Test queries:**
  - `Cdk1` → `FB:FBgn0004106` (primary). Stringent orthologs on 2026-12-03 are exactly one per v1 species, each best and best-reverse: human CDK1, mouse Cdk1, rat Cdk1, zebrafish cdk1, *X. tropicalis* cdk1, worm cdk-1, yeast CDC28 **[live]**. It is the default gene for end-to-end, alignment, viewer, and app tests: every species and both Ensembl divisions are covered, the expected manifest is eight rows, and the protein is short and well conserved. Human, rat, and mouse genes share the symbol, so it also exercises the D. mel filter in search.
  - `tin` → `FB:FBgn0004110` (secondary: one-to-many orthologs, species with no ortholog, the stringent/all difference, and the NKX2-5 pairs for the agreement and EMBOSS checks). Stringent orthologs on 2026-12-03: human NKX2-2; mouse Nkx2-3, Nkx2-5, Nkx2-6; rat Nkx2-3, Nkx2-5, Nkx2-6, Nkx2-8; zebrafish nkx2-5; *X. tropicalis* nkx2-2; worm ceh-27, ceh-28; none in yeast or *X. laevis*. Human NKX2-5 appears only with `--stringency all`.
  - `mt:CoI` (FBgn0013674): exercises mitochondrial genetic codes and filename sanitising.
  - `Dl` and `h`: must raise `AmbiguousSymbol`.
  - `rpr` (*reaper*, FBgn0011706): no orthologs at either stringency **[live]**; the zero-ortholog case. It is protein-coding, so the query row still has a CDS.
  - Recorded without a fly query: human GPX1 (`ENSG00000233276`, `U` at residue 49), worm *ctc-1* (`WBGene00010964`, on `MtDNA`), and the NCBI route for yeast CDC28 (gene 852457, `NM_001178508.3`), whose CDS is identical to the Ensembl one. Added while closing the Phase 1 gaps: `endos` (FBgn0061515, two rat genes on one transcript); forced-NCBI runs for `Cdk1`, `mt:CoI`, and `endos` (mouse); the partial RefSeq mRNAs `XM_031893897.1`, `XM_002938763.3`, `XM_031906400.1`; human HLA-A for the primary-chromosome tie-break; the unknown gene `FB:FBgn9999999` (orthologs: 200 with total 0; gene record: HTTP 400); the searches for `FBgn0004106` and `notagene123`; and `Cdk1` orthologs in pages of 3. The cache holds 648 entries.

## 8. Implementation plan

Phases 0–4 and 8 are the required path, in order; each ends with a passing acceptance check before the next starts. Phases 5–7 are optional branches after Phase 4.

**Phase 0: verify and record.**
1. Confirm the worm mitochondrial seq region name. The rate figures marked **[unverified]** (Ensembl 15 req/s, NCBI 10 req/s with a key) are taken from the providers' documentation and are not tested; revisit only if requests are rejected. The limiter uses 10 req/s for Ensembl.
2. Build `http.py`: the client, per-host limiter, SQLite cache, and offline mode from section 3, with unit tests. The live checks and the fixture recording both go through it.
3. Confirm the NCBI fallback end to end (elink, then efetch) for one gene, calling the route directly with the `NCBI_Gene` ID of a yeast gene. Yeast normally resolves through the Ensembl xref step, so the route has to be forced.
4. Choose the no-ortholog test gene.
5. Record fixtures for all test queries with `scripts/record_fixtures.py`. The FlyBase tables come from `scripts/download_reference.py` (done).
6. Write `requirements.lock` (section 10).
7. Settle any decisions in section 9 still marked as needing an answer.
Status: complete on 2026-12-03. See `PHASE0.md`.
*Accept:* `PHASE0.md` findings table; `http.py` tests pass offline; fixtures committed; `requirements.lock` committed and a fresh environment built from it installs cleanly. The `wingman` console entry point is enabled in Phase 1 with `cli.py`.

**Phase 1: fetch pipeline.**
Stages 1–5 behind `run_pipeline`, with models, writers, CLI, and batch mode, on the HTTP layer from Phase 0. Re-record `tests/fixtures/http/` with the CLI if the pipeline's requests differ from the Phase 0 recording.
*Accept:* offline, `wingman Cdk1` writes a manifest and FASTA with one row for each of the seven v1 species plus the query row, all passing QC; `wingman tin` rows match the recorded stringent set (twelve orthologs, none in yeast); `wingman mt:CoI` produces no false `internal_stop` flags; `wingman Dl` exits 1 listing candidates; a three-line batch file completes with one ambiguous entry.
Status: complete on 2026-12-03. All five checks pass offline (`tests/test_pipeline.py`, `tests/test_cli.py`). `wingman tin --stringency all` also runs offline: 70 rows, one through the NCBI route.

**Phase 2: alignment.**
`translate.py`, then `pairwise.py`, `msa.py`, `stats.py`, and the CLI `--align` and `--pair` flags.
*Accept:* invariants I1–I4 pass in both modes on all fixtures, including the mitochondrial, selenoprotein, leftover-base, and internal-stop cases; the agreement test passes; `wingman Cdk1 --align msa` writes the aligned FASTA files.
Status: complete on 2026-12-03 (`tests/test_align.py`, `tests/test_cli.py`). The invariants run on `Cdk1`, `mt:CoI`, and `tin` (MSA, and every fly–ortholog pair), on `Cdk1 --all-transcripts` (two real transcripts with leftover bases), on human GPX1 (selenocysteine), and on synthetic internal-stop, leftover-base, and ambiguous-base records. The `Cdk1` MSA has 8 rows and 336 codon columns; fly–human pairwise identity is 71.7% (213/297).

**Phase 3: codon viewer.**
`colors.py`, `render.py` with all three layouts and all controls, and the CLI `--html` export.
*Accept:* structural and round-trip tests pass; `wingman Cdk1 --align msa --html` opens in a browser and passes the manual checklist; registration matches EMBOSS needle in the two named regions.
Status: complete on 2026-12-03 (`tests/test_viewer.py`), apart from checklist items that need a person at a browser (`TODO.md`): hover tooltips and the look on a dark Streamlit page. The name column staying put while scrolling was confirmed in Phase 4. The round trip passes for all three layouts on `Cdk1`, `mt:CoI`, and `tin` (MSA) and `Cdk1` (pairwise). Layout, colours, differences mode, highlighting, and greyed columns were checked on headless-Firefox screenshots. The EMBOSS comparison is under section 7.

**Phase 4: Streamlit app.**
Sidebar, run with progress, session state, tabs, downloads, error states.
*Accept:* `AppTest` smoke tests pass offline for `Cdk1`, an ambiguous query, and a zero-ortholog query; a full run from query to rendered alignment works in the browser.
Status: complete on 2026-12-03 (`tests/test_app.py`). The browser run was done offline on the recorded cache in headless Firefox driven through geckodriver: `Cdk1` from query to the orthologs table, the MSA and pairwise views, the downloads, and the run info, with no errors; the name column stays in place when the alignment is scrolled sideways. Not yet done by a person: a live (online) run, a dark page theme, and hover tooltips (`TODO.md`).

**Phase 5 (optional): MSAViewer spike, half a day.**
Vendor `@jlab-contrib/msa@1.1.2` with its licence and a recorded sha256, embed it with `st.iframe`, and check: renders offline; names correct; logo and conservation bars; custom colour scheme; responsive at 10 × 1500 columns; domain features from the FlyBase `/domain/{FBpp}` endpoint mapped to alignment columns.
*Go* if all but the last pass. *No-go:* delete the spike.
*Accept (if go):* the Overview tab shows the same rows, order, and names as the codon view in both modes.
Status: go, complete on 2026-12-03 (`tests/test_msa_overview.py`, `tests/test_app.py`, and a headless-Firefox run of the app). Domain features were not attempted and were dropped on 2026-12-03.

**Phase 6 (optional): single sequence view.**
`st-seqviz>=0.1.7` sub-tab with a sequence selector, CDS, and translation.
*Accept:* selecting any row shows its CDS and translation without errors.
Status: complete on 2026-12-03 (`tests/test_app.py`; rendered in headless Firefox for fly `Cdk1`).

**Phase 7 (stretch): tree.**
*Accept:* the tree renders for `Cdk1` in MSA mode; the tab is disabled in pairwise mode and below three rows; tree ordering keeps the reference first.
Status: complete on 2026-12-03 (`tests/test_tree.py`, `tests/test_app.py`; rendered in headless Firefox for `tin`). The view is one option of a segmented control, which cannot disable a single option, so in pairwise mode or below three rows it shows a message instead.

**Phase 8: polish.**
README (a first version exists; bring it up to date with the working commands), licence notices, large-alignment handling, error-state review.
*Accept:* a clean environment built from the lock file passes `pytest`; the README steps reproduce the `Cdk1` run.
Status: complete on 2026-12-03. A fresh virtual environment installed from `requirements.lock` (its `pip freeze` equals the lock) passes the suite (524 tests), and the README's quick start, run in it against an empty cache and a newly downloaded reference directory, gives the `Cdk1` output the README shows (live, 20 s).
Licence notices: `THIRD_PARTY_NOTICES.md` (dependency licences from package metadata, the vendored MSAViewer, where each data source states its terms; the terms themselves are not restated, because only NCBI's page could be read by the check), an SPDX line in every source file, and the licence stated by `wingman --version`, the app's About box, and a credit line in the standalone HTML page. A test ties the notices to the dependency list in `pyproject.toml`.

## 9. Decisions

| Decision | Choice | Status |
|---|---|---|
| Default stringency | `stringent` (the Alliance default). `--stringency all` in the CLI and a stringency selector in the app sidebar pass the wider filter through. Consequence: human NKX2-5 is not returned for `tin` by default | Decided |
| Project licence | GPL-3.0-or-later, matching `pyfamsa`. `LICENSE` and the `pyproject.toml` licence field are in place; `pyfamsa` stays a required dependency | Decided |
| Deployment target | Local, single user (`streamlit run` on the user's own machine). No authentication. The cache and limiter stay thread- and process-safe so a server deployment remains possible later | Decided |
| *X. laevis* | Deferred until after v1. When added: NCBI route only, `.L` and `.S` homeologs as separate rows | Decided |
| NCBI contact details | Opt-in: nothing identifying is sent by default (3 req/s); `NCBI_EMAIL` and `NCBI_API_KEY` are sent only if set in the environment | Decided |
| Project, package, and CLI name | `wingman`. Logo SVGs are tracked in `assets/` and regenerated by `scripts/generate_logo.py` | Decided |
| Primary test gene | `Cdk1` (one stringent ortholog in every v1 species). `tin` stays as the one-to-many and missing-species case | Decided |
| Reference files | Never committed, whole or trimmed. `scripts/download_reference.py` fetches them into `data/`; the pipeline does not download them itself | Decided |
| Tests that need FlyBase tables | Split: resolver unit tests use synthetic tables written by the test; whole-pipeline tests read the real tables from `data/`, pinned to release `fb_2026_03`, and fail if they are missing (section 7) | Decided |
| Ortholog source | The Alliance API by default; `--orthologs file` reads the bulk orthology file (stringent only) | Decided |
| Missing reference files | Error only. Neither `run_pipeline` nor the CLI or app downloads them; the error names the script | Decided |
| Settings file | Optional git-ignored `.env`, loaded with `python-dotenv` by entry points; shell variables win | Decided |
| Rate-limit verification | Not tested; documented figures are used (section 8, Phase 0 step 1) | Decided |
| Branching | One branch per phase (`phase-0-setup`, …), merged into `main` when the phase's acceptance check passes | Decided |
| Logo wordmark and social preview | The wordmark stays as SVG text. `scripts/generate_logo.py --png` renders `assets/social-preview.png` with headless Firefox, because cairo-based converters drop the logo's SVG filters **[ran]** | Decided |
| Symbol resolution | FlyBase bulk tables first, Alliance search as fallback; case-sensitive | Decided |
| One-to-many orthologs | Keep all, ordered by best / best-reverse / method count | Decided |
| Transcript per gene | Canonical protein-coding, with the stage 4 fallback | Decided |
| Reference sequence | The D. mel CDS, fetched by default, pinned first | Decided |
| Language and HTTP | Python 3.11+ (developed on 3.13), `httpx` | Decided |
| Aligners | FAMSA for MSA; Biopython `PairwiseAligner` for pairwise | Decided |
| Viewer | Server-side HTML/CSS via `st.html`, no JavaScript | Decided |
| Default view | Scroll layout, nucleotides + amino acids | Decided |
| MSAViewer, SeqViz, tree | Optional phases 5, 6, 7 | Decided |

## 10. Dependencies

Required: `httpx`, `platformdirs`, `python-dotenv`, `biopython>=1.88`, `pandas`, `numpy` (imported directly by the tree; Biopython and pandas need it anyway), `pyfamsa>=0.7.0`, `streamlit>=1.68`. Development: `pytest`, `ruff`. Optional: `st-seqviz>=0.1.7` (the `seqviz` extra, MIT; the single-sequence view falls back to text without it). The tree is drawn as SVG, so there is no `matplotlib` dependency. Vendored: MSAViewer `@jlab-contrib/msa` 1.1.2 (BSL-1.0, GPL-compatible) in `app/static/msa/`. The version floors are the versions the review ran against. `pyproject.toml` is the single list of dependencies and keeps the floors; `environment.yml` installs from it.

Lock file: `requirements.lock` holds exact pins for every installed package (`pip freeze --exclude-editable` from the working environment), written in Phase 0 and regenerated whenever a dependency changes. A reproducible install is `pip install -r requirements.lock` followed by `pip install --no-deps -e .`. This is what "the lock file" means in Phases 0 and 8.

## 11. Out of scope for v1

Paralogs; *X. laevis*; non-model organisms (Ensembl Compara or DIOPT later); alignment editing and annotation; rigorous phylogenetics; protein structure views; SVG or PNG export; selection events from embedded JavaScript viewers back to Python.

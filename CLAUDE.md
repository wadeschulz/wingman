# CLAUDE.md

## Project

wingman: a Python tool that takes a *D. melanogaster* gene symbol, fetches ortholog CDSs from model organisms (Alliance → Ensembl / NCBI), builds a codon-aware alignment, and shows it in a read-only Streamlit viewer.

`SPEC.md` is the source of truth. Read the relevant section before implementing anything, and update it in the same change when a decision or a verified fact changes.

## Status

Phases 0–4 are complete (Phase 0 findings in `PHASE0.md`). The fetch pipeline works end to end offline: `resolve`, `orthologs`, `idmap`, `transcripts`, `cds`, `qc`, `writers`, `pipeline.run_pipeline`, and the `wingman` CLI with batch mode; `models.py` is the contract between stages. Also in place: `wingman.http` (limiter, retries, SQLite cache, offline mode), `wingman.endpoints` (one function per remote endpoint; owns URLs and cache keys), `wingman.species`, `wingman.reference`, `wingman.config`, the recorded offline cache in `tests/fixtures/http/`, and `requirements.lock`. Alignment (Phase 2) is in `wingman.align`: `align(records, mode, params, pair=)` returns a `CodonAlignment` for `msa` (pyfamsa) or `pairwise` (Biopython), with column and pairwise statistics; `writers.write_alignment` and the CLI `--align` / `--pair` flags write the aligned FASTA files. The codon viewer (Phase 3) is in `wingman.viewer`: `render(alignment, RenderOptions)` returns an HTML fragment with inline CSS and no JavaScript, `render_document` a standalone page; `writers.write_alignment_html` and the CLI `--html` flag write it. The Streamlit app (Phase 4) is `app/streamlit_app.py`, with its Streamlit-free helpers in `wingman.summary` and its settings in `wingman.config.app_settings()` (`WINGMAN_OFFLINE`, `WINGMAN_REFERENCE_DIR`, `WINGMAN_FLYBASE_RELEASE`). The gaps each phase left were then worked through on `todo-gaps` (NCBI transcript choice and mitochondrial genes, the reference-directory default, a low-coverage warning, aligner and `--html-*` flags, smaller viewer HTML, print rules, the app's Advanced options); what remains is in `TODO.md`. The optional views (Phases 5–7) are done on `phases-5-7-optional-views`: the Alignment tab has a View control (`codon`, `overview`, `sequence`, `tree`); the MSAViewer overview is `wingman.viewer.msa_overview` with the bundle vendored in `app/static/msa/`, the single-sequence view uses the optional `st-seqviz` (`summary.sequence_view`), and the distance tree is `wingman.align.tree` (`build_tree`, `tree_order`) plus `wingman.viewer.tree` (`render_tree`, `tree_document`), with `align.reorder()` for "order rows by tree". Phase 8 (polish) is done on `phase-8-polish`: error-state review (`http.CacheError`, `reference.reading`, one-line CLI errors, the app's per-kind messages), size limits for large alignments (`viewer.render.fit_options`, `MAX_FULL_CELLS`; `align.tree.MAX_ROWS`, `tree_problem`), licence notices (`THIRD_PARTY_NOTICES.md`, SPDX lines, `tests/test_notices.py`), and the README. Every phase in `SPEC.md` section 8 is complete. `TODO.md` holds open items outside the phase plan. All decisions in section 9 are settled.

The project is named **wingman**. The package lives at `src/wingman/`. The logo SVGs are tracked in `assets/`; `python scripts/generate_logo.py` regenerates them (deterministic output).

## Environment

```
conda env create -f environment.yml
conda activate wingman
```

Reference files (FlyBase symbol tables) are not in the repository. Download them once; the script skips files that are already there. The reference directory is `--reference-dir` / `--dir`, else `WINGMAN_REFERENCE_DIR`, else `./data` if it exists (the case in a checkout), else the per-user data directory; `python -m wingman.reference` is the same command for an installed copy:

```
python scripts/download_reference.py              # add --orthology for the Alliance bulk file, --update for a newer release
pytest                                            # offline; whole-pipeline tests need the tables above (release fb_2026_03)
```

Working now (`wingman` is on the PATH once the env is active):

```
wingman Cdk1 --out out/                              # live; add --offline to use only the cache
wingman --batch queries.txt --out out/
wingman Cdk1 --align msa --html --out out/           # also writes the protein and codon alignments, and the HTML page
wingman Cdk1 --align msa --tree --out out/           # also writes the distance tree as SVG and Newick
wingman Cdk1 --align pairwise --pair Dmel_FBtr0080051 Hsap_ENST00000395284 --out out/
wingman tin --align pairwise --gap-open 12 --gap-extend 1 --out out/
wingman Cdk1 --align msa --html --html-scheme colorblind --html-highlight 80 --out out/
wingman --batch queries.txt --orthologs file --out out/   # ortholog list from the bulk file (download_reference.py --orthology)
WINGMAN_CACHE_DIR=tests/fixtures/http wingman Cdk1 --offline --flybase-release fb_2026_03 --out data/run
python scripts/record_fixtures.py                    # live; re-record after changing any request
streamlit run app/streamlit_app.py                   # the app; WINGMAN_OFFLINE=1 to use only the cache
pytest -m emboss                                     # needle comparison; needs EMBOSS on PATH (not a dependency)
```

## Layout

- `src/wingman/`: the package. `pyproject.toml` is the single dependency list; `environment.yml` installs from it.
- `data/`: generated inputs, outputs, and downloaded reference files (the FlyBase tables, the offline orthology file). Contents are git-ignored; write run outputs here, not in the repository root. Never commit reference files, trimmed or whole; the pipeline and tests read them from here and never download them. Whole-pipeline tests are pinned to FlyBase release `fb_2026_03` (`download_reference.py --release fb_2026_03`).
- `.env`: optional local settings (`NCBI_API_KEY`, `NCBI_EMAIL`, `WINGMAN_CACHE_DIR`, `WINGMAN_REFERENCE_DIR`, and the app's `WINGMAN_OFFLINE` and `WINGMAN_FLYBASE_RELEASE`), git-ignored; `.env.example` is the tracked template. Never read, print, or commit `.env` values. Entry points call `wingman.config.load_env()`; library code reads `os.environ`.
- `scripts/`: thin command-line wrappers around the package (`download_reference.py`) and the standalone `generate_logo.py`.
- `assets/`: tracked logos for the app and the README. `generate_logo.py --png` renders `social-preview.png` with headless Firefox; do not use cairosvg, which drops the logo's SVG filters.
- `tests/fixtures/`: tracked. `http/http_cache.sqlite` is the offline cache the tests read (use the `offline_client` fixture in `tests/conftest.py`). `alliance/` and `ensembl/` hold raw API responses from the spec review (see its `README.md`).

## Rules

- **Branching.** One branch per phase. Commit there; merge into `main` only when the phase's acceptance check passes. Do not commit directly to `main`.
- **Phase order.** All phases are complete. New work goes on its own branch, from `TODO.md` or a new section of `SPEC.md`.
- **Library first.** All logic lives in the `wingman` package. `cli.py` and `app/streamlit_app.py` stay thin.
- **Two entry points.** `run_pipeline()` covers fetching (stages 1–5). `align()` is separate and re-runs on selection, mode, or pair changes. Never make alignment a pipeline step.
- **No network in tests.** Default tests run with the offline cache and must fail on a cache miss.
- **Outbound requests.** Respect the per-host limits in `SPEC.md` section 2 (FlyBase and NCBI: 3 req/s). Send a generic User-Agent. Never put a name, email, or machine detail in a request unless `NCBI_EMAIL` / `NCBI_API_KEY` are set by the user.
- **Do not trust an empty 200.** Alliance and Ensembl return HTTP 200 with empty bodies for wrong parameters and unknown IDs. Diff requested against returned IDs and record a reason for every miss.
- **Verify before relying on an endpoint.** The first draft of the spec had wrong paths from memory. Anything marked `[unverified]` needs a live check first. Exception: the Ensembl and NCBI rate figures are deliberately left untested (decided 2026-12-03); do not probe rate limits.

## Facts that are easy to get wrong

- Alliance search needs `category=gene_search_result`; orthologs are at `/api/gene/{curie}/orthologs` with `filter.stringency` and `limit=1000`. IDs must be CURIEs (`FB:FBgn0004110`).
- Test genes: `Cdk1` (FBgn0004106) is the primary one, with exactly one stringent ortholog in each of the seven species. `tin` is the one-to-many case with no yeast ortholog.
- `endos` (FBgn0061515) is the two-genes-one-transcript case (rat Arpp19 and LOC100360828).
- `rpr` (FBgn0011706) is the zero-ortholog gene. A zero-result Alliance ortholog response has no `results` key.
- Remote calls go through `wingman.endpoints`; do not build URLs or cache keys in stage code. After adding or changing a request, re-record with `python scripts/record_fixtures.py` (live, about 4 minutes from empty).
- Ensembl proteins show `M` for an alternative start codon (`GTG`, `ATT`); compare translations from residue 2. Worm mitochondrial seq region is `MtDNA`.
- NCBI `elink` returns UIDs (use `esummary` for the accession); `efetch` reports a bad ID as `Error:` text in a 200.
- NCBI partial CDSs are marked only by `<` / `>` in `[location=]`; there is no `[partial=]` tag. MANE Select is a nuccore keyword (`esearch`), not an `esummary` field.
- Mitochondrial genes have no RefSeq mRNA. Nuccore `esummary.geneticcode` is always the nuclear code; use gene `esummary.geneticsource`.
- Ensembl REST has no partial-CDS tags (`cds_start_NF` / `cds_end_NF`) in `/lookup` or `/overlap`.
- Symbol matching is case-sensitive: `Dl` ≠ `dl`, `h` ≠ `H`. `Dl` and `h` are each a synonym of two genes and must stay ambiguous. A current symbol beats a secondary annotation ID.
- The Alliance bulk orthology file: its `md5Sum` is of the decompressed content; it is stringent-only and can lag the site. `--orthologs file` uses it for stage 2 only; it does not make a run offline.
- Read the manifest with `writers.read_manifest`, never pandas `comment="#"`.
- Ensembl does not N-pad incomplete CDSs and the lookup record has no partial-CDS flag; do not rely on either.
- Offline, an unknown symbol is a `CacheMiss` (the Alliance search fallback cannot run), not `UnresolvedSymbol`.
- Ensembl `/xrefs/symbol`: keep the prefix for HGNC and MGI, strip it for RGD, ZFIN, WB, SGD, Xenbase. `POST /sequence/id` takes at most 50 IDs.
- Genetic code is per sequence (mitochondrial tables 2, 3, 5). Never hard-code table 1.
- Aligner input is the 20 residues plus `X`; never pass `-`, `U`, or an empty sequence to pyfamsa.
- Biopython pairwise: scores are negative, `end_gap_score=0`, take `alignments[0]` and never call `len()` on the result.
- pyfamsa guide trees are `upgma`, `sl`, `slink`, `nj` only. CLI `--gap-open` / `--gap-extend` are positive penalties; `AlignParams` holds negative scores.
- The low-coverage warning fires when both coverages are below 0.5, not either: real orthologs can have one low coverage (fly `tin` vs mouse Zfhx4: 0.09).
- Pairwise identity has two denominators: alignment length (the headline) and aligned columns (the low-identity warning, below 30%). Fly `tin` vs human NKX2-5 is 18% and 37%; pairwise and MSA agree for that pair only inside the homeodomain.
- `align()` leaves out records with no complete codon and same-gene transcripts with an identical CDS; they are listed in `CodonAlignment.excluded`. Degap aligned codons cell-wise (`---`), never character-wise.
- Viewer HTML: every class is prefixed `wm-`, every interpolated value goes through `html.escape`, no JavaScript and no external URLs. A codon cell is a bare `<b>` (codon text) holding an `<i>` (amino acid) directly inside `div.wm-row`; there is no per-cell class. Read rendered HTML through `Parsed` in `tests/test_viewer.py`; keep `data-seq`, `data-start`, `data-end`, `data-layout` stable. Print rules in `render_document` need the `body` prefix to beat the fragment's later `<style>`.
- Headless Firefox here cannot read or write under `/tmp`; screenshot files inside the repository's `data/`.
- Streamlit widget values are lost when a widget is not drawn (closed lazy tab) or is redrawn disabled; the app re-assigns every key in `DEFAULTS` through `st.session_state` at the top of each run. Add new widget keys to `DEFAULTS`. A widget that must reset after a run (`refresh`) is reset in the Run button's callback, not after the widget is drawn.
- `st.status`: pass `expanded=True` on every `update()`, or the box closes and its lines are hidden.
- `AppTest`: open a tab with `app.session_state["tab"] = "Alignment"`; select rows with `app.session_state[f"rows_{run_id}"] = {"selection": {"rows": [...]}}`; read the codon view from `app.get("html")[0].proto.body`.
- A real-browser check without Selenium: `geckodriver` is installed and speaks WebDriver over HTTP.
- `st.html` strips `<svg>` (and AppTest does not show that): the tree goes through `st.iframe(tree_document(...))`. The overview iframe loads only `/app/static/msa/msa.js` (`enableStaticServing` in `.streamlit/config.toml`).
- Switching the Alignment tab's view reruns only the fragment, not `main`: a new widget key in that tab goes in both `DEFAULTS` and `ALIGNMENT_KEYS`, or its value is lost when another view is shown.
- `app/static/msa/msa.js` is vendored; `tests/test_msa_overview.py` checks its sha256 against `app/static/msa/README.md`. Update both together.
- Tree: never use Biopython's `root_at_midpoint` (wrong root on `Cdk1`, crashes on all-zero distances); `wingman.align.tree` roots and ladderizes itself. BLOSUM62 distances can leave 0..1 and are clamped. Tree only in MSA mode with three or more rows.
- SeqViz translates with the standard code only; `summary.sequence_view` drops its translation track for mitochondrial codes and selenoproteins. Always pass `disable_external_fonts=True`.
- Errors: `CacheError` is not an `HttpError` and `ReferenceError` covers unreadable tables as well as missing ones; both end a batch. The CLI and the app catch `Exception` once each, around `run_pipeline` only, to report a bug without a traceback; do not widen those.
- `import wingman.viewer.render as m` gives the `render` function, not the module (the package exports the name); use `importlib.import_module("wingman.viewer.render")` to patch a constant in tests.
- The app must pass `MAX_FULL_CELLS` to `fit_options` explicitly (a default argument is bound at import and cannot be patched). `render()` never limits size itself; the standalone page is always whole.
- Tree distances are numpy (`tree.distances`), tested equal to Biopython's `DistanceCalculator`; do not go back to the Biopython loop (minutes for a few hundred rows).
- A new dependency needs a row in `THIRD_PARTY_NOTICES.md` (`tests/test_notices.py` checks), and a new source file the SPDX line.
- Streamlit: `st.html` for the codon view, `st.iframe` for anything with JavaScript. `st.components.v1.html` is deprecated.
- The project is GPL-3.0-or-later (as is `pyfamsa`). Any vendored or added dependency must be GPL-compatible.

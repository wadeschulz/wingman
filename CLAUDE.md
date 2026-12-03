# CLAUDE.md

## Project

wingman: a Python tool that takes a *D. melanogaster* gene symbol, fetches ortholog CDSs from model organisms (Alliance → Ensembl / NCBI), builds a codon-aware alignment, and shows it in a read-only Streamlit viewer.

`SPEC.md` is the source of truth. Read the relevant section before implementing anything, and update it in the same change when a decision or a verified fact changes.

## Status

Phase 0 in `SPEC.md` section 8 is in progress. `wingman.reference` and `scripts/download_reference.py` exist (reference-file download, with tests). No pipeline code exists yet; the next Phase 0 step is `http.py`. All decisions in section 9 are settled.

The project is named **wingman**. The package will live at `src/wingman/`. The logo SVGs are tracked in `assets/`; `python scripts/generate_logo.py` regenerates them (deterministic output).

## Environment

```
conda env create -f environment.yml
conda activate wingman
```

Reference files (FlyBase symbol tables) are not in the repository. Download them into `data/` once; the script skips files that are already there:

```
python scripts/download_reference.py              # add --orthology for the Alliance bulk file, --update for a newer release
pytest tests/test_reference.py
```

Planned commands, valid once the phases that create them are done:

```
pytest                       # offline; uses tests/fixtures/http as the cache
pytest -m live               # live API contract tests, on demand only
wingman Cdk1 --align msa --html --out out/
streamlit run app/streamlit_app.py
```

## Layout

- `src/wingman/`: the package. `pyproject.toml` is the single dependency list; `environment.yml` installs from it.
- `data/`: generated inputs, outputs, and downloaded reference files (the FlyBase tables, the offline orthology file). Contents are git-ignored; write run outputs here, not in the repository root. Never commit reference files, trimmed or whole; the pipeline and tests read them from here and never download them.
- `scripts/`: thin command-line wrappers around the package (`download_reference.py`) and the standalone `generate_logo.py`.
- `assets/`: tracked logo SVGs for the app and the README.
- `tests/fixtures/`: tracked. `alliance/` and `ensembl/` hold raw API responses from the spec review (see its `README.md`).

## Rules

- **Phase order.** Phases 0–4 and 8 are sequential; do not start one until the previous acceptance check passes. Phases 5–7 are optional.
- **Library first.** All logic lives in the `wingman` package. `cli.py` and `app/streamlit_app.py` stay thin.
- **Two entry points.** `run_pipeline()` covers fetching (stages 1–5). `align()` is separate and re-runs on selection, mode, or pair changes. Never make alignment a pipeline step.
- **No network in tests.** Default tests run with the offline cache and must fail on a cache miss.
- **Outbound requests.** Respect the per-host limits in `SPEC.md` section 2 (FlyBase and NCBI: 3 req/s). Send a generic User-Agent. Never put a name, email, or machine detail in a request unless `NCBI_EMAIL` / `NCBI_API_KEY` are set by the user.
- **Do not trust an empty 200.** Alliance and Ensembl return HTTP 200 with empty bodies for wrong parameters and unknown IDs. Diff requested against returned IDs and record a reason for every miss.
- **Verify before relying on an endpoint.** The first draft of the spec had wrong paths from memory. Anything marked `[unverified]` needs a live check first.

## Facts that are easy to get wrong

- Alliance search needs `category=gene_search_result`; orthologs are at `/api/gene/{curie}/orthologs` with `filter.stringency` and `limit=1000`. IDs must be CURIEs (`FB:FBgn0004110`).
- Test genes: `Cdk1` (FBgn0004106) is the primary one, with exactly one stringent ortholog in each of the seven species. `tin` is the one-to-many case with no yeast ortholog.
- Symbol matching is case-sensitive: `Dl` ≠ `dl`, `h` ≠ `H`.
- Ensembl `/xrefs/symbol`: keep the prefix for HGNC and MGI, strip it for RGD, ZFIN, WB, SGD, Xenbase. `POST /sequence/id` takes at most 50 IDs.
- Genetic code is per sequence (mitochondrial tables 2, 3, 5). Never hard-code table 1.
- Aligner input is the 20 residues plus `X`; never pass `-`, `U`, or an empty sequence to pyfamsa.
- Biopython pairwise: scores are negative, `end_gap_score=0`, take `alignments[0]` and never call `len()` on the result.
- Streamlit: `st.html` for the codon view, `st.iframe` for anything with JavaScript. `st.components.v1.html` is deprecated.
- The project is GPL-3.0-or-later (as is `pyfamsa`). Any vendored or added dependency must be GPL-compatible.

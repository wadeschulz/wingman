<p align="center">
  <img src="assets/logo-lockup.svg" alt="wingman" width="520">
</p>

# wingman

wingman takes a *Drosophila melanogaster* gene (a symbol such as `Cdk1`, an annotation ID, or an FBgn), finds its orthologs in model organisms, fetches their coding sequences, and shows a codon-aware alignment in a read-only Streamlit viewer.

Species in v1: human, mouse, rat, zebrafish, *Xenopus tropicalis*, *C. elegans*, and *S. cerevisiae*.

## Status

Early development. The design is complete and written down in [`SPEC.md`](SPEC.md), which is the source of truth. Phase 0 (verification and groundwork) is done: the HTTP layer with its cache and offline mode, the reference-file downloader, settings loading, and recorded test fixtures. The fetch pipeline, the aligner, the viewer, and the `wingman` command are not implemented yet. The plan is in `SPEC.md` section 8 and the Phase 0 findings are in [`PHASE0.md`](PHASE0.md).

## How it will work

1. Resolve the query to a FlyBase gene ID (FlyBase bulk tables, with Alliance search as a fallback).
2. Get orthologs from the Alliance of Genome Resources.
3. Map each ortholog to an Ensembl gene (NCBI as a fallback) and pick a transcript.
4. Fetch each CDS and run quality checks, using the right genetic code per sequence.
5. Align the proteins (FAMSA for multiple alignment, Biopython for pairwise) and back-translate to codons.
6. Show the result in the viewer, or write FASTA, a manifest, and standalone HTML from the command line.

## Setup

```
conda env create -f environment.yml
conda activate wingman
```

This installs the package in editable mode with its dependencies from `pyproject.toml`. For the exact versions the project was tested with, use `pip install -r requirements.lock` followed by `pip install --no-deps -e .` (pins are for Linux x86-64, Python 3.13). Python 3.11 or later is required; development uses 3.13.

### Reference files

Symbol resolution uses two FlyBase tables (about 12 MB). They are not in the repository. Download them once into `data/`:

```
python scripts/download_reference.py
```

The script skips files that are already there. Options:

| Option | Effect |
|---|---|
| `--update` | Download a newer FlyBase release if there is one |
| `--release fb_2026_03` | Download a specific FlyBase release instead of the current one |
| `--orthology` | Also download the Alliance bulk orthology file, for offline ortholog lookup |
| `--force` | Download again even if the file is present |
| `--dir DIR` | Write somewhere other than `data/` |

### Optional settings

To use NCBI credentials or move the HTTP cache, copy `.env.example` to `.env` and uncomment the lines you need. `.env` is git-ignored, and variables set in your shell take precedence over it.

## Tests

```
pytest
```

Tests never touch the network: they read a recorded cache in `tests/fixtures/http/`. Live API checks will be marked `live` and run only on request with `pytest -m live`.

## Planned usage

These commands describe the design and do not work yet:

```
wingman Cdk1 --align msa --html --out out/
streamlit run app/streamlit_app.py
```

## Repository layout

| Path | Contents |
|---|---|
| `src/wingman/` | The package. All logic lives here |
| `scripts/` | `download_reference.py` and `generate_logo.py` |
| `tests/` | Tests, and saved API responses under `tests/fixtures/` |
| `assets/` | Logo files, regenerated with `python scripts/generate_logo.py` |
| `data/` | Downloaded reference files and run outputs; contents are git-ignored |
| `.env.example` | Template for optional local settings |
| `SPEC.md` | The specification |
| `PHASE0.md` | What was verified before implementation started |
| `TODO.md` | Open items outside the main plan |

## Data sources

wingman reads from the [Alliance of Genome Resources](https://www.alliancegenome.org), [FlyBase](https://flybase.org), [Ensembl](https://rest.ensembl.org), and [NCBI](https://www.ncbi.nlm.nih.gov). Requests are rate-limited per host and carry a generic User-Agent with the tool name and version only. Nothing identifying is sent unless you set `NCBI_EMAIL` or `NCBI_API_KEY` yourself.

## Licence

GPL-3.0-or-later. See [`LICENSE`](LICENSE).

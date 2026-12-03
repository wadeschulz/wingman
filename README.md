<p align="center">
  <img src="assets/logo-lockup.svg" alt="wingman" width="520">
</p>

# wingman

wingman takes a *Drosophila melanogaster* gene (a symbol such as `Cdk1`, an annotation ID, or an FBgn), finds its orthologs in model organisms, fetches their coding sequences, and shows a codon-aware alignment in a read-only Streamlit viewer.

Species in v1: human, mouse, rat, zebrafish, *Xenopus tropicalis*, *C. elegans*, and *S. cerevisiae*.

## Status

Early development. The design is complete and written down in [`SPEC.md`](SPEC.md), which is the source of truth. The fetch pipeline, the aligner, and the codon view work: `wingman` resolves a query, finds its orthologs, writes their CDSs with a manifest and a run log, and can write a codon-aware alignment (multiple or pairwise) as FASTA and as a standalone HTML page. The Streamlit app runs the same steps from a browser and adds an overview, a single-sequence view, and a distance tree. The plan is in `SPEC.md` section 8 and the Phase 0 findings are in [`PHASE0.md`](PHASE0.md).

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

This installs the package in editable mode with its dependencies from `pyproject.toml`. That includes the optional `st-seqviz` (the app's single-sequence viewer; with plain pip it is `pip install -e .[seqviz]`, and the app shows the sequence as text without it). For the exact versions the project was tested with, use `pip install -r requirements.lock` followed by `pip install --no-deps -e .` (pins are for Linux x86-64, Python 3.13). Python 3.11 or later is required; development uses 3.13.

### Reference files

Symbol resolution uses two FlyBase tables (about 12 MB). They are not in the repository. Download them once:

```
python scripts/download_reference.py
```

The script skips files that are already there. Files go to the reference directory, which `wingman` and the app read too: `WINGMAN_REFERENCE_DIR` if it is set, else `./data` if that directory exists (as it does in a checkout), else your per-user data directory. The script prints the directory it uses. For an installed copy without the repository, `python -m wingman.reference` is the same command. Options:

| Option | Effect |
|---|---|
| `--update` | Download a newer FlyBase release if there is one |
| `--release fb_2026_03` | Download a specific FlyBase release instead of the current one |
| `--orthology` | Also download the Alliance bulk orthology file (15 MB), used by `wingman --orthologs file` |
| `--force` | Download again even if the file is present |
| `--dir DIR` | Write to this directory instead |

### Optional settings

To use NCBI credentials, or to move the HTTP cache or the reference directory, copy `.env.example` to `.env` and uncomment the lines you need. `.env` is git-ignored, and variables set in your shell take precedence over it.

## Tests

```
pytest
```

Tests never touch the network: they read a recorded cache in `tests/fixtures/http/`. The whole-pipeline tests also need the FlyBase tables for the release the cache was recorded against: `python scripts/download_reference.py --release fb_2026_03`. Live API checks will be marked `live` and run only on request with `pytest -m live`. `pytest -m emboss` compares the pairwise alignments with EMBOSS needle, column by column; it needs `needle` on the PATH (EMBOSS is not a dependency).

## Usage

```
wingman Cdk1 --out out/
```

This writes three files, named by the FlyBase gene ID:

| File | Contents |
|---|---|
| `FBgn0004106_ortholog_cds.fasta` | The fly CDS and one CDS per ortholog |
| `FBgn0004106_manifest.tsv` | One row per sequence: orthology evidence, IDs, transcript choice, QC flags, status |
| `FBgn0004106_run.log` | Parameters, data releases, and the requests made |

Common options:

| Option | Effect |
|---|---|
| `--species human mouse …` | Limit the ortholog species (`human`, `mouse`, `rat`, `zebrafish`, `xtropicalis`, `worm`, `yeast`) |
| `--stringency all` | Use the Alliance's wider orthology filter instead of `stringent` |
| `--orthologs file` | Take the ortholog list from the Alliance bulk file instead of the API (stringent only; download it first with `python scripts/download_reference.py --orthology`) |
| `--best-only` | Keep only best-scoring orthologs |
| `--all-transcripts` | Every protein-coding transcript, not just the selected one |
| `--no-reference` | Leave out the fly CDS |
| `--align msa` | Also align all sequences (proteins with FAMSA, back-translated to codons) |
| `--align pairwise` | Also align two sequences (Biopython, BLOSUM62): the fly sequence and the first ortholog, or the two named with `--pair SEQID_A SEQID_B` |
| `--html` | With `--align`, also write the alignment as a standalone HTML page (no JavaScript; opens in any browser and prints with blocks kept whole) |
| `--html-scheme`, `--html-compare differences`, `--html-highlight 80`, … | Display options for the page: layout, rows shown, colours, differences from the fly sequence, highlighting of conserved columns (`wingman --help` lists them) |
| `--guide-tree`, `--gap-open`, `--gap-extend` | Aligner settings: the FAMSA guide tree for `msa`; gap penalties for `pairwise` (defaults 10 and 0.5, as in EMBOSS needle) |
| `--batch FILE` | One query per line; writes `batch_summary.tsv` and continues past bad queries |
| `--offline` / `--refresh` | Use only cached responses / ignore the cache |

`--align msa` adds `FBgn0004106_protein_aligned.fasta` and `FBgn0004106_codon_aligned.fasta`; the codon file has three nucleotides per protein column and `---` for a gap, and leaves out the stop codon. `--align pairwise` writes the same two files named `FBgn0004106_{A}_vs_{B}_…` and prints identity, similarity, gaps, and score. Sequence IDs are the first word of each FASTA header (`Dmel_FBtr0080051`, `Hsap_ENST00000395284`). `--html` adds `FBgn0004106_alignment.html`: each sequence as codons with the amino acid beneath, in blocks of 30 codons, with a consensus row, an identity bar, and a tooltip on every codon.

If a symbol has more than one meaning (`Dl`, `h`), `wingman` lists the candidates and exits; run it again with the FBgn you want. Run `wingman --help` for the full list.

### The app

```
streamlit run app/streamlit_app.py
```

Enter a gene in the sidebar, choose the species and the orthology filter, and press **Run**. The *Orthologs* tab lists what was found; tick or untick rows to choose the sequences to align. The *Alignment* tab shows the codon alignment (multiple or pairwise) with display controls; its *View* switch also offers a protein overview with a sequence logo and conservation bars, a single-sequence view of one CDS with its translation, and a quick distance tree (multiple alignment of three or more sequences), which can also set the row order; *Downloads* has the FASTA files, the manifest, and a standalone HTML page of the alignment, and *Run info* has the data releases, QC flags, and the log. If a symbol has more than one meaning, the app lists the candidates to pick from. *Advanced* in the sidebar can ignore the cache for one run, take the ortholog list from the bulk file, or leave out the fly sequence.

The app reads its settings from the environment or `.env` (see `.env.example`): `WINGMAN_OFFLINE=1` uses only cached responses, and `WINGMAN_REFERENCE_DIR` and `WINGMAN_FLYBASE_RELEASE` say where the FlyBase tables are and which release to use.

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

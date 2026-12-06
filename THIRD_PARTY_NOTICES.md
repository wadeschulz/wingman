# Third-party notices

wingman itself is licensed under the GNU General Public License, version 3 or later
(`LICENSE`). It comes with no warranty. This file lists what it is built on and what it
reads. Licences are as declared in each package's metadata for the versions in
`requirements.lock`; `pip show <package>` prints them for an installed copy.

## Vendored in this repository

| Component | Where | Licence |
|---|---|---|
| BioJS MSAViewer, `@jlab-contrib/msa` 1.1.2 | `app/static/msa/msa.js` | Boost Software License 1.0 (`app/static/msa/LICENSE`) |

The bundle is unmodified and carries the notices of the code it includes (for example
html2canvas, MIT) inside the file. `app/static/msa/README.md` records its source and sha256.
It is used only by the app's alignment overview and is not part of the Python package.

## Python packages wingman imports

| Package | Used for | Licence |
|---|---|---|
| [pyfamsa](https://github.com/althonos/pyfamsa/) (bundles FAMSA) | multiple alignment | GPL-3.0-or-later |
| [Biopython](https://biopython.org/) | pairwise alignment, translation tables, substitution matrices, neighbour joining | Biopython License Agreement |
| [NumPy](https://numpy.org) | distances for the tree | BSD-3-Clause, with parts under 0BSD, MIT, Zlib, and CC0-1.0 |
| [pandas](https://pandas.pydata.org) | tables in the app | BSD-3-Clause |
| [httpx](https://github.com/encode/httpx) | HTTP requests | BSD-3-Clause |
| [platformdirs](https://github.com/tox-dev/platformdirs) | cache and data directories | MIT |
| [python-dotenv](https://github.com/theskumar/python-dotenv) | reading `.env` | BSD-3-Clause |
| [Streamlit](https://streamlit.io) | the app | Apache-2.0 |
| [st-seqviz](https://github.com/ghilesmeddour/st-seqviz) (optional; bundles SeqViz) | single-sequence view | MIT |

These are installed from PyPI, not copied here. `requirements.lock` also pins the packages
they depend on, and the development tools pytest and ruff (both MIT). wingman is GPL because
pyfamsa is; every other licence above permits use in a GPL program.

FAMSA and Biopython ask to be cited when results are published:

- Deorowicz S, Debudaj-Grabysz A, Gudyś A (2016). FAMSA: Fast and accurate multiple sequence
  alignment of huge protein families. *Scientific Reports* 6:33964.
- Cock PJA et al. (2009). Biopython: freely available Python tools for computational
  molecular biology and bioinformatics. *Bioinformatics* 25:1422–1423.

## Data

wingman contains no sequence or orthology data. It downloads them when it runs, and its
output files hold data from these sources; the manifest and the run log record the release of
each. Their terms apply to what you do with the output, and each asks to be cited.

| Source | What wingman takes from it | Terms |
|---|---|---|
| [Alliance of Genome Resources](https://www.alliancegenome.org) | orthology, gene records | <https://www.alliancegenome.org/privacy-warranty-licensing> |
| [FlyBase](https://flybase.org) | gene symbols and IDs, *D. melanogaster* CDSs | "FlyBase Licenses and Availability" in <https://wiki.flybase.org/wiki/FlyBase:About> |
| [Ensembl](https://www.ensembl.org) and Ensembl Genomes | transcripts, CDSs, proteins | <https://www.ensembl.org/info/about/legal/disclaimer.html> |
| [NCBI](https://www.ncbi.nlm.nih.gov) (Gene, RefSeq) | transcripts and CDSs where Ensembl has none | <https://www.ncbi.nlm.nih.gov/home/about/policies/> |

Read each source's page for its current terms; they are not restated here. The recorded
responses in `tests/fixtures/` are small excerpts of the same data, kept so that the tests run
without the network. The FlyBase tables and the Alliance orthology file are downloaded by the
user and are never part of this repository.

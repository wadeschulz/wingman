# TODO

Open items outside the phase plan in `SPEC.md` section 8.

## Logos

- [ ] Upload `assets/social-preview.png` in the GitHub repository settings (manual step).

## Decisions wanted

- [ ] Codon tooltips: about 50 of the 115–140 bytes per cell are the species, gene, and transcript repeated on every cell. Dropping them from every cell tooltip would cut the HTML by another 35–45%; dropping them from gap cells only helps most where it matters, since alignments near the 50,000-cell limit are mostly gaps. They stay on the row's name either way. This changes what `SPEC.md` section 5 says a tooltip contains.
- [ ] NCBI transcript order is MANE Select, `NM_` before `XM_`, longest CDS, lowest accession (as `SPEC.md` stage 4 says). Confirm that `NM_` should beat a longer `XM_`.

## Pipeline

- [ ] Partial CDSs from Ensembl: no REST endpoint exposes `cds_start_NF` / `cds_end_NF` (checked `/lookup` and `/overlap`), so a truncated Ensembl transcript is still caught only indirectly (`nonstandard_start`, `no_terminal_stop`, `leftover_bases`). A proper flag needs another source, such as the GENCODE GTF. This only matters with `--all-transcripts`.
- [ ] A fully offline run for an uncached gene is not possible: `--orthologs file` supplies the ortholog list, but stages 3–5 still need the Alliance gene records and Ensembl.
- [ ] The bulk orthology file has no pinned release, so there is no real-file test (it would break whenever the file or the recorded API cache moved); tests use a synthetic file in the real format.
- [ ] A second page of 1000 orthologs has no real case (no fly gene has that many); paging is tested on real pages of 3.
- [ ] When two Alliance genes map to one transcript, the first in ortholog order keeps the sequence. For `RpS30`, rat LOC102548890 sorts before the real gene Fau, so Fau becomes the `same_transcript_as` row. Consider preferring the gene with the better evidence or a non-`LOC` symbol.
- [ ] Progress is per stage only (0/n, then n/n), so the app's counter does not move during a stage. Per-gene callbacks in idmap, transcripts, and cds would fix it.
- [ ] A live `wg` run took about 51 s for seven genes on an empty cache; where the time goes has not been looked at.
- [ ] Zebrafish mitochondrial genes cannot use the NCBI route: their Alliance records have no `NCBI_Gene` cross-reference.

## Alignment

- [ ] The low-identity and low-coverage warnings together miss about 7% of unrelated pairs (over half of one sequence aligned at 30–35% identity). A score-based rule would catch them but overlaps `--stringency all` orthologs.

## Viewer

- [ ] By eye, once: hover a codon and a `QC` badge on `wingman Cdk1 --align msa --html` and see the tooltip bubble (the text and the hover target were confirmed in headless Firefox; the bubble cannot be captured there). Print the page from Chrome or Safari (only Firefox was checked).
- [ ] Printing: a block taller than a page (about 70 rows) cannot be kept whole and leaves the first page nearly empty; the scroll layout clips when printed.

## App

- [ ] Overview: FlyBase domain features (`/domain/{FBpp}`) on the fly row were not attempted (the optional check of the Phase 5 spike).
- [ ] By eye, once: the tree's hover tooltips and the SeqViz view in Chrome or Safari (only headless Firefox was checked).
- [ ] The tree and the overview are app-only; the CLI does not write them.
- [ ] The Advanced expander closes itself after a run in which a sidebar element appears or disappears above it. Cosmetic.
- [ ] The bulk-file option and the result caption for a picked ambiguous gene were exercised in `AppTest` only (synthetic file, stubbed pipeline), not in a browser.

## Deferred

- [ ] Rate limits: the Ensembl 15 req/s ceiling and the NCBI 10 req/s limit with a key are from documentation and untested (`SPEC.md` section 2). Revisit only if requests are rejected.
- [ ] A real download from a versioned FlyBase folder (`--release`) is covered by mocked tests only.

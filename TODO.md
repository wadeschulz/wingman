# TODO

Open items outside the phase plan in `SPEC.md` section 8.

## Logos

- [ ] Upload `assets/social-preview.png` in the GitHub repository settings (manual step).

## Pipeline gaps left by Phase 1

- [ ] Partial CDSs: Ensembl does not N-pad and the lookup record has no partial-CDS flag, so a truncated transcript is only caught indirectly (`nonstandard_start`, `no_terminal_stop`, `leftover_bases`). This only matters with `--all-transcripts`. A proper flag needs another Ensembl endpoint.
- [ ] NCBI transcript choice: MANE Select and longest-CDS preferences are not implemented (`NM_` before `XM_`, then lowest accession). The NCBI partial-CDS header parsing is from memory and untested against a real partial record.
- [ ] A fully offline run for an uncached gene is not possible: `--orthologs file` supplies the ortholog list, but stages 3–5 still need the Alliance gene records and Ensembl.
- [ ] The bulk orthology file has no pinned release and no real-file test; tests use a synthetic file in the real format. The file and API were compared by hand for the four test genes (identical).
- [ ] The NCBI route always uses genetic code 1; a mitochondrial gene fetched through NCBI would be mistranslated. No such case has been seen.
- [ ] Untested against real data, mocks only: two Alliance genes mapping to one transcript (`same_transcript_as`), ortholog paging, the primary-chromosome tie-break, an unknown gene's Alliance response, the Alliance search fallback for an FBgn.
- [ ] `--reference-dir` defaults to `./data`, which only suits running from a checkout. Decide a default location for an installed copy.

## Alignment gaps left by Phase 2

- [ ] The low-identity warning uses identity over aligned columns, as the spec says. With free end gaps, two unrelated proteins can overlap on a few columns and stay above 30% (fly Cdk1 vs human MT-CO1: 3 aligned columns, 33%), so nothing warns. Consider a second warning on low coverage of either sequence.
- [ ] `AlignParams` (gap scores, guide tree) can be set from the library only; the CLI always uses the defaults.

## Viewer checks left by Phase 3

- [ ] Manual checklist items that need a person at a browser, on `wingman Cdk1 --align msa --html`: hovering a codon shows its tooltip; hovering a `QC` badge lists the flags; printing the page keeps blocks whole. In the app: the light panel reads well on a dark page. (The name column staying put while scrolling was confirmed in Phase 4.)
- [ ] HTML size: about 170 bytes per codon cell, so the 50,000-cell scroll limit is about 8.5 MB sent to the browser on every display change. If the app feels slow, shorten the per-cell tooltip or lower the limit.
- [ ] The CLI `--html` page always uses the default display options (wrapped, Clustal-like colours, all residues); the other options are reachable from the library and, later, the app.
- [ ] The EMBOSS needle comparison was run by hand (identical alignments); it is not automated because EMBOSS is not a dependency.

## App gaps left by Phase 4

- [ ] The app has only been run offline on the recorded cache. Do one live run from the browser (`streamlit run app/streamlit_app.py`, any gene) and watch the progress messages.
- [ ] No refresh control: the app cannot ignore the cache the way `--refresh` does, and it cannot use the bulk orthology file (`--orthologs file`) or leave out the fly reference.
- [ ] The logo in the sidebar is small at Streamlit's default size; try `st.logo(size="large")`.
- [ ] A candidate picked for an ambiguous query replaces the typed text with its FBgn; the original text is not kept.
- [ ] The Alignment tab has no sub-tabs yet; they come with the optional views (Phases 5–7).

## Deferred

- [ ] Rate limits: the Ensembl 15 req/s ceiling and the NCBI 10 req/s limit with a key are from documentation and untested (`SPEC.md` section 2). Revisit only if requests are rejected.
- [ ] A real download from a versioned FlyBase folder (`--release`) is covered by mocked tests only.

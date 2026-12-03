# TODO

Open items outside the phase plan in `SPEC.md` section 8.

## Logos

- [ ] Upload `assets/social-preview.png` in the GitHub repository settings (manual step).
- [ ] Phase 4: wire the logos into the app as described in `SPEC.md` section 5 (Branding).

## Pipeline gaps left by Phase 1

- [ ] Partial CDSs: Ensembl does not N-pad and the lookup record has no partial-CDS flag, so a truncated transcript is only caught indirectly (`nonstandard_start`, `no_terminal_stop`, `leftover_bases`). This only matters with `--all-transcripts`. A proper flag needs another Ensembl endpoint.
- [ ] NCBI transcript choice: MANE Select and longest-CDS preferences are not implemented (`NM_` before `XM_`, then lowest accession). The NCBI partial-CDS header parsing is from memory and untested against a real partial record.
- [ ] Offline orthologs from the Alliance bulk file (`SPEC.md` stage 2) are not implemented: `download_reference.py --orthology` fetches the file, but nothing reads it. Offline runs work only for genes already in the HTTP cache.
- [ ] The NCBI route always uses genetic code 1; a mitochondrial gene fetched through NCBI would be mistranslated. No such case has been seen.
- [ ] Untested against real data, mocks only: two Alliance genes mapping to one transcript (`same_transcript_as`), ortholog paging, the primary-chromosome tie-break, an unknown gene's Alliance response, the Alliance search fallback for an FBgn.
- [ ] `--reference-dir` defaults to `./data`, which only suits running from a checkout. Decide a default location for an installed copy.

## Deferred

- [ ] Rate limits: the Ensembl 15 req/s ceiling and the NCBI 10 req/s limit with a key are from documentation and untested (`SPEC.md` section 2). Revisit only if requests are rejected.
- [ ] The live `--orthology` download and a real download from a versioned FlyBase folder are covered by mocked tests only.

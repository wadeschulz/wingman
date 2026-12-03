# TODO

Open items outside the phase plan in `SPEC.md` section 8.

## Logos

- [ ] Upload `assets/social-preview.png` in the GitHub repository settings (manual step).
- [ ] Phase 4: wire the logos into the app as described in `SPEC.md` section 5 (Branding).

## Split testing for the FlyBase tables

Decided in `SPEC.md` sections 7 and 9; to implement with `resolve.py` in Phase 1:

- [ ] A `tests/conftest.py` fixture that writes synthetic annotation and synonym tables in the real format (`##` header lines, gzip, versioned filenames) to `tmp_path`, with rows for `Cdk1`, `tin`, `mt:CoI`, and the `Dl`/`dl` and `h`/`hry`/`H` collision sets.
- [ ] `FLYBASE_RELEASE = "fb_2026_03"` is already in `tests/conftest.py`. Whole-pipeline tests call `flybase_tables(data_dir, FLYBASE_RELEASE)` and fail with the `ReferenceMissing` message when that release is absent. They must not download and must not skip.
- [ ] When whole-pipeline tests exist, say in the README that the full `pytest` run needs `python scripts/download_reference.py --release fb_2026_03` once.

## Deferred

- [ ] Rate limits: the Ensembl 15 req/s ceiling and the NCBI 10 req/s limit with a key are from documentation and untested (`SPEC.md` section 2). Revisit only if requests are rejected.

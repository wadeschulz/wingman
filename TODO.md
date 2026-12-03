# TODO

## Logos

`scripts/generate_logo.py` now writes the four SVGs to `assets/` (tracked). Remaining:

- [ ] Social preview: GitHub only accepts PNG or JPG. Convert `assets/social-preview.svg` to a 1280×640 PNG (no SVG converter is installed on the development machine) and upload it in the repository settings.
- [ ] Phase 4: wire the logos into the app as described in `SPEC.md` section 5 (Branding).
- [ ] The wordmark is SVG text with a font fallback list, so it renders in whatever font the viewer has. Convert it to outlines if the lockup must look the same everywhere.

## Split testing for the FlyBase tables

Decided in `SPEC.md` sections 7 and 9; to implement with `resolve.py` in Phase 1:

- [ ] A `tests/conftest.py` fixture that writes synthetic annotation and synonym tables in the real format (`##` header lines, gzip, versioned filenames) to `tmp_path`, with rows for `Cdk1`, `tin`, `mt:CoI`, and the `Dl`/`dl` and `h`/`hry`/`H` collision sets.
- [ ] Whole-pipeline tests take the reference directory from `data/` and fail with the `ReferenceMissing` message when the tables are absent. They must not download and must not skip.
- [ ] The README already tells users to run `python scripts/download_reference.py` once; when whole-pipeline tests exist, say there that the full `pytest` run needs it.
- [ ] Open question: the real tables follow the current FlyBase release, so a whole-pipeline test can change when FlyBase updates. Decide whether to pin the release the tests expect (the download script would need a `--release` option).

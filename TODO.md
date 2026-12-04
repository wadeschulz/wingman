# TODO

Open items outside the phase plan in `SPEC.md` section 8. Every phase is complete; the items that were listed here were gone through one by one on 2026-12-03 and 2026-12-04, and the decisions are in `SPEC.md`.

## By eye, once

Only headless Firefox was used for the browser checks, and it cannot show a tooltip bubble.

- [ ] Codon view: hover a codon and a `QC` badge on `wingman Cdk1 --align msa --html` and see the tooltip bubble (its text and hover target are tested).
- [ ] Print that page from Chrome or Safari (Firefox was checked).
- [ ] App: the tree's hover tooltips, and the single-sequence (SeqViz) view, in Chrome or Safari.

## Deferred

- [ ] Rate limits: the Ensembl 15 req/s ceiling and the NCBI 10 req/s limit with a key are from documentation and untested (`SPEC.md` section 2). Revisit only if requests are rejected.

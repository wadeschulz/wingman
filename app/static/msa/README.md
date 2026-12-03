# Vendored MSAViewer

The BioJS MSAViewer, from the maintained fork `@jlab-contrib/msa` version 1.1.2
(<https://github.com/jupyterlab-contrib/msa>), used by the alignment overview in the app
(`wingman.viewer.msa_overview`). The upstream `wilzbach/msa` is archived.

| File | sha256 |
|---|---|
| `msa.js` | `408ecfbf0ff2a852b98849b2ec56a38c13b8c5d3fedd6d47d7e024045b324257` |
| `LICENSE` | `c9bff75738922193e67fa726fa225535870d2aa1059f91452c411736284ad566` |

- Source: `https://registry.npmjs.org/@jlab-contrib/msa/-/msa-1.1.2.tgz`
  (npm shasum `ec754bd5d40ab4be3ab036a7bbc0b777e23cd045`); `msa.js` is `package/dist/msa.js`
  and `LICENSE` is `package/LICENSE`, both unmodified.
- Licence: Boost Software License 1.0, which is compatible with wingman's GPL-3.0-or-later.
  The bundle also contains third-party code under its own permissive licences (for example
  html2canvas, MIT); their notices are inside `msa.js`.
- The file is served by Streamlit static serving (`.streamlit/config.toml`,
  `enableStaticServing`) at `/app/static/msa/msa.js`. It makes no network requests.
- To update: download the new tarball, replace both files, and update the hashes here;
  `tests/test_msa_overview.py` checks them.

# TODO

## Logo script output location

`src/generate_logo.py` writes its four SVGs (`logo-icon.svg`, `logo-icon-transparent.svg`, `logo-lockup.svg`, `social-preview.svg`) into whatever directory it is run from, and it runs on import because the writes are at module level.

Update it to fit the repository structure:

- [ ] Choose where the logo files live (for example `assets/`) and write there by default, resolved relative to the repository root and not the current directory.
- [ ] Move the file writes into a `main()` under `if __name__ == "__main__":`, with an optional output-directory argument.
- [ ] Decide whether the script stays at `src/generate_logo.py` or moves (for example to `scripts/`), since `src/` is the package root in `pyproject.toml`.
- [ ] Record the chosen location in `SPEC.md` section 6 and `CLAUDE.md`, and reference the logo from the README and the Streamlit app if wanted.

"""Licence notices (Phase 8): the files, and the places the program states its licence."""

import re
import tomllib
from pathlib import Path

import pytest

import wingman
from test_align import run
from wingman import cli, summary
from wingman.align import align
from wingman.viewer import render_document
from wingman.viewer.render import CREDIT

ROOT = Path(__file__).resolve().parents[1]
PROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
NOTICES = (ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")


def test_project_metadata_names_the_licence_files():
    assert PROJECT["license"] == wingman.__license__ == "GPL-3.0-or-later"
    assert PROJECT["version"] == wingman.__version__
    for name in PROJECT["license-files"]:
        assert (ROOT / name).is_file()
    assert "GNU GENERAL PUBLIC LICENSE" in (ROOT / "LICENSE").read_text(encoding="utf-8")


def test_every_runtime_dependency_and_vendored_file_has_a_notice():
    requirements = [*PROJECT["dependencies"],
                    *PROJECT["optional-dependencies"]["seqviz"]]
    names = [re.split(r"[<>=!~ \[]", requirement, maxsplit=1)[0] for requirement in requirements]
    assert len(names) >= 8
    lowered = NOTICES.lower()
    for name in names:
        assert f"[{name.lower()}]" in lowered, f"{name} is not in THIRD_PARTY_NOTICES.md"
    assert "app/static/msa/msa.js" in NOTICES and "Boost Software License 1.0" in NOTICES
    assert (ROOT / "app" / "static" / "msa" / "LICENSE").is_file()
    for source in ("Alliance of Genome Resources", "FlyBase", "Ensembl", "NCBI"):
        assert source in NOTICES


def test_source_files_carry_the_spdx_line():
    files = [*(ROOT / "src" / "wingman").rglob("*.py"), ROOT / "app" / "streamlit_app.py",
             *(ROOT / "scripts").glob("*.py")]
    assert len(files) > 30
    for path in files:
        head = path.read_text(encoding="utf-8").splitlines()[:2]
        assert "# SPDX-License-Identifier: GPL-3.0-or-later" in head, path


def test_the_program_states_its_licence(capsys):
    with pytest.raises(SystemExit) as stop:
        cli.main(["--version"])
    assert stop.value.code == 0
    out = capsys.readouterr().out
    assert out.startswith(f"wingman {wingman.__version__} (licence GPL-3.0-or-later; no warranty")
    assert "GPL-3.0-or-later" in summary.ABOUT and "no warranty" in summary.ABOUT
    page = render_document(align(run("Cdk1").records, "msa"))
    assert f'<p class="wm-credit">{CREDIT}</p></body>' in page
    assert wingman.__version__ in CREDIT and "Alliance" in CREDIT

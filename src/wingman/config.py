# SPDX-License-Identifier: GPL-3.0-or-later
"""Settings from the environment, with optional defaults from a ``.env`` file.

The library reads ``os.environ`` only. Entry points (the CLI, the Streamlit
app, scripts) call ``load_env()`` once at start-up. See ``.env.example``.
"""

from __future__ import annotations

import os
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from dotenv import find_dotenv, load_dotenv

from wingman.models import PipelineOptions
from wingman.species import BY_TOKEN


def load_env(path: Path | None = None) -> Path | None:
    """Load ``.env`` without overriding variables that are already set.

    With no ``path``, looks in the current directory and then its parents.
    Returns the file that was loaded, or None if there is none.
    """
    found = str(path) if path is not None else find_dotenv(usecwd=True)
    if not found or not Path(found).is_file():
        return None
    load_dotenv(found, override=False)
    return Path(found)


_TRUE = {"1", "true", "yes", "on"}


@dataclass(frozen=True)
class AppSettings:
    """Run settings the Streamlit app takes from the environment (it has no flags)."""

    offline: bool = False  # WINGMAN_OFFLINE: use only cached responses
    reference_dir: Path | None = None  # WINGMAN_REFERENCE_DIR; None: see reference.resolve_reference_dir
    flybase_release: str | None = None  # WINGMAN_FLYBASE_RELEASE; None means the newest


def app_settings() -> AppSettings:
    """The app's settings from ``WINGMAN_OFFLINE``, ``WINGMAN_REFERENCE_DIR`` and
    ``WINGMAN_FLYBASE_RELEASE``. Unset or empty variables give the defaults."""
    directory = os.environ.get("WINGMAN_REFERENCE_DIR", "").strip()
    return AppSettings(
        offline=os.environ.get("WINGMAN_OFFLINE", "").strip().lower() in _TRUE,
        reference_dir=Path(directory) if directory else None,
        flybase_release=os.environ.get("WINGMAN_FLYBASE_RELEASE", "").strip() or None,
    )


def pipeline_options(settings: AppSettings, *, species: Iterable[str],
                     stringency: str = "stringent", best_only: bool = False,
                     all_transcripts: bool = False, refresh: bool = False,
                     orthologs_file: bool = False, reference: bool = True) -> PipelineOptions:
    """The ``PipelineOptions`` for one run of the app: its form values plus ``settings``.

    ``species`` are species tokens. ``refresh`` is dropped when the app is offline (there
    is nothing to fetch again). ``orthologs_file`` takes the ortholog list from the bulk
    orthology file in the reference directory.
    """
    return PipelineOptions(
        species=tuple(BY_TOKEN[token] for token in species),
        stringency=stringency,
        orthology_source="file" if orthologs_file else "api",
        best_only=best_only,
        all_transcripts=all_transcripts,
        reference=reference,
        reference_dir=settings.reference_dir,
        flybase_release=settings.flybase_release,
        refresh=refresh and not settings.offline,
        offline=settings.offline,
    )

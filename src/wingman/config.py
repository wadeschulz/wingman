"""Settings from the environment, with optional defaults from a ``.env`` file.

The library reads ``os.environ`` only. Entry points (the CLI, the Streamlit
app, scripts) call ``load_env()`` once at start-up. See ``.env.example``.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from dotenv import find_dotenv, load_dotenv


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
    reference_dir: Path | None = None  # WINGMAN_REFERENCE_DIR; None means ./data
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

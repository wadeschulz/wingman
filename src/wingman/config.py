"""Settings from the environment, with optional defaults from a ``.env`` file.

The library reads ``os.environ`` only. Entry points (the CLI, the Streamlit
app, scripts) call ``load_env()`` once at start-up. See ``.env.example``.
"""

from __future__ import annotations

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

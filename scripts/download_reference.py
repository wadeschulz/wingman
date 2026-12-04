# SPDX-License-Identifier: GPL-3.0-or-later
"""Download the reference files wingman needs (skips files already present).

The destination is ``--dir``, else ``WINGMAN_REFERENCE_DIR``, else ``./data`` if it
exists, else the per-user data directory: the same rule the pipeline reads by.

    python scripts/download_reference.py               # FlyBase symbol tables
    python scripts/download_reference.py --orthology   # also the Alliance orthology file
    python scripts/download_reference.py --update      # fetch a newer release if there is one
    python scripts/download_reference.py --release fb_2026_03   # a specific FlyBase release

``python -m wingman.reference`` is the same command for an installed copy.
"""

from __future__ import annotations

import sys

from wingman.reference import main

if __name__ == "__main__":
    sys.exit(main())

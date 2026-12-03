"""Download the reference files wingman needs into data/ (skips files already present).

    python scripts/download_reference.py               # FlyBase symbol tables
    python scripts/download_reference.py --orthology   # also the Alliance orthology file
    python scripts/download_reference.py --update      # fetch a newer release if there is one
    python scripts/download_reference.py --release fb_2026_03   # a specific FlyBase release
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from wingman.reference import ReferenceError, ensure_reference

DEFAULT_DIR = Path(__file__).resolve().parents[1] / "data"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dir", type=Path, default=DEFAULT_DIR, help="destination (default: data/)")
    parser.add_argument("--orthology", action="store_true",
                        help="also download the Alliance bulk orthology file (offline ortholog lookup)")
    parser.add_argument("--release", metavar="fb_YYYY_MM",
                        help="FlyBase release to fetch instead of the current one")
    parser.add_argument("--update", action="store_true",
                        help="check for a newer release and download it if there is one")
    parser.add_argument("--force", action="store_true", help="download again even if present")
    args = parser.parse_args(argv)
    if args.release and args.update:
        parser.error("--release and --update cannot be combined")

    try:
        files = ensure_reference(args.dir, orthology=args.orthology, release=args.release,
                                 update=args.update,
                                 force=args.force, on_progress=print)
    except ReferenceError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    for f in files:
        print(f"{'downloaded' if f.downloaded else 'kept':<10} {f.path}  release={f.release}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

# SPDX-License-Identifier: GPL-3.0-or-later
"""Reference files: the FlyBase bulk tables and the Alliance orthology file.

These are downloaded on demand into a reference directory and are never
committed. The directory is ``resolve_reference_dir()``: an explicit path, then
``WINGMAN_REFERENCE_DIR``, then ``./data`` if it exists (a repository checkout),
then the per-user data directory. See SPEC.md section 3, stages 1 and 2.

    python -m wingman.reference [--dir DIR] [--orthology] [--update | --release fb_YYYY_MM]

downloads them; ``scripts/download_reference.py`` is the same command.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import re
import sys
import time
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import httpx
import platformdirs

from wingman import __version__

FLYBASE_RELEASES = "https://s3ftp.flybase.org/releases"
RELEASE_TAG = re.compile(r"fb_(\d{4})_(\d{2})")
ALLIANCE_FMS_URL = "https://fms.alliancegenome.org/api/datafile/by/ORTHOLOGY-ALLIANCE?latest=true"

# name -> (directory under FLYBASE_BASE, filename pattern with the release as group 1)
FLYBASE_TABLES: dict[str, tuple[str, re.Pattern[str]]] = {
    "fbgn_annotation": ("genes", re.compile(r"fbgn_annotation_ID_(fb_\d{4}_\d{2})\.tsv\.gz")),
    "fb_synonym": ("synonyms", re.compile(r"fb_synonym_(fb_\d{4}_\d{2})\.tsv\.gz")),
}
ORTHOLOGY_PATTERN = re.compile(r"ORTHOLOGY-ALLIANCE_COMBINED.*\.tsv\.gz")

REFERENCE_DIR_ENV = "WINGMAN_REFERENCE_DIR"
CHECKOUT_DIR = Path("data")  # relative to the working directory

MIN_INTERVAL = 0.34  # seconds between requests: FlyBase documents 3 req/s
GZIP_MAGIC = b"\x1f\x8b"

Progress = Callable[[str], None]


class ReferenceError(Exception):
    """A reference file could not be listed, downloaded, or validated."""


class ReferenceMissing(ReferenceError):
    """A reference file is not in the reference directory."""


@contextmanager
def reading(path: Path) -> Iterator[None]:
    """Turn a failure to read ``path`` (truncated, not gzip, not UTF-8) into ``ReferenceError``."""
    try:
        yield
    except (OSError, EOFError, UnicodeDecodeError) as e:
        raise ReferenceError(
            f"{path.name} in {path.parent} cannot be read ({e}). Download it again: "
            f"python scripts/download_reference.py --force --dir {path.parent}") from e


@dataclass(frozen=True)
class ReferenceFile:
    name: str  # "fbgn_annotation", "fb_synonym", or "orthology"
    path: Path
    release: str | None  # FlyBase "fb_2026_03" or Alliance "9.0.0"
    downloaded: bool  # False when an existing local copy was kept


def resolve_reference_dir(directory: str | os.PathLike[str] | None = None) -> Path:
    """Where the reference files are read from and downloaded to.

    ``directory`` if given, then ``WINGMAN_REFERENCE_DIR``, then ``./data`` if
    that directory exists (running from a checkout), then the per-user data
    directory. The pipeline, the CLI, the app and the download command all use
    this rule, so a download always lands where the next run looks.
    """
    if directory is not None:
        return Path(directory)
    if env := os.environ.get(REFERENCE_DIR_ENV, "").strip():
        return Path(env)
    if CHECKOUT_DIR.is_dir():
        return CHECKOUT_DIR
    return Path(platformdirs.user_data_dir("wingman"))


def find_local(
    directory: Path, pattern: re.Pattern[str], release: str | None = None
) -> Path | None:
    """The newest file in ``directory`` whose whole name matches ``pattern``.

    With ``release`` (``fb_2026_03``), only a file of that release counts.
    """
    if not directory.is_dir():
        return None
    matches = sorted(
        p for p in directory.iterdir()
        if (m := pattern.fullmatch(p.name)) and (release is None or m.group(1) == release)
    )
    return matches[-1] if matches else None


def flybase_tables(directory: Path, release: str | None = None) -> dict[str, Path]:
    """Local paths of the FlyBase tables; raises ``ReferenceMissing`` if one is absent.

    With ``release``, the tables of exactly that release are required.
    """
    found: dict[str, Path] = {}
    for name, (_, pattern) in FLYBASE_TABLES.items():
        path = find_local(directory, pattern, release)
        if path is None:
            what = f"FlyBase table '{name}'" + (f" for release {release}" if release else "")
            flag = f" --release {release}" if release else ""
            raise ReferenceMissing(
                f"{what} not found in {directory}. "
                f"Run: python scripts/download_reference.py{flag}{_dir_flag(directory)}"
            )
        found[name] = path
    return found


def _dir_flag(directory: Path) -> str:
    """`` --dir DIR`` for the download command, unless it would pick ``directory`` itself."""
    return "" if Path(directory) == resolve_reference_dir() else f" --dir {directory}"


def orthology_file(directory: Path) -> Path:
    """Local path of the Alliance bulk orthology file; raises ``ReferenceMissing`` if absent."""
    path = find_local(directory, ORTHOLOGY_PATTERN)
    if path is None:
        raise ReferenceMissing(
            f"Alliance orthology file not found in {directory}. "
            f"Run: python scripts/download_reference.py --orthology{_dir_flag(directory)}"
        )
    return path


def _flybase_dir(release: str | None, subdir: str) -> str:
    """Listing URL for a table directory: ``current``, or a release such as ``fb_2026_03``."""
    if release is None:
        folder = "current"
    else:
        m = RELEASE_TAG.fullmatch(release)
        if m is None:
            raise ReferenceError(f"release must look like fb_2026_03, got {release!r}")
        folder = f"FB{m.group(1)}_{m.group(2)}"
    return f"{FLYBASE_RELEASES}/{folder}/precomputed_files/{subdir}/"


def _release(pattern: re.Pattern[str], filename: str) -> str | None:
    m = pattern.fullmatch(filename)
    return m.group(1) if m and m.groups() else None


class _Fetcher:
    """Sequential requests with a minimum interval and a generic User-Agent."""

    def __init__(self, client: httpx.Client | None, min_interval: float) -> None:
        self._own = client is None
        self.client = client or httpx.Client(
            headers={"User-Agent": f"wingman/{__version__}"},
            timeout=httpx.Timeout(30.0, read=120.0),
            follow_redirects=True,
        )
        self._min_interval = min_interval
        self._last = 0.0

    def close(self) -> None:
        if self._own:
            self.client.close()

    def _wait(self) -> None:
        delay = self._last + self._min_interval - time.monotonic()
        if delay > 0:
            time.sleep(delay)
        self._last = time.monotonic()

    def get(self, url: str) -> httpx.Response:
        self._wait()
        try:
            r = self.client.get(url)
            r.raise_for_status()
        except httpx.HTTPError as e:
            raise ReferenceError(f"request failed: {url}: {e}") from e
        return r

    def download(self, url: str, dest: Path, md5: str | None = None) -> None:
        """Stream ``url`` to ``dest`` atomically, checking that it is gzip.

        ``md5`` is the checksum of the decompressed content, which is what the
        Alliance file service reports.
        """
        self._wait()
        part = dest.with_name(dest.name + ".part")
        try:
            with self.client.stream("GET", url) as r:
                r.raise_for_status()
                with part.open("wb") as fh:
                    first = True
                    for chunk in r.iter_bytes():
                        # S3 error pages are HTML and can come back with a 200.
                        if first and not chunk.startswith(GZIP_MAGIC):
                            raise ReferenceError(f"not a gzip file: {url}")
                        first = False
                        fh.write(chunk)
                    if first:
                        raise ReferenceError(f"empty response: {url}")
            if md5 and _md5_of_gzip(part) != md5:
                raise ReferenceError(f"md5 mismatch for {url}")
            part.replace(dest)
        except httpx.HTTPError as e:
            raise ReferenceError(f"download failed: {url}: {e}") from e
        finally:
            part.unlink(missing_ok=True)


def _md5_of_gzip(path: Path) -> str:
    """md5 of a gzip file's decompressed content."""
    digest = hashlib.md5()
    try:
        with gzip.open(path, "rb") as fh:
            while chunk := fh.read(1 << 20):
                digest.update(chunk)
    except (OSError, EOFError) as e:
        raise ReferenceError(f"not a readable gzip file: {path.name}") from e
    return digest.hexdigest()


def _remote_flybase(
    fetcher: _Fetcher, subdir: str, pattern: re.Pattern[str], release: str | None
) -> tuple[str, str]:
    """(filename, url) of the versioned table in a release's directory listing."""
    listing_url = _flybase_dir(release, subdir)
    names = sorted({m.group(0) for m in pattern.finditer(fetcher.get(listing_url).text)})
    if not names:
        raise ReferenceError(f"no file matching {pattern.pattern} in {listing_url}")
    return names[-1], listing_url + names[-1]


def _remote_orthology(fetcher: _Fetcher) -> tuple[str, str, str | None, str | None]:
    """(filename, url, md5, release) of the latest Alliance orthology file."""
    try:
        entry = fetcher.get(ALLIANCE_FMS_URL).json()[0]
        url = entry["s3Url"]
        s3_path = entry["s3Path"]
    except (ValueError, LookupError, TypeError) as e:
        raise ReferenceError(f"unexpected response from {ALLIANCE_FMS_URL}") from e
    return s3_path.rsplit("/", 1)[-1], url, entry.get("md5Sum"), s3_path.split("/", 1)[0]


def ensure_reference(
    directory: Path,
    *,
    orthology: bool = False,
    release: str | None = None,
    update: bool = False,
    force: bool = False,
    client: httpx.Client | None = None,
    min_interval: float = MIN_INTERVAL,
    on_progress: Progress | None = None,
) -> list[ReferenceFile]:
    """Download the reference files that are missing from ``directory``.

    A file that is already present is kept and no request is made for it.
    ``update`` checks the remote for a newer release and downloads it if there
    is one. ``force`` downloads again regardless. ``release`` (``fb_2026_03``)
    asks for the FlyBase tables of that release instead of the current one; it
    cannot be combined with ``update``. ``orthology`` also fetches
    the Alliance bulk orthology file, which is only needed for offline
    ortholog lookup.
    """
    if release is not None and update:
        raise ReferenceError("release and update cannot be combined")
    say = on_progress or (lambda _msg: None)
    directory.mkdir(parents=True, exist_ok=True)
    fetcher = _Fetcher(client, min_interval)
    results: list[ReferenceFile] = []

    def ensure(
        name: str, pattern: re.Pattern[str], remote: Callable[[], tuple], rel: str | None = None
    ) -> None:
        local = find_local(directory, pattern, rel)
        if local is not None and not (update or force):
            say(f"{name}: present ({local.name})")
            results.append(ReferenceFile(name, local, _release(pattern, local.name), False))
            return
        filename, url, *extra = remote()
        md5 = extra[0] if extra else None
        release = extra[1] if len(extra) > 1 else _release(pattern, filename)
        dest = directory / filename
        if dest.exists() and not force:
            say(f"{name}: up to date ({filename})")
            results.append(ReferenceFile(name, dest, release, False))
            return
        say(f"{name}: downloading {url}")
        fetcher.download(url, dest, md5)
        results.append(ReferenceFile(name, dest, release, True))

    try:
        for name, (subdir, pattern) in FLYBASE_TABLES.items():
            ensure(name, pattern,
                   lambda s=subdir, p=pattern: _remote_flybase(fetcher, s, p, release), release)
        if orthology:
            ensure("orthology", ORTHOLOGY_PATTERN, lambda: _remote_orthology(fetcher))
    finally:
        fetcher.close()
    return results


def main(argv: list[str] | None = None) -> int:
    """The download command (``python -m wingman.reference``, ``scripts/download_reference.py``)."""
    from wingman.config import load_env

    parser = argparse.ArgumentParser(
        prog="download_reference",
        description="Download the reference files wingman needs (skips files already present).")
    parser.add_argument("--dir", type=Path, metavar="DIR",
                        help=f"destination (default: ${REFERENCE_DIR_ENV}, else ./data if it "
                             "exists, else the per-user data directory)")
    parser.add_argument("--orthology", action="store_true",
                        help="also download the Alliance bulk orthology file "
                             "(offline ortholog lookup)")
    parser.add_argument("--release", metavar="fb_YYYY_MM",
                        help="FlyBase release to fetch instead of the current one")
    parser.add_argument("--update", action="store_true",
                        help="check for a newer release and download it if there is one")
    parser.add_argument("--force", action="store_true", help="download again even if present")
    args = parser.parse_args(argv)
    if args.release and args.update:
        parser.error("--release and --update cannot be combined")
    load_env()
    directory = resolve_reference_dir(args.dir)
    print(f"reference directory: {directory}")
    try:
        files = ensure_reference(directory, orthology=args.orthology, release=args.release,
                                 update=args.update, force=args.force, on_progress=print)
    except ReferenceError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    for f in files:
        print(f"{'downloaded' if f.downloaded else 'kept':<10} {f.path}  release={f.release}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

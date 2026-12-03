"""Shared test fixtures. No test touches the network."""

from pathlib import Path

import pytest

from wingman.http import Client

FIXTURES = Path(__file__).parent / "fixtures"
FLYBASE_RELEASE = "fb_2026_03"  # the release the HTTP fixtures were recorded against


@pytest.fixture
def offline_client():
    """A client on the recorded cache. Raises CacheMiss for anything not recorded."""
    with Client(FIXTURES / "http", offline=True) as client:
        yield client

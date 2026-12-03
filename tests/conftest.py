"""Shared test fixtures. No test touches the network."""

import gzip
from pathlib import Path

import pytest

from wingman.http import Client
from wingman.resolve import ANNOTATION_COLUMNS, SYNONYM_COLUMNS

FIXTURES = Path(__file__).parent / "fixtures"
FLYBASE_RELEASE = "fb_2026_03"  # the release the HTTP fixtures were recorded against


@pytest.fixture
def offline_client():
    """A client on the recorded cache. Raises CacheMiss for anything not recorded."""
    with Client(FIXTURES / "http", offline=True) as client:
        yield client


def _flybase_table(title: str, columns: tuple[str, ...], rows: list[tuple[str, ...]]) -> bytes:
    """A table in the layout of the FlyBase precomputed files."""
    lines = [
        f"## FlyBase {title}",
        "## Generated: Mon Aug 31 12:49:10 2026",
        "## Using datasource: dbi:Pg:dbname=fb_2026_03_reporting;host=example;port=5432...",
        "",
        "##" + "\t".join(columns),
        *("\t".join(row) for row in rows),
    ]
    return gzip.compress(("\n".join(lines) + "\n").encode())


# gene_symbol, organism, primary FBgn, secondary FBgns, annotation ID, secondary annotation IDs
SYNTHETIC_ANNOTATION: list[tuple[str, ...]] = [
    ("Cdk1", "Dmel", "FBgn0004106", "", "CG5363", ""),
    ("tin", "Dmel", "FBgn0004110", "FBgn0002850,FBgn0002944", "CG7895", ""),
    ("mt:CoI", "Dmel", "FBgn0013674", "FBgn0002867,FBgn0025247", "CG34067", ""),
    ("Delta", "Dmel", "FBgn0000463", "FBgn0011411,FBgn0062130", "CG3619", ""),
    ("dl", "Dmel", "FBgn0260632", "FBgn0000462", "CG6667", ""),
    ("hry", "Dmel", "FBgn0001168", "FBgn0011517", "CG6494", ""),
    ("H", "Dmel", "FBgn0001169", "", "CG5460", ""),
    ("a", "Dmel", "FBgn0000008", "FBgn0034701,FBgn0034702", "CG6741", "CG13505"),
    # a secondary FBgn and a secondary annotation ID shared by two current genes
    ("Adh", "Dmel", "FBgn0000055", "FBgn0052954", "CG3481", "CG32954"),
    ("Adhr", "Dmel", "FBgn0000056", "FBgn0052954", "CG3484", "CG32954"),
]

# primary ID, organism, current symbol, current full name, full name synonyms, symbol synonyms
SYNTHETIC_SYNONYMS: list[tuple[str, ...]] = [
    ("FBba0000001", "Dmel", "CyO-Df(2R)B80", "Curly of Oster-Df(2R)B80", "", ""),
    ("FBal0000001", "Dmel", "tin[1]", "", "", "onlyAnAllele|Tinman"),
    ("FBgn0004106", "Dmel", "Cdk1", "Cyclin-dependent kinase 1", "CDC2 kinase|Cdc2 kinase",
     "5363|CDC2|CDK1|CG5363|Cdc2|Cdk1|cdc2|l(2)31Eh"),
    ("FBgn0001086", "Dmel", "fzy", "fizzy", "", "CDC20|CG4274|cdc2|fzy"),
    ("FBgn0004110", "Dmel", "tin", "tinman", "Tinman", "CG7895|NK-4|NK4|Tin|msh-2|tin|tinman"),
    ("FBgn0013674", "Dmel", "mt:CoI", "mitochondrial Cytochrome c oxidase subunit I",
     "COX subunit 1", "CG34067|CO I|COI|CoI|mt:CoI"),
    ("FBgn0000463", "Dmel", "Delta", "Delta", "DELTA|Delta|delta", "CG3619|DL|Delta|Dl|delta"),
    ("FBgn0260632", "Dmel", "dl", "dorsal", "Dorsal", "CG6667|DL|Dl|Dorsal|dl|dorsal"),
    ("FBgn0001168", "Dmel", "hry", "hairy", "Hairy|barrel", "CG6494|H|HRY|Hairy|h|hairy|hry"),
    ("FBgn0001169", "Dmel", "H", "Hairless", "hairless", "CG5460|Hairless|h"),
    ("FBgn0000008", "Dmel", "a", "arc", "", "CG6741|arc"),
    ("FBgn0000055", "Dmel", "Adh", "Alcohol dehydrogenase", "", "ADH|CG3481"),
    ("FBgn0000056", "Dmel", "Adhr", "Adh-related", "", "CG3484"),
    # a gene without a gene model: in the synonym table only
    ("FBgn0003907", "Dmel", "tyl", "tiny-like", "", "l(1)10Cb"),
    # other organisms must be ignored, as symbols and as synonyms
    ("FBgn0290727", "Hsap", "Hsap\\CDK1", "cyclin dependent kinase 1", "", "CDC28A|onlyInHuman"),
    ("FBgn0012345", "Dsim", "Dsim\\tin", "tinman", "", "NK-4|rpr"),
]


@pytest.fixture
def flybase_dir(tmp_path):
    """A reference directory holding small synthetic FlyBase tables of ``FLYBASE_RELEASE``."""
    (tmp_path / f"fbgn_annotation_ID_{FLYBASE_RELEASE}.tsv.gz").write_bytes(_flybase_table(
        "FBgn-Annotation ID Correspondence Table", ANNOTATION_COLUMNS, SYNTHETIC_ANNOTATION))
    (tmp_path / f"fb_synonym_{FLYBASE_RELEASE}.tsv.gz").write_bytes(_flybase_table(
        "Symbol-Synonym Correspondence Table", SYNONYM_COLUMNS, SYNTHETIC_SYNONYMS))
    return tmp_path

"""A small synthetic Alliance bulk orthology file in the real format, for tests."""

import gzip
from pathlib import Path

from wingman.orthologs import FILE_COLUMNS

FILENAME = "ORTHOLOGY-ALLIANCE_COMBINED_99.tsv.gz"
FLY = ("NCBITaxon:7227", "Drosophila melanogaster")
_ALL9 = "OrthoInspector|PANTHER|Hieranoid|Ensembl Compara|OMA|SonicParanoid|OrthoFinder|InParanoid|PhylomeDB"

# (fly CURIE, fly symbol, gene CURIE, symbol, taxon, species name, algorithms, total, best, rev)
ROWS = [
    ("FB:FBgn0004106", "Cdk1", "SGD:S000000364", "CDC28", "NCBITaxon:559292",
     "Saccharomyces cerevisiae", "OrthoInspector|InParanoid|SonicParanoid|OrthoFinder|PhylomeDB",
     9, "Yes", "Yes"),
    ("FB:FBgn0004106", "Cdk1", "Xenbase:XB-GENE-482750", "cdk1", "NCBITaxon:8364",
     "Xenopus tropicalis", _ALL9, 9, "Yes", "Yes"),
    ("FB:FBgn0004106", "Cdk1", "ZFIN:ZDB-GENE-010320-1", "cdk1", "NCBITaxon:7955",
     "Danio rerio", _ALL9, 10, "Yes", "Yes"),
    ("FB:FBgn0004106", "Cdk1", "HGNC:1722", "CDK1", "NCBITaxon:9606", "Homo sapiens",
     _ALL9, 9, "Yes", "Yes"),
    ("FB:FBgn0004106", "Cdk1", "RGD:2319", "Cdk1", "NCBITaxon:10116", "Rattus norvegicus",
     _ALL9, 9, "Yes", "Yes"),
    ("FB:FBgn0004106", "Cdk1", "WB:WBGene00000405", "cdk-1", "NCBITaxon:6239",
     "Caenorhabditis elegans", _ALL9, 9, "Yes", "Yes"),
    ("FB:FBgn0004106", "Cdk1", "MGI:88351", "Cdk1", "NCBITaxon:10090", "Mus musculus",
     _ALL9, 9, "Yes", "Yes"),
    # X. laevis is not a v1 species and must be dropped.
    ("FB:FBgn0004106", "Cdk1", "Xenbase:XB-GENE-6254942", "cdk1.S", "NCBITaxon:8355",
     "Xenopus laevis", _ALL9, 9, "Yes", "Yes"),
    # One-to-many with mixed scores, for ordering and best_only.
    ("FB:FBgn0099999", "fake", "MGI:2", "Bbb", "NCBITaxon:10090", "Mus musculus",
     "PANTHER|OMA", 9, "No", "Yes"),
    ("FB:FBgn0099999", "fake", "MGI:1", "Aaa", "NCBITaxon:10090", "Mus musculus",
     "PANTHER", 9, "Yes", "No"),
    ("FB:FBgn0099999", "fake", "MGI:3", "Ccc", "NCBITaxon:10090", "Mus musculus",
     "PANTHER|OMA|PhylomeDB", 9, "Yes", "Yes"),
]


def write_orthology_file(directory: Path, *, filter_name: str = "Stringent",
                         columns: tuple[str, ...] = FILE_COLUMNS, rows=ROWS) -> Path:
    """Write the file into ``directory`` and return its path.

    Each row is written twice, once in each direction, as in the real file.
    """
    lines = [
        "#" * 74, "#", "# Data type: Orthology", "# Data format: tsv",
        f"# Orthology Filter: {filter_name}",
        "# Alliance Database Version: 9.0.0",
        "# Date file generated (UTC): 2026-04-05 03:33", "#", "#" * 74,
        "\t".join(columns),
    ]
    for fly, fly_symbol, gene, symbol, taxon, name, algorithms, total, best, rev in rows:
        matched = str(len(algorithms.split("|")))
        lines.append("\t".join([fly, fly_symbol, *FLY, gene, symbol, taxon, name, algorithms,
                                matched, str(total), best, rev]))
        lines.append("\t".join([gene, symbol, taxon, name, fly, fly_symbol, *FLY, algorithms,
                                matched, str(total), rev, best]))
    path = directory / FILENAME
    path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))
    return path

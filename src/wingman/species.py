# SPDX-License-Identifier: GPL-3.0-or-later
"""The species table (SPEC.md section 2). Keyed on the taxon CURIE, never the name."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Species:
    token: str  # CLI name, e.g. "human"
    taxon: str  # NCBITaxon CURIE
    code: str  # seq_id prefix, e.g. "Hsap"
    prefix: str  # Alliance CURIE prefix, with the colon
    ensembl_name: str
    keep_prefix: bool  # whether /xrefs/symbol wants the CURIE prefix kept
    mito_region: str  # Ensembl seq_region_name of the mitochondrial genome
    mito_code: int  # NCBI genetic code table for mitochondrial genes

    def xref_id(self, curie: str) -> str:
        """The form of an Alliance gene CURIE that Ensembl ``/xrefs/symbol`` accepts."""
        return curie if self.keep_prefix else curie.split(":", 1)[1]


FLY = Species("fly", "NCBITaxon:7227", "Dmel", "FB:", "drosophila_melanogaster",
              False, "mitochondrion_genome", 5)

# Ortholog species in v1, in display order.
ORTHOLOG_SPECIES: tuple[Species, ...] = (
    Species("human", "NCBITaxon:9606", "Hsap", "HGNC:", "homo_sapiens", True, "MT", 2),
    Species("mouse", "NCBITaxon:10090", "Mmus", "MGI:", "mus_musculus", True, "MT", 2),
    Species("rat", "NCBITaxon:10116", "Rnor", "RGD:", "rattus_norvegicus", False, "MT", 2),
    Species("zebrafish", "NCBITaxon:7955", "Drer", "ZFIN:", "danio_rerio", False, "MT", 2),
    Species("xtropicalis", "NCBITaxon:8364", "Xtro", "Xenbase:", "xenopus_tropicalis",
            False, "MT", 2),
    Species("worm", "NCBITaxon:6239", "Cele", "WB:", "caenorhabditis_elegans",
            False, "MtDNA", 5),
    Species("yeast", "NCBITaxon:559292", "Scer", "SGD:", "saccharomyces_cerevisiae",
            False, "Mito", 3),
)

ALL_SPECIES: tuple[Species, ...] = (FLY, *ORTHOLOG_SPECIES)
BY_TAXON: dict[str, Species] = {s.taxon: s for s in ALL_SPECIES}
BY_TOKEN: dict[str, Species] = {s.token: s for s in ALL_SPECIES}
BY_ENSEMBL_NAME: dict[str, Species] = {s.ensembl_name: s for s in ALL_SPECIES}

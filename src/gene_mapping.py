"""Mapping of screen gene labels onto Chinese hamster NCBI gene symbols.

The Bauer et al. screen table labels targets with a mixture of official
symbols, human-style symbols, protein names and informal aliases. Resolving
them to one symbol vocabulary is required before the screen can be joined to
the CHO expression data.

Only unambiguous, well-established aliases are hard-coded here. Labels that
name a protein complex rather than a single gene are deliberately left
unmapped so that no arbitrary subunit is substituted for the real target.
"""

# Curated aliases: screen label (lower-cased) -> Chinese hamster gene symbol.
# Each entry is a standard synonym, not an inference from the data.
CURATED_ALIASES = {
    "bi-1": "Tmbim6",                       # Bax inhibitor 1
    "parp-1": "Parp1",
    "p53": "Tp53",
    "riboblastoma-like protein 1": "Rbl1",  # table misspells "retinoblastoma"
    "riboblastoma-like protein 2": "Rbl2",
    "myc proto-oncogene protein": "Myc",
    "chk1": "Chek1",
    "chk2": "Chek2",
    "erk1/mapk3": "Mapk3",
    "erk2/mapk1": "Mapk1",
    "erk5/mapk7": "Mapk7",
    # Aldose reductase is called Akr1b3 in mouse; the Chinese hamster
    # annotation carries the same enzyme as Akr1b1.
    "akr1b3": "Akr1b1",
}

# Labels that do not denote a single gene and are therefore not mapped.
# AP-1 is a dimeric transcription-factor family (Jun/Fos), so assigning it to
# any one gene would misstate what was knocked out.
UNMAPPABLE = {"ap1", "control"}


def normalise(label: str) -> str:
    """Lower-case and strip a screen label for lookup."""
    return str(label).strip().lower()


def map_label(label: str, symbol_index: dict[str, str]) -> tuple[str | None, str]:
    """Resolve one screen label to a Chinese hamster gene symbol.

    `symbol_index` maps lower-cased official symbols and synonyms to the
    official symbol. Returns (symbol_or_None, how_it_was_resolved).
    """
    key = normalise(label)
    if key in UNMAPPABLE:
        return None, "not_a_single_gene"
    if key in CURATED_ALIASES:
        sym = CURATED_ALIASES[key]
        resolved = symbol_index.get(sym.lower())
        if resolved:
            return resolved, "curated_alias"
        return None, "curated_alias_absent_from_annotation"
    if key in symbol_index:
        return symbol_index[key], "exact_symbol"
    return None, "unmatched"

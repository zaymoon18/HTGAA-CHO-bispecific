"""Marker gene sets used to score CHO cell states.

These are canonical, literature-defined marker panels, not sets learned from
the data analysed here. They are used only to build module scores against
which every other gene is correlated; no phenotype label is derived from them.

Secretory/UPR panel: core ER chaperones, foldases and the three canonical
unfolded-protein-response branches (IRE1/XBP1, PERK/ATF4/DDIT3, ATF6). This is
the cell-state axis the Week 2 construct targets with XBP1s.

Proliferation panel: canonical cell-cycle and replication markers, i.e. the
growth-oriented state the project aims to switch away from.
"""

SECRETORY_UPR = [
    # ER chaperones and foldases
    "Hspa5", "Hsp90b1", "Calr", "Canx", "Pdia3", "Pdia4", "Pdia6", "P4hb",
    "Hyou1", "Dnajb9", "Dnajb11", "Dnajc3", "Sdf2l1", "Creld2", "Manf",
    # UPR transcription factors and transducers
    "Xbp1", "Atf4", "Atf6", "Ern1", "Eif2ak3", "Ddit3", "Herpud1",
    # ERAD and ER-associated quality control
    "Edem1", "Sel1l", "Hrd1", "Syvn1", "Os9",
    # Secretory pathway / translocation and trafficking
    "Sec61a1", "Sec61b", "Srp54", "Srpra", "Sec23a", "Sec24d", "Sar1a",
]

PROLIFERATION = [
    # Replication licensing and synthesis
    "Mcm2", "Mcm3", "Mcm4", "Mcm5", "Mcm6", "Mcm7", "Pcna", "Rrm2", "Tyms",
    # Mitotic and cell-cycle regulators
    "Mki67", "Ccnb1", "Ccna2", "Ccne1", "Cdk1", "Bub1", "Bub1b", "Plk1",
    "Aurka", "Aurkb", "Top2a", "Cdc20", "Mad2l1", "Kif11", "Tpx2", "Birc5",
    # Growth-driving transcription factors
    "Myc", "E2f1",
]

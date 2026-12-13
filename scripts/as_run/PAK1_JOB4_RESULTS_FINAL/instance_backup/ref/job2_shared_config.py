#!/usr/bin/env python3
"""Shared config for Job 2 (4-protein ensemble): receptor tags, residue-
numbering offsets back to real/4ZLO numbering (verified by sequence
alignment, see reference_pak1_residue_numbering_offsets memory), and the
8 user-supplied Novartis-article reference contact residues."""

PROTEIN_TAGS = ["4ziA", "4ziD", "4zjA", "4loA"]

PROTEIN_LABELS = {
    "4ziA": "4zjiA_chainB_4OQ",
    "4ziD": "4zjiD_chainA_4OQ",
    "4zjA": "4zjjA_chainA_4OR",
    "4loA": "4zloA_chainA_4PV",
}

# real_residue_number = model_residue_number + OFFSET[tag]
RESIDUE_OFFSET = {
    "4ziA": 246,
    "4ziD": 246,
    "4zjA": 246,
    "4loA": 248,
}

BOX_CENTERS = {
    "4ziA": (-31.938, 47.232, 14.324),
    "4ziD": (21.239, 9.624, 39.401),
    "4zjA": (12.890, 45.403, 43.635),
    "4loA": (42.569, 4.944, -16.727),
}

NOVARTIS_RESIDUES = {
    (299, "LYS"), (315, "GLU"), (319, "MET"), (328, "VAL"),
    (344, "MET"), (406, "THR"), (407, "ASP"), (408, "PHE"),
}

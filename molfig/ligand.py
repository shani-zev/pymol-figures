"""Ligand auto-detection and selection helpers."""
from collections import defaultdict

from pymol import cmd

# crystallisation additives, detergents, lipids, sugars and ions that are
# rarely "the ligand" of interest
IGNORE = set("""
HOH DOD WAT SO4 PO4 PO3 GOL EDO PEG PGE PG4 1PE P6G 2PE 12P 15P MPD TRS BME DTT
ACT ACE ACY FMT IMD EPE MES BU3 CIT FLC TAR MLI SIN BTB NO3 SCN AZI IOD BR CL
NA K LI CS RB MG CA MN ZN FE FE2 CO NI CU CU1 CD HG SR BA AL GA AU PT YB
DMS DMSO EOH MOH IPA PGO PGR BEN BEZ NH4 OXY PER CO3 CMO
PLM OLA OLB OLC MYR STE PAM CLR CHD Y01 LDA BOG LMT DDM OCT HTG C8E LMN MPG 9OL
NAG NDG MAN BMA FUC GAL GLC BGC SIA FUL XYS
ACM UNX UNL TLA MLA PEU PE4 PE5 PE8 P33 7PE
""".split())

METALS = "MG+CA+MN+ZN+FE+FE2+CO+NI+CU+CU1+CD+NA+K+HG"


def residue_table(sel):
    """Return {(chain, resi, resn): heavy_atom_count} for a selection."""
    res = defaultdict(int)
    cmd.iterate(sel, "res[(chain, resi, resn)] += 1", space={"res": res})
    return dict(res)


def residue_sel(obj, chain, resi, resn):
    return f"({obj} and chain {chain} and resi {resi} and resn {resn})"


def detect(obj="prot", spec=None):
    """Find the ligand of interest.

    spec: None (auto), 'RESN', 'RESN:CHAIN' or 'RESN:CHAIN:RESI'.
    Returns (selection, resn) or (None, None).
    """
    cand = residue_table(f"{obj} and not polymer and not solvent and not inorganic")
    if spec:
        parts = spec.split(":")
        resn = parts[0].upper()
        hits = [k for k in cand if k[2] == resn]
        if len(parts) > 1:
            hits = [k for k in hits if k[0] == parts[1]]
        if len(parts) > 2:
            hits = [k for k in hits if k[1] == parts[2]]
        if not hits:  # maybe an ion/metal-containing ligand was requested
            hits = [k for k in residue_table(f"{obj} and resn {resn}")]
        if not hits:
            raise ValueError(f"ligand '{spec}' not found in structure")
        k = max(hits, key=lambda h: cand.get(h, 0))
        return residue_sel(obj, *k), k[2]

    best = None
    for k, n in cand.items():
        if k[2] in IGNORE or n < 6:
            continue
        if best is None or n > cand[best]:
            best = k
    if best is None:
        return None, None
    return residue_sel(obj, *best), best[2]


def nearby_metals(obj, lig_sel, cutoff=4.5):
    sel = f"({obj} and resn {METALS} and inorganic) within {cutoff} of {lig_sel}"
    return sel if cmd.count_atoms(sel) else None

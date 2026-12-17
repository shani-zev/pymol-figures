"""Geometric detection of protein-ligand interactions (PLIP-like heuristics).

Works on heavy atoms only (crystal structures rarely have H). Types:
  hbond, salt_bridge, pi_stack, cation_pi, hydrophobic, metal, covalent
"""
from dataclasses import dataclass, field
import csv

import numpy as np
from pymol import cmd

AROMATIC_RES = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "TRP5": ["CG", "CD1", "NE1", "CE2", "CD2"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
}
ACIDIC = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
BASIC = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE"),
         ("HIS", "ND1"), ("HIS", "NE2")}
CATION_RES = {("LYS", "NZ"), ("ARG", "CZ")}
HYDROPHOBIC_RES = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR", "CYS"}
METAL_ELEMS = {"Mg", "Ca", "Mn", "Zn", "Fe", "Co", "Ni", "Cu", "Cd", "Na", "K", "Hg",
               "MG", "CA", "MN", "ZN", "FE", "CO", "NI", "CU", "CD", "NA", "K", "HG"}

# colorblind-aware interaction palette (also used in legends)
COLORS = {  # colour-blind safe: blue / magenta / turquoise / dark yellow, never red next to green
    "hbond": "#0B5FA5",
    "salt_bridge": "#C2338A",
    "pi_stack": "#00A3A3",
    "cation_pi": "#B8860B",
    "metal": "#6A3D9A",
    "covalent": "#222222",
    "hydrophobic": "#9E9E9E",
}
NAMES = {
    "hbond": "H-bond",
    "salt_bridge": "Salt bridge",
    "pi_stack": "π-stacking",
    "cation_pi": "Cation-π",
    "metal": "Metal coord.",
    "covalent": "Covalent bond",
    "hydrophobic": "Hydrophobic",
}


@dataclass
class Interaction:
    kind: str
    residue: str          # e.g. ASP113(A)
    lig_atom: str
    res_atom: str
    distance: float
    p1: np.ndarray = field(repr=False)   # ligand-side point (atom or ring centroid)
    p2: np.ndarray = field(repr=False)   # protein-side point
    idx1: int = -1                        # atom indices for PyMOL distance objects (-1: centroid)
    idx2: int = -1
    ring_atoms: list = None                # ligand ring atom names (pi interactions)


def _model(sel):
    m = cmd.get_model(sel)
    xyz = np.array([a.coord for a in m.atom]) if m.atom else np.zeros((0, 3))
    nbr = [[] for _ in m.atom]
    for b in m.bond:
        i, j = b.index
        nbr[i].append(j)
        nbr[j].append(i)
    return m, xyz, nbr


def _rings(atoms, xyz, nbr, max_size=6):
    """Find planar 5/6-membered rings (aromatic approximation)."""
    found = set()
    rings = []

    def dfs(start, cur, path):
        if len(path) > max_size:
            return
        for n in nbr[cur]:
            if n == start and len(path) >= 5:
                key = frozenset(path)
                if key not in found:
                    found.add(key)
                    rings.append(list(path))
            elif n not in path and n > start:
                dfs(start, n, path + [n])

    for i in range(len(atoms)):
        dfs(i, i, [i])
    out = []
    for r in rings:
        p = xyz[r]
        c = p.mean(0)
        _, s, vt = np.linalg.svd(p - c)
        bl = [np.linalg.norm(xyz[r[k]] - xyz[r[(k + 1) % len(r)]]) for k in range(len(r))]
        # aromatic: planar AND short (delocalised) ring bonds; saturated rings average ~1.53 A
        if s[-1] / np.sqrt(len(r)) < 0.12 and np.mean(bl) <= 1.44:
            out.append((r, c, vt[-1]))
    return out


def _angle(n1, n2):
    a = np.degrees(np.arccos(np.clip(abs(np.dot(n1, n2)), 0, 1)))
    return a


def _resname(a):
    return f"{a.resn}{a.resi}({a.chain})" if a.chain else f"{a.resn}{a.resi}"


def detect(obj, lig_sel, cutoff=4.5, metals_sel=None):
    """Return (interactions, pocket_selection_string)."""
    pocket = f"byres ({obj} and polymer and not hydro) within {cutoff} of ({lig_sel})"
    lm, lxyz, lnbr = _model(f"({lig_sel}) and not hydro")
    pm, pxyz, _ = _model(f"({pocket}) and not hydro")
    # PyMOL atom indices (same order as get_model)
    cmd.iterate(f"({lig_sel}) and not hydro", "ids.append(index)", space={"ids": (ll := [])})
    cmd.iterate(f"({pocket}) and not hydro", "ids.append(index)", space={"ids": (pl := [])})
    lidx, pidx = ll, pl
    res = []
    if len(lxyz) == 0 or len(pxyz) == 0:
        return res, pocket

    D = np.linalg.norm(lxyz[:, None, :] - pxyz[None, :, :], axis=2)
    lel = [a.symbol.upper() for a in lm.atom]
    pel = [a.symbol.upper() for a in pm.atom]

    # ---- covalent (ligand atom bonded to protein) ----
    covalent_pairs = set()
    for i, j in zip(*np.where(D < 2.05)):
        if lel[i] != "H" and pel[j] in ("C", "N", "O", "S"):
            a, b = lm.atom[i], pm.atom[j]
            covalent_pairs.add((i, j))
            res.append(Interaction("covalent", _resname(b), a.name, b.name, float(D[i, j]),
                                   lxyz[i], pxyz[j], lidx[i], pidx[j]))

    cov_prot = {j for _, j in covalent_pairs}

    # ---- ligand chemistry flags ----
    def is_carboxylate_or_phosphate_O(i):
        if lel[i] != "O" or len(lnbr[i]) != 1:
            return False
        c = lnbr[i][0]
        if lel[c] in ("P", "S"):
            return True
        if lel[c] == "C":
            oxy = [n for n in lnbr[c] if lel[n] == "O" and len(lnbr[n]) == 1]
            return len(oxy) == 2
        return False

    lig_rings = _rings(lm.atom, lxyz, lnbr)
    ring_atoms = {i for r, _, _ in lig_rings for i in r}

    def is_amine_N(i):
        if lel[i] != "N" or i in ring_atoms:
            return False
        nb = lnbr[i]
        if not nb or any(lel[n] != "C" for n in nb):
            return False
        for c in nb:  # exclude amides/amidines/anilines
            if c in ring_atoms:
                return False
            for n2 in lnbr[c]:
                if n2 != i and lel[n2] in ("O", "N") and len(lnbr[n2]) == 1:
                    return False
        return True

    anionic = {i for i in range(len(lel)) if is_carboxylate_or_phosphate_O(i)}
    cationic = {i for i in range(len(lel)) if is_amine_N(i)}

    # ---- salt bridges (closest pair per ligand atom / residue) ----
    used = set()
    sb = {}
    for i, j in zip(*np.where(D <= 4.0)):
        b = pm.atom[j]
        key = (b.resn, b.name)
        if (i in cationic and key in ACIDIC) or (i in anionic and key in BASIC):
            k = (i, _resname(b))
            if k not in sb or D[i, j] < D[sb[k]]:
                sb[k] = (i, j)
    for (i, rname), (i2, j) in sb.items():
        a, b = lm.atom[i], pm.atom[j]
        res.append(Interaction("salt_bridge", rname, a.name, b.name, float(D[i, j]),
                               lxyz[i], pxyz[j], lidx[i], pidx[j]))
    sb_res = {(i, r) for (i, r) in sb}

    # ---- hydrogen bonds: heavy-atom donor/acceptor distance (N/O <= 3.5 A, S <= 3.9 A) ----
    hb = {}
    for i, j in zip(*np.where(D <= 3.9)):
        if lel[i] not in ("N", "O", "S") or pel[j] not in ("N", "O", "S"):
            continue
        lim = 3.9 if "S" in (lel[i], pel[j]) else 3.5
        if D[i, j] > lim or j in cov_prot:
            continue
        b = pm.atom[j]
        rname = _resname(b)
        if (i, rname) in sb_res:
            continue
        # two backbone carbonyl-type acceptors cannot H-bond (ligand O with one neighbour vs backbone O)
        if b.name == "O" and lel[i] == "O" and len(lnbr[i]) == 1 and \
                lel[lnbr[i][0]] == "C" and i not in anionic:
            continue
        k = (i, rname)
        if k not in hb or D[i, j] < D[hb[k]]:
            hb[k] = (i, j)
    for (i, rname), (_, j) in hb.items():
        a, b = lm.atom[i], pm.atom[j]
        res.append(Interaction("hbond", rname, a.name, b.name, float(D[i, j]),
                               lxyz[i], pxyz[j], lidx[i], pidx[j]))

    # ---- aromatic rings in protein ----
    prot_rings = []
    by_res = {}
    for k, a in enumerate(pm.atom):
        by_res.setdefault((a.chain, a.resi, a.resn), {})[a.name] = k
    for (ch, ri, rn), names in by_res.items():
        for key in ([rn, "TRP5"] if rn == "TRP" else [rn]):
            if key in AROMATIC_RES and all(n in names for n in AROMATIC_RES[key]):
                ks = [names[n] for n in AROMATIC_RES[key]]
                p = pxyz[ks]
                c = p.mean(0)
                n = np.linalg.svd(p - c)[2][-1]
                prot_rings.append((ks, c, n, pm.atom[ks[0]]))

    # ---- pi stacking ----
    seen = set()
    for lr, lc, ln in lig_rings:
        for ks, pc, pn, a0 in prot_rings:
            d = np.linalg.norm(lc - pc)
            ang = _angle(ln, pn)
            rname = _resname(a0)
            if (d <= 5.5 and ang <= 30) or (d <= 6.0 and ang >= 60):
                if rname in seen:
                    continue
                seen.add(rname)
                res.append(Interaction("pi_stack", rname, "ring", "ring", float(d), lc, pc,
                                       ring_atoms=[lm.atom[k].name for k in lr]))

    # ---- cation-pi ----
    for i in cationic:
        for ks, pc, pn, a0 in prot_rings:
            d = np.linalg.norm(lxyz[i] - pc)
            if d <= 5.0:
                res.append(Interaction("cation_pi", _resname(a0), lm.atom[i].name, "ring",
                                       float(d), lxyz[i], pc, lidx[i], -1))
    for lr, lc, ln in lig_rings:
        for j, b in enumerate(pm.atom):
            if (b.resn, b.name) in CATION_RES:
                d = np.linalg.norm(lc - pxyz[j])
                if d <= 5.0:
                    res.append(Interaction("cation_pi", _resname(b), "ring", b.name, float(d),
                                           lc, pxyz[j], -1, pidx[j],
                                           ring_atoms=[lm.atom[k].name for k in lr]))

    # ---- hydrophobic contacts (one per residue, closest C-C) ----
    lig_apolar = [i for i in range(len(lel)) if lel[i] == "C"
                  and all(lel[n] in ("C", "H") for n in lnbr[i])]
    best = {}
    for j, b in enumerate(pm.atom):
        if b.resn not in HYDROPHOBIC_RES or pel[j] not in ("C", "S"):
            continue
        if b.name in ("C", "CA") and b.resn != "GLY":
            continue
        for i in lig_apolar:
            d = D[i, j]
            if d <= 4.0:
                r = _resname(b)
                if r not in best or d < best[r][0]:
                    best[r] = (d, i, j)
    for r, (d, i, j) in best.items():
        res.append(Interaction("hydrophobic", r, lm.atom[i].name, pm.atom[j].name, float(d),
                               lxyz[i], pxyz[j], lidx[i], pidx[j]))

    # ---- metal coordination (metal <-> ligand / residues) ----
    if metals_sel:
        mm, mxyz, _ = _model(metals_sel)
        cmd.iterate(metals_sel, "ids.append(index)", space={"ids": (ml := [])})
        coord_sel = f"(({lig_sel}) or ({pocket}) or ({obj} and solvent)) and elem N+O+S"
        cm, cxyz, _ = _model(coord_sel)
        cmd.iterate(coord_sel, "ids.append(index)", space={"ids": (cl := [])})
        lig_set = set(lidx)
        for k, ma in enumerate(mm.atom):
            for j, ca in enumerate(cm.atom):
                d = np.linalg.norm(mxyz[k] - cxyz[j])
                if d <= 2.8:
                    who = "ligand" if cl[j] in lig_set else _resname(ca)
                    res.append(Interaction("metal", who, f"{ma.resn}{ma.resi}", ca.name, float(d),
                                           mxyz[k], cxyz[j], ml[k], cl[j]))
    return res, pocket


def to_csv(inters, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["type", "residue", "ligand_atom", "residue_atom", "distance_A"])
        for it in sorted(inters, key=lambda x: (x.kind, x.residue)):
            w.writerow([NAMES[it.kind], it.residue, it.lig_atom, it.res_atom, f"{it.distance:.2f}"])


def key_residues(inters, include_hydrophobic=True):
    """Residues ranked by interaction importance (for labelling)."""
    w = {"covalent": 6, "salt_bridge": 5, "metal": 5, "hbond": 4, "pi_stack": 3,
         "cation_pi": 3, "hydrophobic": 1}
    score = {}
    for it in inters:
        if it.kind == "hydrophobic" and not include_hydrophobic:
            continue
        if it.residue == "ligand":
            continue
        score[it.residue] = score.get(it.residue, 0) + w[it.kind]
    return sorted(score, key=lambda r: -score[r])


def draw(inters, prefix="int", show_hydrophobic=False):
    """Create dashed PyMOL distance objects coloured by interaction type."""
    from .styles import hex_color
    made = []
    for k, it in enumerate(inters):
        if it.kind == "hydrophobic" and not show_hydrophobic:
            continue
        if it.kind == "covalent":  # drawn as a real bond, see figures.Scene.setup
            continue
        a = f"index {it.idx1}" if it.idx1 >= 0 else None
        b = f"index {it.idx2}" if it.idx2 >= 0 else None
        if a is None:
            cmd.pseudoatom(f"_c{k}a", pos=list(map(float, it.p1)))
            a = f"_c{k}a"
        if b is None:
            cmd.pseudoatom(f"_c{k}b", pos=list(map(float, it.p2)))
            b = f"_c{k}b"
        if not a.startswith("_"):
            a = f"prot and {a}"
        if not b.startswith("_"):
            b = f"prot and {b}"
        name = f"{prefix}_{it.kind}_{k}"
        cmd.distance(name, a, b, mode=0)
        cmd.hide("labels", name)
        cmd.color(hex_color(COLORS[it.kind]), name)
        made.append(name)
    cmd.hide("everything", "_c*")
    return made

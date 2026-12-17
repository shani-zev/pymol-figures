"""2D ligand–protein interaction diagram (LigPlot/PoseView-style) with RDKit.

The ligand's chemistry (bond orders, charges) comes from the wwPDB Chemical
Component Dictionary entry of its 3-letter code, so that atom names match the
3D structure and every 3D interaction can be drawn on the 2D depiction.
For unknown ligands the 3D coordinates are used (connectivity only).
"""
import io
import os
import urllib.request

import numpy as np
from PIL import Image, ImageDraw
from pymol import cmd
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from . import interactions as I
from .annotate import font, _hex, THREE_TO_ONE
from .loader import CACHE

rdDepictor.SetPreferCoordGen(True)

_ORDER = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
          "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}


# ------------------------------------------------------------------ ligand mol
def _ccd_text(resn):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"ccd_{resn}.cif")
    if not os.path.exists(path):
        url = f"https://files.rcsb.org/ligands/download/{resn}.cif"
        with urllib.request.urlopen(url, timeout=60) as r, open(path, "wb") as fh:
            fh.write(r.read())
    with open(path, encoding="utf-8", errors="replace") as fh:
        return fh.read()


def _cif_loop(text, category):
    """Minimal mmCIF loop reader -> list of dicts for `category` (e.g. _chem_comp_atom)."""
    lines = text.splitlines()
    rows, keys, i = [], [], 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith(category + "."):
            i += 1
            while i < len(lines) and lines[i].startswith(category + "."):
                keys.append(lines[i].split(".", 1)[1].strip())
                i += 1
            while i < len(lines) and lines[i].strip() and not lines[i].startswith(("_", "loop_", "#")):
                toks = _tokens(lines[i])
                while len(toks) < len(keys) and i + 1 < len(lines):
                    i += 1
                    toks += _tokens(lines[i])
                rows.append(dict(zip(keys, toks)))
                i += 1
            break
        i += 1
    return rows


def _tokens(line):
    out, cur, q = [], "", None
    for ch in line.strip():
        if q:
            if ch == q:
                q = None
            else:
                cur += ch
        elif ch in "\"'" and not cur:
            q = ch
        elif ch.isspace():
            if cur:
                out.append(cur)
                cur = ""
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


def mol_from_ccd(resn):
    text = _ccd_text(resn)
    atoms = _cif_loop(text, "_chem_comp_atom")
    bonds = _cif_loop(text, "_chem_comp_bond")
    if not atoms:
        return None
    rw = Chem.RWMol()
    idx = {}
    for a in atoms:
        el = a["type_symbol"].capitalize()
        at = Chem.Atom(el)
        try:
            at.SetFormalCharge(int(float(a.get("charge", "0") or 0)))
        except ValueError:
            pass
        at.SetProp("name", a["atom_id"])
        at.SetNoImplicit(False)
        idx[a["atom_id"]] = rw.AddAtom(at)
    for b in bonds:
        a1, a2 = idx.get(b["atom_id_1"]), idx.get(b["atom_id_2"])
        if a1 is None or a2 is None:
            continue
        rw.AddBond(a1, a2, _ORDER.get(b["value_order"].upper(), Chem.BondType.SINGLE))
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return Chem.RemoveHs(m)


def mol_from_structure(sel):
    m = Chem.MolFromPDBBlock(cmd.get_pdbstr(sel), removeHs=True, sanitize=False, proximityBonding=True)
    if m is None:
        return None
    for a in m.GetAtoms():
        a.SetProp("name", a.GetPDBResidueInfo().GetName().strip())
    try:
        Chem.SanitizeMol(m)
    except Exception:
        m.UpdatePropertyCache(strict=False)
    return m


def ligand_mol(resn, sel="lig"):
    try:
        m = mol_from_ccd(resn)
        if m is not None:
            present = set()
            cmd.iterate(sel, "present.add(name)", space={"present": present})
            names = {a.GetProp("name") for a in m.GetAtoms()}
            if present and len(present & names) >= 0.8 * len(present):
                # drop CCD atoms not modelled in the structure (e.g. leaving groups)
                rw = Chem.RWMol(m)
                for a in sorted(rw.GetAtoms(), key=lambda a: -a.GetIdx()):
                    if a.GetProp("name") not in present:
                        rw.RemoveAtom(a.GetIdx())
                m = rw.GetMol()
                Chem.SanitizeMol(m)
                return m, "ccd"
    except Exception as e:  # offline or unusual entry
        print(f"[molfig] CCD lookup for {resn} failed ({e}); using 3D coordinates")
    return mol_from_structure(sel), "coords"


# --------------------------------------------------------------------- drawing
def _res_label(r):
    """ASP113(A) -> Asp113 ; 'GLU166(A) bb' -> Glu166 (bb)"""
    import re
    if r.endswith(" bb"):
        return _res_label(r[:-3]) + " (bb)"
    m = re.match(r"([A-Z]{3})(-?\d+\w?)", r)
    if not m:
        return r
    return f"{m.group(1).capitalize()}{m.group(2)}"


TINT = {"covalent": "#E6E6E6", "salt_bridge": "#FBE3E3", "metal": "#EEE3F4",
        "hbond": "#E1ECF7", "pi_stack": "#E1F3E7", "cation_pi": "#FDEBD9", "hydrophobic": "#F1F1F1"}
PRIORITY = ["covalent", "salt_bridge", "metal", "hbond", "pi_stack", "cation_pi", "hydrophobic"]


def interaction_map(sc, path, size=(1600, 1200), title=None, show_hydrophobic=True, simple=None):
    """Draw the 2D interaction diagram for Scene `sc` and save it to `path`.
    simple (default: sc.simple, i.e. commercial mode): no distances, no hydrophobic
    contacts, one bubble per residue, bigger text."""
    simple = getattr(sc, "simple", False) if simple is None else simple
    if simple:
        show_hydrophobic = False
    W, H = size
    mol, origin = ligand_mol(sc.lig_resn, "lig")
    if mol is None:
        return None
    rdDepictor.Compute2DCoords(mol)
    name_to_idx = {a.GetProp("name"): a.GetIdx() for a in mol.GetAtoms()}

    # collect interactions per residue
    per_res = {}
    for it in sc.inters:
        if it.kind == "hydrophobic" and not show_hydrophobic:
            continue
        if it.ring_atoms:
            anchor = [name_to_idx[n] for n in it.ring_atoms if n in name_to_idx]
        else:
            anchor = [name_to_idx[it.lig_atom]] if it.lig_atom in name_to_idx else []
        if not anchor:
            continue
        key = it.residue
        if it.kind in ("hbond", "salt_bridge") and it.res_atom in ("N", "O", "OXT"):
            key = it.residue + " bb"   # backbone contacts get their own bubble
        if it.kind == "metal":
            key = it.lig_atom  # e.g. MG402
            if it.residue != "ligand":
                continue        # only metal<->ligand contacts are drawn in 2D
            anchor = [name_to_idx[it.res_atom]] if it.res_atom in name_to_idx else []
            if not anchor:
                continue
        per_res.setdefault(key, []).append((it, anchor))

    # a hydrophobic line is redundant when the residue already has a polar contact
    polar_res = {it.residue for it in sc.inters if it.kind != "hydrophobic"}
    for key in list(per_res):
        lst = [(it, a) for it, a in per_res[key] if not (it.kind == "hydrophobic" and it.residue in polar_res)]
        if lst:
            per_res[key] = lst
        else:
            del per_res[key]

    # commercial: one bubble per residue unless its contacts are far apart on the ligand
    if simple:
        xy = mol.GetConformer().GetPositions()[:, :2]
        for key in [k for k in per_res if k.endswith(" bb")]:
            base = key[:-3]
            if base not in per_res:
                continue
            ca = xy[[a for _, an in per_res[key] for a in an]].mean(0)
            cb = xy[[a for _, an in per_res[base] for a in an]].mean(0)
            if np.linalg.norm(ca - cb) < 3.2:   # ~2 bond lengths
                per_res[base] += per_res.pop(key)

    # highlight atoms that interact
    hl_atoms, hl_cols = [], {}
    for key, lst in per_res.items():
        for it, anchor in lst:
            if it.kind == "hydrophobic":
                continue
            c = _hex(TINT[it.kind])
            for a in anchor:
                if a not in hl_cols or PRIORITY.index(it.kind) < PRIORITY.index(hl_cols[a][1]):
                    hl_cols[a] = (tuple(v / 255 for v in c[:3]), it.kind)
    hl_atoms = list(hl_cols)
    hl_map = {a: v[0] for a, v in hl_cols.items()}

    # molecule drawn in the central region; bubbles around it
    d2d = rdMolDraw2D.MolDraw2DCairo(W, H)
    o = d2d.drawOptions()
    o.padding = 0.2
    o.bondLineWidth = 4 if simple else 3
    o.minFontSize = 26 if simple else 22
    o.maxFontSize = 34 if simple else 30
    o.highlightRadius = 0.45
    o.fillHighlights = True
    o.clearBackground = True
    o.addStereoAnnotation = False
    o.setHighlightColour((1, 0.9, 0.6))
    d2d.DrawMolecule(mol, highlightAtoms=hl_atoms, highlightAtomColors=hl_map, highlightBonds=[])
    d2d.FinishDrawing()
    img = Image.open(io.BytesIO(d2d.GetDrawingText())).convert("RGBA")
    P = np.array([[d2d.GetDrawCoords(i).x, d2d.GetDrawCoords(i).y] for i in range(mol.GetNumAtoms())])
    centre = P.mean(0)

    # ---- place residue bubbles: candidate positions around the ligand, cost =
    #      line length + crossings with ligand bonds / earlier lines + overlaps ----
    f_res = font(36 if simple else 28, "bold")
    f_small = font(20, "regular")
    dr = ImageDraw.Draw(img)
    bonds = [(P[bd.GetBeginAtomIdx()], P[bd.GetEndAtomIdx()], bd.GetBeginAtomIdx(), bd.GetEndAtomIdx())
             for bd in mol.GetBonds()]
    order = sorted(per_res.items(), key=lambda kv: min(PRIORITY.index(it.kind) for it, _ in kv[1]))
    lo, hi = P.min(0), P.max(0)
    half = (hi - lo) / 2
    cands = []
    for m in (70, 120, 175, 235, 300):
        for ang in np.radians(np.arange(0, 360, 5)):
            cands.append(centre + np.array([(half[0] + m) * np.cos(ang), (half[1] + m) * np.sin(ang)]))
    cands = np.array(cands)
    boxes, placed, lines_drawn = [], [], []
    for key, lst in order:
        anchor_idx = [x[1] for x in lst]
        anchors = np.array([P[a].mean(0) for a in anchor_idx])
        main = min((it.kind for it, _ in lst), key=PRIORITY.index)
        label = _res_label(key[:-3] if (simple and key.endswith(" bb")) else key)
        if main == "metal":
            label = key.rstrip("0123456789").capitalize() + "2+"
        tw, th = dr.textbbox((0, 0), label, font=f_res)[2:]
        bw, bh = tw + 36, th + 26
        best, best_cost = None, np.inf
        for c in cands:
            bx = (c[0] - bw / 2, c[1] - bh / 2, c[0] + bw / 2, c[1] + bh / 2)
            if bx[0] < 8 or bx[1] < 80 or bx[2] > W - 8 or bx[3] > H - 90:
                continue
            if ((np.abs(P[:, 0] - c[0]) < bw / 2 + 30) & (np.abs(P[:, 1] - c[1]) < bh / 2 + 30)).any():
                continue
            if any(bx[0] < q[2] + 14 and bx[2] > q[0] - 14 and bx[1] < q[3] + 14 and bx[3] > q[1] - 14
                   for q in boxes):
                continue
            cost = 0.0
            for an, ai in zip(anchors, anchor_idx):
                cost += np.linalg.norm(c - an)
                for p1, p2, i1, i2 in bonds:
                    if i1 in ai or i2 in ai:
                        continue
                    if _cross(c, an, p1, p2):
                        cost += 450
                for l1, l2 in lines_drawn:
                    if _cross(c, an, l1, l2):
                        cost += 250
                for q in boxes:  # new line passing under an existing bubble
                    if _seg_box(c, an, q):
                        cost += 600
            for l1, l2 in lines_drawn:  # new bubble sitting on an existing line
                if _seg_box(l1, l2, bx, pad=6, skip_ends=False):
                    cost += 600
            if cost < best_cost:
                best, best_cost = (c, bx), cost
        if best is None:
            continue
        boxes.append(best[1])
        for an in anchors:
            lines_drawn.append((best[0], an))
        placed.append((key, lst, best, label, main, anchors))

    # lines first (under bubbles)
    for key, lst, (c, b), label, main, anchors in placed:
        for (it, _), a in zip(lst, anchors):
            col = I.COLORS[it.kind]
            end = _box_edge(c, b, a)
            if it.kind == "covalent":
                dr.line([tuple(a), tuple(end)], fill=_hex(col), width=6)
            elif it.kind == "hydrophobic":
                _dashed(dr, a, end, _hex("#B5B5B5"), 3, 4, 8)
            else:
                _dashed(dr, a, end, _hex(col), 6 if simple else 4, 14 if simple else 12, 9)
                if simple:
                    continue
                if it.kind in ("hbond", "salt_bridge", "metal"):
                    m = (a + end) / 2
                    t = f"{it.distance:.1f} Å"
                    dr.text((m[0] + 6, m[1] - 22), t, font=f_small, fill=_hex(col),
                            stroke_width=3, stroke_fill=(255, 255, 255, 255))
    for key, lst, (c, b), label, main, anchors in placed:
        dr.rounded_rectangle(b, radius=(b[3] - b[1]) / 2, fill=_hex(TINT[main]),
                             outline=_hex(I.COLORS[main] if main != "hydrophobic" else "#9E9E9E"), width=3)
        dr.text((b[0] + 17, b[1] + 9), label, font=f_res,
                fill=_hex("#1F1F1F" if main != "hydrophobic" else "#555555"))

    # crop to the drawing, then add title (top) and legend (bottom)
    arr = np.asarray(img.convert("L"))
    ys, xs = np.where(arr < 245)
    m = 36
    x0, x1 = max(0, xs.min() - m), min(W, xs.max() + m)
    y0, y1 = max(0, ys.min() - m), min(H, ys.max() + m)
    body = img.crop((int(x0), int(y0), int(x1), int(y1))).convert("RGB")
    kinds = []
    for _, lst, *_ in placed:
        for it, _a in lst:
            if it.kind not in kinds:
                kinds.append(it.kind)
    kinds = [k for k in PRIORITY if k in kinds]
    f_leg, f_t = (font(30, "regular"), font(46, "bold")) if simple else (font(24, "regular"), font(36, "bold"))
    t = "" if simple else (title or f"2D interaction map · {sc.lig_resn}")
    tmp = ImageDraw.Draw(body)
    leg_w = sum(70 + tmp.textbbox((0, 0), I.NAMES[k], font=f_leg)[2] + 36 for k in kinds)
    tw = tmp.textbbox((0, 0), t, font=f_t)[2]
    CW = max(body.width, leg_w + 40, tw + 56)
    top = 80 if t else 10
    CH = body.height + top + 70
    out = Image.new("RGB", (CW, CH), "white")
    out.paste(body, ((CW - body.width) // 2, top))
    d = ImageDraw.Draw(out)
    d.text((28, 22), t, font=f_t, fill=_hex("#1F1F1F"))
    x, y = (CW - leg_w) // 2, CH - 52
    for k in kinds:
        col = I.COLORS[k] if k != "hydrophobic" else "#B5B5B5"
        if k == "covalent":
            d.line([(x, y + 14), (x + 54, y + 14)], fill=_hex(col), width=6)
        else:
            _dashed(d, np.array([x, y + 14]), np.array([x + 54, y + 14]), _hex(col), 4, 10, 7)
        d.text((x + 66, y), I.NAMES[k], font=f_leg, fill=_hex("#333333"))
        x += 70 + d.textbbox((0, 0), I.NAMES[k], font=f_leg)[2] + 36
    out.save(path, dpi=(300, 300))
    return path


def _cross(p1, p2, q1, q2):
    """Proper segment intersection test."""
    def orient(a, b, c):
        return np.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    return (orient(p1, p2, q1) * orient(p1, p2, q2) < 0) and (orient(q1, q2, p1) * orient(q1, q2, p2) < 0)


def _seg_box(p, q, b, pad=10, skip_ends=True):
    """Does segment p-q pass through box b (ignoring the part inside its own bubble)?"""
    p, q = np.asarray(p, float), np.asarray(q, float)
    ts = np.linspace(0.12 if skip_ends else 0.0, 1.0, 40)
    pts = p + (q - p) * ts[:, None]
    return bool(((pts[:, 0] > b[0] - pad) & (pts[:, 0] < b[2] + pad) &
                 (pts[:, 1] > b[1] - pad) & (pts[:, 1] < b[3] + pad)).any())


def _box_edge(c, b, a):
    """Point where the segment centre->a leaves the rounded box."""
    v = a - c
    if np.allclose(v, 0):
        return c
    hw, hh = (b[2] - b[0]) / 2, (b[3] - b[1]) / 2
    s = min(hw / abs(v[0]) if v[0] else np.inf, hh / abs(v[1]) if v[1] else np.inf)
    return c + v * min(s, 1.0)


def _dashed(dr, p, q, col, width, dash, gap):
    p, q = np.asarray(p, float), np.asarray(q, float)
    L = np.linalg.norm(q - p)
    if L < 1:
        return
    u = (q - p) / L
    t = 0.0
    while t < L:
        e = min(t + dash, L)
        dr.line([tuple(p + u * t), tuple(p + u * e)], fill=col, width=width)
        t = e + gap


# ================================================================ clean 2D structure
# Muted, colour-blind-friendly atom colours (no pure red next to green).
_PALETTE = {6: (0.13, 0.13, 0.13), 7: (0.17, 0.36, 0.80), 8: (0.82, 0.22, 0.20),
            16: (0.78, 0.60, 0.05), 9: (0.11, 0.56, 0.66), 17: (0.11, 0.56, 0.66),
            35: (0.55, 0.30, 0.15), 15: (0.90, 0.50, 0.00), 0: (0.35, 0.35, 0.35)}


def _with_3d_stereo(m, sel):
    """Copy the 3D coordinates of the modelled ligand onto `m` (matched by atom
    name) and assign chirality / double-bond geometry from them."""
    pos = {}
    for a in cmd.get_model(sel).atom:
        pos[a.name] = a.coord
    if not all(a.HasProp("name") and a.GetProp("name") in pos for a in m.GetAtoms()):
        return m
    conf = Chem.Conformer(m.GetNumAtoms())
    for a in m.GetAtoms():
        conf.SetAtomPosition(a.GetIdx(), [float(x) for x in pos[a.GetProp("name")]])
    m = Chem.Mol(m)
    m.RemoveAllConformers()
    cid = m.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(m, confId=cid)
    m.RemoveAllConformers()
    return m


def structure_2d(sc, path, style="halo", title=None, size=(1600, 1200)):
    """Clean, publication-style 2D structure of the ligand.

    style="clean": structure only (stereo wedges from the 3D pose; a covalent
                   attachment to the protein is shown as a labelled bond).
    style="halo":  + a soft glow on the atoms that make polar contacts with the
                   protein, without lines or residue bubbles (default).
    style="full":  the detailed interaction map (interaction_map)."""
    if style == "full":
        return interaction_map(sc, path, size=size, title=title)
    W, H = size
    mol, origin = ligand_mol(sc.lig_resn, "lig")
    if mol is None:
        return None
    mol = _with_3d_stereo(mol, "lig")
    name_to_idx = {a.GetProp("name"): a.GetIdx() for a in mol.GetAtoms() if a.HasProp("name")}

    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    try:
        rdDepictor.StraightenDepiction(mol)
    except Exception:
        pass

    # covalent attachment: a bond to a labelled stub (e.g. "Cys145"), placed after the
    # layout in the most open direction so it never lands on the molecule
    cov = [it for it in sc.inters if it.kind == "covalent" and it.lig_atom in name_to_idx]
    if cov:
        conf = mol.GetConformer()
        P = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
                      for i in range(mol.GetNumAtoms())])
        rw = Chem.RWMol(mol)
        stubs = []
        for it in cov:
            ai = name_to_idx[it.lig_atom]
            best, best_d = None, -1
            for ang in np.radians(np.arange(0, 360, 10)):
                q = P[ai] + 1.5 * np.array([np.cos(ang), np.sin(ang)])
                dmin = np.min(np.linalg.norm(np.delete(P, ai, axis=0) - q, axis=1))
                if dmin > best_d:
                    best, best_d = q, dmin
            d = Chem.Atom(0)
            d.SetProp("atomLabel", _res_label(it.residue))
            di = rw.AddAtom(d)
            rw.AddBond(ai, di, Chem.BondType.SINGLE)
            stubs.append((di, best))
            P = np.vstack([P, best])
        mol = rw.GetMol()
        Chem.SanitizeMol(mol, catchErrors=True)
        conf2 = Chem.Conformer(mol.GetNumAtoms())
        for i in range(mol.GetNumAtoms()):
            conf2.SetAtomPosition(i, [float(P[i][0]), float(P[i][1]), 0.0])
        conf2.Set3D(False)
        mol.RemoveAllConformers()
        mol.AddConformer(conf2, assignId=True)

    mol = rdMolDraw2D.PrepareMolForDrawing(mol, kekulize=True, addChiralHs=True, wedgeBonds=True)

    contacts = {}
    if style == "halo":
        soft = (0.80, 0.88, 0.97)        # pale blue glow
        for it in sc.inters:
            if it.kind in ("hydrophobic", "covalent"):
                continue
            names = it.ring_atoms or [it.lig_atom]
            for n in names:
                if n in name_to_idx:
                    contacts[name_to_idx[n]] = soft

    d2d = rdMolDraw2D.MolDraw2DCairo(W, H)
    o = d2d.drawOptions()
    o.clearBackground = True
    o.padding = 0.06
    o.bondLineWidth = 3
    o.scaleBondWidth = False
    o.multipleBondOffset = 0.16
    o.additionalAtomLabelPadding = 0.12
    o.fixedBondLength = 64
    o.minFontSize = 26
    o.maxFontSize = 40
    o.annotationFontScale = 0.7
    o.addStereoAnnotation = False
    o.unspecifiedStereoIsUnknown = False
    o.fillHighlights = True
    o.highlightRadius = 0.5
    o.updateAtomPalette(_PALETTE)
    d2d.DrawMolecule(mol, highlightAtoms=list(contacts), highlightAtomColors=contacts,
                     highlightBonds=[], highlightAtomRadii={i: 0.5 for i in contacts})
    d2d.FinishDrawing()
    img = Image.open(io.BytesIO(d2d.GetDrawingText())).convert("RGB")

    # crop to the drawing, then add an optional title and a one-line key
    arr = np.asarray(img.convert("L"))
    ys, xs = np.where(arr < 248)
    m = 40
    body = img.crop((max(0, xs.min() - m), max(0, ys.min() - m),
                     min(W, xs.max() + m), min(H, ys.max() + m)))
    f_t, f_k = font(40, "bold"), font(26, "regular")
    key = "Shaded: atoms in polar contact with the protein" if contacts else ""
    top = 80 if title else 16
    bottom = 64 if key else 16
    tmp = ImageDraw.Draw(body)
    tw = tmp.textbbox((0, 0), title, font=f_t)[2] + 60 if title else 0
    CW = max(body.width, tw)
    out = Image.new("RGB", (CW, body.height + top + bottom), "white")
    out.paste(body, ((CW - body.width) // 2, top))
    d = ImageDraw.Draw(out)
    if title:
        d.text((30, 20), title, font=f_t, fill=_hex("#1F1F1F"))
    if key:
        kw = d.textbbox((0, 0), key, font=f_k)[2]
        x, y = (CW - kw - 44) // 2, out.height - bottom + 14
        d.ellipse([x, y + 2, x + 28, y + 30], fill=tuple(int(c * 255) for c in (0.80, 0.88, 0.97)))
        d.text((x + 44, y), key, font=f_k, fill=_hex("#555555"))
    out.save(path, dpi=(300, 300))
    return path

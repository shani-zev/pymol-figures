"""Scene setup and still-figure recipes."""
import json
import os

import numpy as np
from PIL import Image
from pymol import cmd

from . import annotate, interactions, ligand, loader, styles, views
from .styles import hex_color

OBJ = "prot"
BALL = 0.26   # sphere scale of the ball-and-stick ligand


class Scene:
    def __init__(self, src, ligand_spec=None, chains=None, remove=None, style="nature",
                 scheme="chain", cutoff=4.5, view_mode="auto", highlight=None,
                 label_style="one", title=None, subtitle=None, keep_waters=False,
                 show_hydrophobic=False, max_labels=14, out="out", mode="article",
                 ligand_name=None, charge_surface=False, poster=False, cell=False):
        self.src, self.ligand_spec, self.chains, self.remove = src, ligand_spec, chains, remove
        self.style, self.scheme, self.cutoff, self.view_mode = style, scheme, cutoff, view_mode
        self.highlight = [h.strip().upper() for h in (highlight or []) if h.strip()]
        self.label_style, self.title, self.subtitle = label_style, title, subtitle
        self.keep_waters, self.show_hydrophobic, self.max_labels = keep_waters, show_hydrophobic, max_labels
        self.out = out
        # "article": every pocket residue, distances, full legend.
        # "commercial": only residues that make real contacts, few big labels, clean look.
        self.mode, self.ligand_name, self.charge_surface = mode, ligand_name, charge_surface
        self.poster, self.cell = poster, cell
        self.simple = mode == "commercial"
        if self.simple:
            self.show_hydrophobic = False
            self.max_labels = min(self.max_labels, 6)
        os.makedirs(out, exist_ok=True)
        self.setup()

    # ------------------------------------------------------------------ setup
    def setup(self):
        cmd.reinitialize()
        styles.reset_registry()
        self.S = styles.global_settings(self.style)
        if self.poster:
            cmd.set("ray_trace_mode", 3)       # flat colours + thick outlines (poster style)
        self.name = loader.load(self.src, OBJ, self.chains, self.remove, self.keep_waters)
        self.lig, self.lig_resn = ligand.detect(OBJ, self.ligand_spec)
        self.metals = ligand.nearby_metals(OBJ, self.lig) if self.lig else None
        if self.lig:
            cmd.select("lig", self.lig)
            self.inters, pocket = interactions.detect(OBJ, "lig", self.cutoff, self.metals)
            cmd.select("pocket", pocket)
            for it in self.inters:
                if it.kind == "covalent":
                    cmd.bond(f"{OBJ} and index {it.idx1}", f"{OBJ} and index {it.idx2}")
            self.lig_center = views.coords("lig").mean(0)
        else:
            self.inters, self.lig_center = [], None
        if self.metals:
            cmd.select("mf_metals", self.metals)
        interactions.to_csv(self.inters, os.path.join(self.out, "interactions.csv"))
        self.summary()

    def summary(self):
        info = {
            "structure": self.name,
            "ligand": self.lig_resn,
            "chains": cmd.get_chains(f"{OBJ} and polymer"),
            "n_residues": cmd.count_atoms(f"{OBJ} and polymer and name CA"),
            "interactions": [dict(type=i.kind, residue=i.residue, ligand_atom=i.lig_atom,
                                  residue_atom=i.res_atom, distance=round(i.distance, 2))
                             for i in self.inters],
        }
        with open(os.path.join(self.out, "summary.json"), "w") as fh:
            json.dump(info, fh, indent=2)
        print(f"[molfig] {self.name}: ligand={self.lig_resn} "
              f"interactions={len([i for i in self.inters if i.kind != 'hydrophobic'])} "
              f"(+{len([i for i in self.inters if i.kind == 'hydrophobic'])} hydrophobic)")
        return info

    # ------------------------------------------------------------ appearance
    def _base(self):
        cmd.hide("everything")
        cmd.unset("stick_color", OBJ)
        cmd.delete("int_*")
        cmd.delete("_c*")
        cmd.delete("pocket_surf")
        styles.color_protein(OBJ, self.scheme, self.style)
        cmd.show("cartoon", f"{OBJ} and polymer")
        cmd.set("cartoon_transparency", 0.0)
        cmd.set("transparency", self.S["surface_alpha"])

    def style_overview(self, surface=True, ligand_rep="spheres"):
        self._base()
        if surface:
            cmd.create("surf_obj", f"{OBJ} and polymer")
            cmd.hide("everything", "surf_obj")
            cmd.show("surface", "surf_obj")
            cmd.color(hex_color(self.S["surface_c"]), "surf_obj")
            cmd.set("transparency", self.S["surface_alpha"], "surf_obj")
        if self.lig:
            cmd.show(ligand_rep, "lig")
            if ligand_rep == "spheres":
                cmd.set("sphere_scale", 1.0, "lig")
            styles.color_by_element("lig", self.S["ligand_c"])
            cmd.set("stick_radius", 0.3, "lig")
        if self.cell:
            cmd.set("cell_color", hex_color("#444444"))
            cmd.show("cell", OBJ)
        if self.metals:
            cmd.show("spheres", "mf_metals")
            cmd.set("sphere_scale", 0.9, "mf_metals")
            cmd.color(hex_color("#8C6BB1"), "mf_metals")

    def style_pocket(self, surface=None, cartoon_alpha=0.45, show_ligand=True):
        """surface=None -> on in commercial mode (pocket surface within 9 A, 0.45 transparent)."""
        if surface is None:
            surface = self.simple
        self._base()
        cmd.delete("surf_obj")
        cmd.set("cartoon_transparency", 0.6 if self.simple else cartoon_alpha)
        styles.color_context(OBJ, self.style)
        if not self.lig:
            return
        key = self.key_residue_sels()
        if self.simple and key:
            cmd.show("sticks", f"({' or '.join(key)}) and not name N+C+O")
        else:
            cmd.show("sticks", "pocket and not name N+C+O")
        # backbone atoms that actually interact
        for it in self.inters:
            if it.res_atom in ("N", "O", "C", "CA") and it.kind in ("hbond", "salt_bridge", "metal"):
                cmd.show("sticks", f"byres ({OBJ} and index {it.idx2})")
        cmd.set("stick_radius", 0.2 if self.simple else 0.16, "pocket")
        styles.color_by_element("pocket and not name CA", self.S["pocket_c"])
        cmd.set("stick_color", hex_color(self.S["pocket_c"]), "pocket and name CA")
        if key:
            ks = " or ".join(key)
            styles.color_by_element(f"({ks}) and not name CA", self.S["highlight_c"])
            cmd.set("stick_color", hex_color(self.S["highlight_c"]), f"({ks}) and name CA")
        if show_ligand:                         # ball-and-stick ligand
            cmd.show("sticks", "lig")
            cmd.show("spheres", "lig")
        cmd.set("stick_radius", 0.16, "lig")
        styles.color_by_element("lig", self.S["ligand_c"])
        cmd.set("sphere_scale", BALL, "lig")
        if self.metals:
            cmd.show("spheres", "mf_metals")
            cmd.set("sphere_scale", 0.45, "mf_metals")
            cmd.color(hex_color("#8C6BB1"), "mf_metals")
        if show_ligand:
            interactions.draw(self.inters, show_hydrophobic=self.show_hydrophobic)
        if surface:
            # only residues within 9 A of the ligand, multi-layer transparency, no cavities
            radius = 9.0 if self.simple else self.cutoff + 2
            cmd.create("pocket_surf", f"{OBJ} and polymer")
            cmd.hide("everything", "pocket_surf")
            cmd.set("surface_cavity_mode", 1, "pocket_surf")   # clean pocket: no inner walls
            self._surf_sel = f"pocket_surf and (byres (pocket_surf within {radius} of lig))"
            cmd.show("surface", self._surf_sel)
            cmd.set("transparency", 0.45 if self.simple else 0.82, "pocket_surf")
            cmd.color(hex_color(self.S["surface_c"]), "pocket_surf")
            if self.charge_surface:
                self.color_charge("pocket_surf")

    def color_charge(self, obj):
        """Softened charge surface: pale blue (+) / pale red (-) on charged side chains.
        A simple stand-in for electrostatics that non-chemists read as 'chemical fit'."""
        cmd.color(hex_color("#F2F2F2"), obj)
        cmd.color(hex_color("#9DB8E8"), f"{obj} and ((resn LYS and name NZ+CE) or "
                                        f"(resn ARG and name NE+CZ+NH1+NH2))")
        cmd.color(hex_color("#EBA3A3"), f"{obj} and ((resn ASP and name CG+OD1+OD2) or "
                                        f"(resn GLU and name CD+OE1+OE2))")

    def dash_pairs(self):
        return [(it.p1, it.p2) for it in self.inters if it.kind != "hydrophobic"]

    # ---------------------------------------------------------------- labels
    def key_residue_sels(self):
        names = interactions.key_residues(self.inters, include_hydrophobic=False)
        names = names + [h for h in self.highlight]
        sels = []
        for r in names:
            sel = self._res_sel(r)
            if sel and cmd.count_atoms(sel):
                sels.append(sel)
        return sels

    def _res_sel(self, label):
        """'ASP113(A)' / 'D113' / '113' -> selection."""
        import re
        m = re.match(r"([A-Za-z]{0,3})(-?\d+[A-Z]?)(?:\((\w)\))?$", label.strip())
        if not m:
            return None
        resn, resi, ch = m.groups()
        sel = f"{OBJ} and polymer and resi {resi}"
        if ch:
            sel += f" and chain {ch}"
        if resn and len(resn) == 3:
            sel += f" and resn {resn}"
        elif resn and len(resn) == 1:
            three = [k for k, v in annotate.THREE_TO_ONE.items() if v == resn.upper()]
            if three:
                sel += f" and resn {'+'.join(three)}"
        return f"({sel})"

    def label_items(self, which="all"):
        items = []
        if not self.lig:
            return items
        if self.simple:
            which = "key"
        # commercial: label only residues drawn as sticks (polar contacts + highlights)
        ranked = interactions.key_residues(self.inters, include_hydrophobic=not self.simple)
        hl = [self._res_sel(h) for h in self.highlight]
        hl_keys = set()
        for s in hl:
            if s:
                cmd.iterate(f"{s} and name CA", "k.add((chain, resi))", space={"k": hl_keys})
        polar = set(interactions.key_residues(self.inters, include_hydrophobic=False))
        hl_sel = " or ".join(x for x in hl if x)
        model = cmd.get_model(f"(pocket{' or ' + hl_sel if hl_sel else ''}) and polymer and not hydro")
        res = {}
        for a in model.atom:
            res.setdefault((a.chain, a.resi, a.resn), []).append(a)
        order = []
        for r in ranked:
            for k in res:
                if interactions._resname(type("A", (), dict(resn=k[2], resi=k[1], chain=k[0]))) == r:
                    order.append(k)
        order += [k for k in res if k[:2] in hl_keys and k not in order]
        if which == "all":
            order += [k for k in res if k not in order]
        order = order[: self.max_labels]
        for k in order:
            atoms = res[k]
            ca = next((a for a in atoms if a.name == "CA"), atoms[0])
            ca_xyz = np.array(ca.coord)
            sc = [a for a in atoms if a.name not in ("N", "C", "O", "CA")]
            tip = max(sc, key=lambda a: np.linalg.norm(np.array(a.coord) - ca_xyz)) if sc else ca
            anchor = (np.array(tip.coord) + ca_xyz) / 2 if sc else ca_xyz
            rn = interactions._resname(type("A", (), dict(resn=k[2], resi=k[1], chain=k[0])))
            is_key = rn in polar or k[:2] in hl_keys
            items.append(dict(text=annotate.residue_text(k[2], k[1], self.label_style),
                              anchor=anchor, toward=self.lig_center,
                              color=self.S["label"] if is_key else "#6B6B6B"))
        return items

    def legend_entries(self):
        kinds = []
        for it in self.inters:
            if it.kind == "hydrophobic" and not self.show_hydrophobic:
                continue
            if it.kind not in kinds:
                kinds.append(it.kind)
        lname = self.ligand_name if (self.simple and self.ligand_name) else f"Ligand ({self.lig_resn})"
        e = [(lname, self.S["ligand_c"], "swatch")] if self.lig else []
        e += [(interactions.NAMES[k], interactions.COLORS[k], "line" if k == "covalent" else "dash")
              for k in kinds]
        if self.metals:
            e.append(("Metal ion", "#8C6BB1", "dot"))
        if self.charge_surface:
            e += [("Positive surface", "#9DB8E8", "swatch"), ("Negative surface", "#EBA3A3", "swatch")]
        return e

    # ---------------------------------------------------------------- render
    def _trim_surface(self, v):
        """Keep the pocket surface only behind the ligand (a cradle), so it never
        veils the ligand or the residues in front of it."""
        if not (self.lig and "pocket_surf" in cmd.get_names("objects")
                and getattr(self, "_surf_sel", None)):
            return
        cmd.show("surface", self._surf_sel)
        v = np.asarray(v, float)
        R = v[0:9].reshape(3, 3)
        lz = float(((views.coords("lig") - v[12:15]) @ R[:, 2]).mean())
        m = cmd.get_model(self._surf_sel)
        front = [a.index for a in m.atom
                 if float((np.asarray(a.coord) - v[12:15]) @ R[:, 2]) > lz]
        for i in range(0, len(front), 400):
            cmd.hide("surface", "pocket_surf and index " + "+".join(map(str, front[i:i + 400])))
        # key residues drawn as sticks: no surface patch over them
        for ks in self.key_residue_sels():
            cmd.hide("surface", "pocket_surf and " + ks.replace(f"{OBJ} and", "pocket_surf and"))

    def render(self, path, w, h, view=None, labels=None, legend=False, title=False,
               letter=None, label_alpha=1.0, ray=True):
        if view is not None:
            cmd.set_view(view)
        v = cmd.get_view()
        self._trim_surface(v)
        tmp = path + ".raw.png"
        cmd.png(tmp, w, h, ray=1 if ray else 0)
        img = Image.open(tmp).convert("RGBA")
        if img.size != (w, h):
            img = img.resize((w, h), Image.LANCZOS)
        os.remove(tmp)
        if labels:
            avoid = views.coords("lig") if self.lig else None
            annotate.draw_labels(img, v, labels, halo="#FFFFFF" if self.style != "dark" else "#000000",
                                 avoid_points=avoid, alpha=label_alpha,
                                 size=max(18, int(h * 0.04)) if self.simple else None)
        if legend:
            annotate.legend(img, self.legend_entries(), corner="br",
                            bg=("#FFFFFF" if self.style != "dark" else "#111111"),
                            fg=self.S["label"],
                            size=max(16, int(h * 0.03)) if self.simple else None)
        if title and self.title:
            annotate.title(img, self.title, self.subtitle, color=self.S["label"])
        if letter:
            annotate.panel_letter(img, letter, color=self.S["label"])
        if path:
            img.convert("RGB").save(path, dpi=(300, 300))
        return img


# ====================================================================== recipes
def before(src, path, w=1600, h=1200, view=None):
    """What you get by simply opening the file in PyMOL and saving an image
    (default representation and colours, no cleaning). With `view`, the same
    camera as the 'after' figure is used for a like-for-like comparison."""
    cmd.reinitialize()
    p, _ = loader.resolve_source(src)
    cmd.load(p, "raw")
    cmd.orient("raw")
    if view is not None:
        cmd.set_view(view)
    # default settings, ray-traced (headless non-ray capture is limited to the viewport size)
    cmd.png(path, w, h, ray=1)
    return path


def overview(sc, path, w=2400, h=1800, view=None, letter=None, title=True, auto_aspect=True):
    sc.style_overview()
    if view is None:
        views.overview_view(OBJ, "lig" if sc.lig else None, sc.view_mode)
        if auto_aspect:
            ar = views.natural_aspect(f"{OBJ} and polymer")
            side = max(w, h)
            w, h = (side, int(side / ar)) if ar >= 1 else (int(side * ar), side)
        top = 0.1 if (title and sc.title) else 0.05
        view = views.fit_view(f"{OBJ} and polymer", w / h, margin=top)
    if sc.cell and _cell_corners():
        view = views.fit_view(f"{OBJ} or mf_cellbox", w / h, margin=0.05)   # frame the unit cell too
    sc.render(path, w, h, view, legend=False, title=title, letter=letter)
    sc.last_overview = (view, w, h)
    return view


def _cell_corners():
    """Pseudo-atoms at the 8 unit-cell corners (object mf_cellbox, hidden) for framing."""
    sym = cmd.get_symmetry(OBJ)
    if not sym or not sym[0] or sym[0] <= 1.0:
        return False
    a, b, c = sym[0:3]
    al, be, ga = np.radians(sym[3:6])
    v = np.sqrt(1 - np.cos(al) ** 2 - np.cos(be) ** 2 - np.cos(ga) ** 2
                + 2 * np.cos(al) * np.cos(be) * np.cos(ga))
    M = np.array([[a, b * np.cos(ga), c * np.cos(be)],
                  [0, b * np.sin(ga), c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)],
                  [0, 0, c * v / np.sin(ga)]])
    cmd.delete("mf_cellbox")
    for i in (0, 1):
        for j in (0, 1):
            for k in (0, 1):
                cmd.pseudoatom("mf_cellbox", pos=list(map(float, M @ np.array([i, j, k]))))
    cmd.hide("everything", "mf_cellbox")
    return True


def pocket(sc, path, w=2400, h=1800, view=None, letter=None, legend=True, surface=None,
           which_labels="all"):
    if not sc.lig:
        return None
    sc.style_pocket(surface=surface)
    if view is None:
        views.pocket_view(OBJ, "lig", "pocket", sc.dash_pairs())
        view = pocket_fit(sc, w / h)
    v = view
    sc.render(path, w, h, v, labels=sc.label_items(which_labels), legend=legend, letter=letter)
    return v


def pocket_rotated(sc, path, w=2400, h=1200, degrees=90):
    """Two views of the binding site, the second turned 90 deg about Y, with a
    rotation arrow between them - shows contacts hidden in a single view."""
    if not sc.lig:
        return None
    from .compose import rotation_pair
    out = os.path.dirname(path)
    pw = (w - int(w * 0.08)) // 2
    a, b = os.path.join(out, "_rot_a.png"), os.path.join(out, "_rot_b.png")
    v0 = pocket(sc, a, pw, h, legend=False)
    cmd.set_view(v0)
    cmd.turn("y", degrees)
    v1 = pocket_fit(sc, pw / h)
    sc.render(b, pw, h, v1, labels=sc.label_items(), legend=True)
    rotation_pair(a, b, path, f"{degrees}°", gap=w - 2 * pw)
    for f in (a, b):
        os.remove(f)
    return path


def apo_holo(sc, out_dir, w=1920, h=1080):
    """Same camera, protein alone (apo) and with the ligand bound (holo): two slides
    for a PowerPoint Morph/Fade. (Apo = ligand hidden, not a separate apo structure.)"""
    if not sc.lig:
        return []
    sc.style_pocket()
    views.pocket_view(OBJ, "lig", "pocket", sc.dash_pairs())
    v = pocket_fit(sc, w / h)
    holo = os.path.join(out_dir, "holo.png")
    sc.render(holo, w, h, v, labels=sc.label_items(), legend=True)
    sc.style_pocket(show_ligand=False)
    apo = os.path.join(out_dir, "apo.png")
    sc.render(apo, w, h, v, labels=sc.label_items())
    return [apo, holo]


def grayscale(paths, sc=None):
    """'Black-and-white test': write *_grayscale.png next to each figure and report
    colour pairs that differ only in hue."""
    made = []
    for p in paths:
        if p and os.path.exists(p):
            g = p[:-4] + "_grayscale.png"
            Image.open(p).convert("L").save(g, dpi=(300, 300))
            made.append(g)
    if sc is not None:
        for w in styles.grayscale_check(sc.style):
            print("[molfig] grayscale warning:", w)
    return made


def pocket_fit(sc, aspect, margin=0.1, clip_front=4.0):
    """Frame ligand + labelled residues, keep the front clip just ahead of the ligand."""
    v = views.fit_view(f"lig or ((pocket and not name N+C+O) within 7 of lig)", aspect, margin=margin)
    lig = views.coords("lig")
    R = np.asarray(v[0:9]).reshape(3, 3)
    front = float(((lig - np.asarray(v[12:15])) @ R[:, 2]).max())
    v[15] = max(1.0, -v[11] - (front + clip_front))
    cmd.set_view(v)
    return v


def multipanel(sc, path, panel=1200):
    """A: overview, B: rotated 90 deg, C: top view, D: binding pocket."""
    out = os.path.dirname(path)
    files = []
    sc.style_overview()
    v0 = views.overview_view(OBJ, "lig" if sc.lig else None, sc.view_mode)
    variants = [("A", v0), ("B", views.rotated(v0, "y", 90)), ("C", views.rotated(v0, "x", 90))]
    for letter, v in variants:
        f = os.path.join(out, f"_panel_{letter}.png")
        cmd.set_view(v)
        views.fit_view(f"{OBJ} and polymer", 1.0, margin=0.08)
        sc.render(f, panel, panel, letter=letter)
        files.append(f)
    if sc.lig:
        f = os.path.join(out, "_panel_D.png")
        pocket(sc, f, panel, panel, letter="D", legend=True)
        files.append(f)
    from .compose import grid
    grid(files, path, cols=2 if len(files) == 4 else len(files), bg=sc.S["bg"])
    for f in files:
        os.remove(f)
    return path


def zoom_series(sc, out_dir, n=4, size=1200):
    """Overview -> pocket in n still steps (for slides / carousels)."""
    sc.style_overview()
    views.overview_view(OBJ, "lig" if sc.lig else None, sc.view_mode)
    v0 = views.fit_view(f"{OBJ} and polymer", 1.0)
    if not sc.lig:
        return []
    sc.style_pocket()
    views.pocket_view(OBJ, "lig", "pocket", sc.dash_pairs())
    v1 = pocket_fit(sc, 1.0)
    paths = []
    for k in range(n):
        t = k / (n - 1)
        v = views.interpolate(v0, v1, views.ease(t))
        if t < 0.5:
            sc.style_overview(ligand_rep="spheres")
        else:
            sc.style_pocket()
        p = os.path.join(out_dir, f"zoom_{k + 1}.png")
        sc.render(p, size, size, v, labels=sc.label_items() if t == 1 else None)
        paths.append(p)
    return paths


# ================================================================ PyMOL session
def save_session(sc, path):
    """Save a .pse with two scenes the user can flip through in PyMOL (PgUp/PgDn):
    1_overview      whole protein, surface, ligand spheres
    2_active_site   pocket residues, ligand sticks, interaction dashes, labels
    Interaction dashes are grouped per type under 'interactions'."""
    from .annotate import THREE_TO_ONE
    # ---------- active site
    sc.style_pocket()
    cmd.hide("cartoon", OBJ)
    cmd.delete("context")
    cmd.create("context", f"{OBJ} and polymer")
    cmd.hide("everything", "context")
    cmd.show("cartoon", "context")
    styles.color_context("context", sc.style)
    cmd.set("cartoon_transparency", 0.45, "context")
    cmd.set("cartoon_transparency", 0.0)
    if sc.lig:
        sels = []
        key = sc.key_residue_sels()
        if key:
            ks = " or ".join(key)
            # label at CB (CA for glycine)
            sels = [f"(({ks}) and name CB)", f"(({ks}) and resn GLY and name CA)"]
        if sels:
            cmd.alter(" or ".join(sels), "label = '%s%s' % (one.get(resn, resn), resi)",
                      space={"one": THREE_TO_ONE})
            cmd.show("labels", " or ".join(sels))
        for kind in interactions.NAMES:
            members = cmd.get_names("objects", 0, f"int_{kind}_*")
            if members:
                cmd.group(f"interactions.{kind}", " ".join(members))
        cmd.group("interactions", "interactions.*")
    for k, v in {"label_size": 18, "label_font_id": 7, "label_color": "black",
                 "label_outline_color": "white", "float_labels": 1, "label_position": (0, 0, 2.5)}.items():
        cmd.set(k, v)
    views.pocket_view(OBJ, "lig", "pocket", sc.dash_pairs()) if sc.lig else None
    if sc.lig:
        pocket_fit(sc, 4 / 3)
        cmd.scene("2_active_site", "store")
    # ---------- overview
    cmd.disable("context")
    cmd.disable("interactions")
    for o in cmd.get_names("objects", 0, "int_*") + cmd.get_names("objects", 0, "_c*"):
        cmd.disable(o)
    cmd.hide("labels")
    cmd.hide("sticks", OBJ)
    cmd.show("cartoon", f"{OBJ} and polymer")
    styles.color_protein(OBJ, sc.scheme, sc.style)
    cmd.delete("surf_obj")
    cmd.create("surf_obj", f"{OBJ} and polymer")
    cmd.hide("everything", "surf_obj")
    cmd.show("surface", "surf_obj")
    cmd.color(hex_color(sc.S["surface_c"]), "surf_obj")
    cmd.set("transparency", sc.S["surface_alpha"], "surf_obj")
    if sc.lig:
        cmd.show("spheres", "lig")
        cmd.set("sphere_scale", 1.0, "lig")
    views.overview_view(OBJ, "lig" if sc.lig else None, sc.view_mode)
    views.fit_view(f"{OBJ} and polymer", 4 / 3, margin=0.05)
    cmd.scene("1_overview", "store")
    # order and open on the overview
    if sc.lig:
        cmd.scene_order("1_overview 2_active_site")
    cmd.scene("1_overview", "recall")
    cmd.set("scene_buttons", 1)
    cmd.order("prot surf_obj context interactions", location="top")
    cmd.save(path)
    return path

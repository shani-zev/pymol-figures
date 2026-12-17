"""Command line interface.

    python -m molfig 2RH1 --ligand CAU --view membrane --recipes all
    python -m molfig complex.pdb --preset presets/my.yml --out out/mine
"""
import argparse
import os
import shutil
import time

RECIPES = ["before", "overview", "pocket", "pocket90", "map2d", "panels", "zoom", "story", "compare",
           "apoholo", "gray",
           "session", "spin", "fly", "wipe"]


PRESET_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "presets")


def _find_preset(name):
    """Accept a path, or a bundled preset name such as 'sarscov2'."""
    if os.path.exists(name):
        return name
    for cand in (os.path.join(PRESET_DIR, name), os.path.join(PRESET_DIR, name + ".yml")):
        if os.path.exists(cand):
            return cand
    raise SystemExit(f"preset not found: {name} (bundled: "
                     + ", ".join(f[:-4] for f in sorted(os.listdir(PRESET_DIR))) + ")")


def parse(argv=None):
    p = argparse.ArgumentParser(prog="molfig", description="Publication-quality PyMOL figures")
    p.add_argument("source", nargs="?", help="PDB ID (e.g. 6LU7) or path to .pdb/.cif")
    p.add_argument("--preset", help="YAML file with any of these options, or a bundled preset "
                                    "name: gpcr, sarscov2, cotb2")
    p.add_argument("--ligand", help="RESN, RESN:CHAIN or RESN:CHAIN:RESI (default: auto)")
    p.add_argument("--chains", help="keep only these chains, e.g. A or A,B")
    p.add_argument("--remove", help="PyMOL selection to delete (e.g. fusion protein)")
    p.add_argument("--mode", default="article", choices=["article", "commercial"],
                   help="article: full detail (all pocket residues, distances); commercial: "
                        "simple and clean (key contacts only, big labels, no numbers)")
    p.add_argument("--map2d-style", default="halo", choices=["clean", "halo", "full"],
                   help="2D ligand figure: clean (structure only), halo (soft glow on atoms that "
                        "contact the protein, default) or full (detailed interaction map)")
    p.add_argument("--poster", action="store_true",
                   help="poster look: flat colours with thick outlines (ray_trace_mode 3)")
    p.add_argument("--cell", action="store_true",
                   help="draw the crystallographic unit cell in the overview")
    p.add_argument("--style", default="nature", choices=["nature", "pastel", "dark"])
    p.add_argument("--color", dest="scheme", default="chain", choices=["chain", "spectrum", "ss", "single"])
    p.add_argument("--view", dest="view_mode", default="auto", choices=["auto", "membrane", "ligand"])
    p.add_argument("--cutoff", type=float, default=4.5, help="pocket radius around ligand (A)")
    p.add_argument("--highlight", help="extra residues to emphasise, e.g. D113,N312")
    p.add_argument("--labels", dest="label_style", default="one", choices=["one", "three"])
    p.add_argument("--max-labels", type=int, default=14)
    p.add_argument("--hydrophobic", dest="show_hydrophobic", action="store_true",
                   help="also draw hydrophobic contacts as dashes")
    p.add_argument("--surface-pocket", dest="surface_pocket", action="store_const", const=True,
                   default=None, help="transparent pocket surface (default: on in commercial mode)")
    p.add_argument("--charge-surface", action="store_true",
                   help="colour the pocket surface by charge (pale blue +, pale red -); "
                        "use when charge drives binding")
    p.add_argument("--title")
    p.add_argument("--subtitle")
    p.add_argument("--ligand-name", help="display name of the ligand for the 2D map title")
    p.add_argument("--recipes", default="before,overview,pocket,map2d,panels,story,session",
                   help="comma list or 'all': " + ",".join(RECIPES))
    p.add_argument("--width", type=int, default=2400)
    p.add_argument("--height", type=int, default=1800)
    p.add_argument("--anim-size", type=int, default=1080)
    p.add_argument("--fast", action="store_true", help="fewer animation frames (preview)")
    p.add_argument("--out", help="output folder (default out/<name>)")
    a = p.parse_args(argv)
    if a.preset:
        import yaml
        with open(_find_preset(a.preset)) as fh:
            cfg = yaml.safe_load(fh) or {}
        defaults = {act.dest: act.default for act in p._actions}
        for k, v in cfg.items():
            k = {"view": "view_mode", "color": "scheme", "labels": "label_style",
                 "hydrophobic": "show_hydrophobic", "ligand-name": "ligand_name"}.get(k, k.replace("-", "_"))
            if getattr(a, k, None) in (None, defaults.get(k)):
                setattr(a, k, v)
    if not a.source:
        p.error("source (PDB ID or file) is required, either as argument or in the preset")
    return a


def main(argv=None):
    a = parse(argv)
    from . import figures, animate
    from .compose import STEPS, STEPS_SIMPLE, before_after, before_after_story, story

    recipes = RECIPES if a.recipes == "all" else [r.strip() for r in a.recipes.split(",")]
    name = os.path.splitext(os.path.basename(str(a.source)))[0].upper()
    out = a.out or os.path.join("out", name + ("_commercial" if a.mode == "commercial" else ""))
    steps = STEPS_SIMPLE if a.mode == "commercial" else STEPS
    os.makedirs(out, exist_ok=True)
    hl = a.highlight.split(",") if isinstance(a.highlight, str) else (a.highlight or [])
    t0 = time.time()
    made = []

    sc = figures.Scene(a.source, a.ligand, a.chains, a.remove, a.style, a.scheme, a.cutoff,
                       a.view_mode, hl, a.label_style, a.title, a.subtitle,
                       show_hydrophobic=a.show_hydrophobic, max_labels=a.max_labels, out=out,
                       mode=a.mode, ligand_name=a.ligand_name, charge_surface=a.charge_surface,
                       poster=a.poster, cell=a.cell)
    if a.charge_surface and a.surface_pocket is None:
        a.surface_pocket = True

    if any(r in recipes for r in ("overview", "before", "compare", "wipe")):
        p = os.path.join(out, "overview.png")
        figures.overview(sc, p, a.width, a.height, title=a.mode != "commercial")
        made.append(p)
    if any(r in recipes for r in ("before", "compare", "wipe")):
        v, w, h = getattr(sc, "last_overview", (None, a.width, a.height))
        made.append(figures.before(a.source, os.path.join(out, "before.png"), w, h, view=v))
        sc.setup()  # restore the styled scene
    if "pocket" in recipes and sc.lig:
        p = os.path.join(out, "pocket.png")
        figures.pocket(sc, p, a.width, a.height, surface=a.surface_pocket)
        made.append(p)
    if "pocket90" in recipes and sc.lig:
        p = os.path.join(out, "pocket_90.png")
        made.append(figures.pocket_rotated(sc, p, a.width, a.height * 2 // 3))
    if "apoholo" in recipes and sc.lig:
        made += figures.apo_holo(sc, out)
    map2d = os.path.join(out, "interactions_2d.png")
    if sc.lig and any(r in recipes for r in ("map2d", "story", "compare", "fly")):
        from . import ligand2d
        lname = a.ligand_name or sc.lig_resn
        t = f"{lname} ({sc.lig_resn}) · {sc.name}" if a.ligand_name else f"{sc.lig_resn} · {sc.name}"
        if a.mode == "commercial":
            t = f"How {lname} binds" if a.ligand_name else f"How {sc.lig_resn} binds"
        if a.map2d_style != "full":
            t = None if a.mode == "commercial" else (f"{lname} · {sc.name}" if a.ligand_name else t)
        if ligand2d.structure_2d(sc, map2d, style=a.map2d_style, title=t):
            made.append(map2d)
    have_map = os.path.exists(map2d) and sc.lig
    if "panels" in recipes:
        p = os.path.join(out, "panels.png")
        figures.multipanel(sc, p, panel=a.height // 3 * 2)
        made.append(p)
    if "zoom" in recipes:
        made += figures.zoom_series(sc, out, size=1200)
    ov, pk = os.path.join(out, "overview.png"), os.path.join(out, "pocket.png")
    if "story" in recipes and have_map and os.path.exists(pk):
        p = os.path.join(out, "story.png")
        made.append(story(ov, pk, map2d, p, steps=steps))
    if "compare" in recipes:
        p = os.path.join(out, "before_after.png")
        if have_map and os.path.exists(pk):
            before_after_story(os.path.join(out, "before.png"), ov, pk, map2d, p, steps=steps)
        else:
            before_after(os.path.join(out, "before.png"), ov, p, caption=a.title)
        made.append(p)
    n = a.anim_size
    if "wipe" in recipes:
        made += animate.wipe(os.path.join(out, "before.png"), os.path.join(out, "overview.png"),
                             os.path.join(out, "before_after_wipe"), n)
    if "spin" in recipes:
        made += animate.spin(sc, os.path.join(out, "spin"), n, n=48 if a.fast else 120)
    if "fly" in recipes:
        kw = dict(hold=8, travel=30, morph=12, rock=24) if a.fast else {}
        made += animate.flythrough(sc, os.path.join(out, "flythrough"), n,
                                   outro=map2d if have_map else None, **kw)
    if "session" in recipes:
        sc.setup()
        p = os.path.join(out, f"{sc.name}_session.pse")
        figures.save_session(sc, p)
        made.append(p)
    if "gray" in recipes:
        made += figures.grayscale([os.path.join(out, f) for f in
                                   ("overview.png", "pocket.png", "pocket_90.png", "holo.png")], sc)
    for d in os.listdir(out):
        if d.startswith("_frames_"):
            shutil.rmtree(os.path.join(out, d), ignore_errors=True)
    print(f"[molfig] done in {time.time() - t0:.0f}s ->")
    for m in made:
        print("   ", m)
    return made

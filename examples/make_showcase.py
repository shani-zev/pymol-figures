"""Build the before/after showcase (images + videos) for the three example systems.

    python examples/make_showcase.py                 # SARS-CoV-2, full quality
    python examples/make_showcase.py --only all      # all three systems
    python examples/make_showcase.py --fast          # quick preview

Outputs go to ./out/ and ./showcase/ in the current directory.
"""
import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from PIL import Image, ImageDraw  # noqa: E402

from molfig import cli  # noqa: E402
from molfig.annotate import font  # noqa: E402
from molfig.compose import before_after, hero, tag, _contain  # noqa: E402

SYSTEMS = [
    ("gpcr", "gpcr", "2RH1"),
    ("sarscov2", "sarscov2", "7SI9"),
    ("cotb2", "cotb2", "5GUE"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--only", default="sarscov2", help="gpcr | sarscov2 | cotb2 | all")
    ap.add_argument("--fly", default="gpcr,sarscov2,cotb2", help="systems that get a fly-through video")
    a = ap.parse_args()
    sc_dir = os.path.abspath("showcase")
    os.makedirs(sc_dir, exist_ok=True)
    rows = []
    for key, preset, pdb in SYSTEMS:
        if a.only != "all" and key != a.only:
            continue
        out = os.path.join("out", pdb)
        recipes = "overview,before,pocket,map2d,panels,story,compare,session,wipe"
        if key in a.fly.split(","):
            recipes += ",fly"
        args = ["--preset", preset, "--recipes", recipes, "--out", out]
        if a.fast:
            args.append("--fast")
        cli.main(args)

        h = os.path.join(out, "after_hero.png")
        hero(os.path.join(out, "overview.png"), os.path.join(out, "pocket.png"), h, size=(2400, 1200))
        for name in ("before_after.png", "story.png", "interactions_2d.png", "pocket.png"):
            src = os.path.join(out, name)
            if os.path.exists(src):
                with open(src, "rb") as fi, open(os.path.join(sc_dir, f"{key}_{name}"), "wb") as fo:
                    fo.write(fi.read())
        for ext in ("mp4", "gif"):
            for name in ("before_after_wipe", "flythrough"):
                src = os.path.join(out, f"{name}.{ext}")
                if os.path.exists(src):
                    dst = os.path.join(sc_dir, f"{name}_{key}.{ext}")
                    with open(src, "rb") as fi, open(dst, "wb") as fo:
                        fo.write(fi.read())
        rows.append((os.path.join(out, "before.png"), h))

    if len(rows) > 1:
        grid_all(rows, os.path.join(sc_dir, "before_after_all.png"))
    print("showcase ->", sc_dir)


def grid_all(rows, path, cell_h=560, header=110):
    """Rows of [Before | After] for every system."""
    wb, wa = int(cell_h * 1.25), int(cell_h * 1.8)
    W = wb + wa + 3 * 12
    H = header + len(rows) * (cell_h + 12) + 12
    canvas = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(canvas)
    f = font(44, "bold")
    t = "Default PyMOL  →  molfig"
    tw = d.textbbox((0, 0), t, font=f)[2]
    d.text(((W - tw) // 2, 30), t, font=f, fill=(30, 30, 30))
    for i, (b, a) in enumerate(rows):
        y = header + i * (cell_h + 12)
        canvas.paste(tag(_contain(Image.open(b), wb, cell_h, "black"), "Before"), (12, y))
        canvas.paste(tag(_contain(Image.open(a), wa, cell_h, "white"), "After", corner="tr"), (24 + wb, y))
    canvas.save(path, dpi=(300, 300))


if __name__ == "__main__":
    main()

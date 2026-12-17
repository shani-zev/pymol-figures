"""Animations: 360-degree spin, overview->pocket fly-through, before/after wipe.

Frames are ray-traced with PyMOL, annotated with Pillow, and written to
MP4 (H.264 via imageio-ffmpeg) and an optimised GIF.
"""
import os

import imageio.v2 as imageio
import numpy as np
from PIL import Image
from pymol import cmd

from . import views
from .figures import OBJ, pocket_fit
from .styles import hex_color


def write_video(frames, path_noext, fps=30, gif_size=540, gif_fps=15, gif=True):
    mp4 = path_noext + ".mp4"
    w = imageio.get_writer(mp4, fps=fps, codec="libx264", quality=8,
                           pixelformat="yuv420p", macro_block_size=8,
                           ffmpeg_log_level="error")
    for f in frames:
        w.append_data(np.asarray(f.convert("RGB")))
    w.close()
    out = [mp4]
    if gif:
        step = max(1, round(fps / gif_fps))
        small = [f.convert("RGB").resize((gif_size, int(gif_size * f.height / f.width)), Image.LANCZOS)
                 for f in frames[::step]]
        pal = small[len(small) // 2].quantize(colors=192, method=Image.MEDIANCUT)
        q = [s.quantize(palette=pal, dither=Image.FLOYDSTEINBERG) for s in small]
        g = path_noext + ".gif"
        q[0].save(g, save_all=True, append_images=q[1:], duration=int(1000 / gif_fps * step / step),
                  loop=0, optimize=True, disposal=1)
        out.append(g)
    return out


def _frames_dir(sc, name):
    d = os.path.join(sc.out, f"_frames_{name}")
    os.makedirs(d, exist_ok=True)
    return d


def spin(sc, path_noext, size=1080, n=120, axis="y", title=True):
    sc.style_overview()
    views.overview_view(OBJ, "lig" if sc.lig else None, sc.view_mode)
    v0 = views.fit_view(f"{OBJ} and polymer", 1.0, margin=0.04)
    # room for the rotation: use the largest extent in any direction
    R = np.asarray(v0[0:9]).reshape(3, 3)
    xyz = views.coords(f"{OBJ} and polymer") - np.asarray(v0[12:15])
    rad = float(np.linalg.norm(xyz @ R[:, [0, 2]] if axis == "y" else xyz @ R[:, [1, 2]], axis=1).max())
    x0, x1, y0, y1, _, _ = views.extents(f"{OBJ} and polymer", v0)
    hh = max(rad, (y1 - y0) / 2) * 1.08
    v0 = list(v0)
    v0[11] = -hh / np.tan(np.radians(cmd.get_setting_float("field_of_view") / 2))
    v0[15], v0[16] = max(1.0, -v0[11] - rad - 10), -v0[11] + rad + 10
    d = _frames_dir(sc, "spin")
    frames = []
    for k in range(n):
        cmd.set_view(v0)
        cmd.turn(axis, 360.0 * k / n)
        p = os.path.join(d, f"{k:04d}.png")
        frames.append(sc.render(p, size, size, title=title))
        print(f"\r[molfig] spin frame {k + 1}/{n}", end="", flush=True)
    print()
    return write_video(frames, path_noext)


def flythrough(sc, path_noext, size=1080, hold=24, travel=90, morph=36, rock=72, rock_deg=22,
               outro=None, outro_fade=24, outro_hold=60):
    """Overview -> zoom into the pocket while the representation morphs:
    surface fades, ligand spheres shrink to sticks, pocket residues and
    interaction dashes fade in, then labels appear and the camera rocks."""
    if not sc.lig:
        return spin(sc, path_noext, size)
    S = sc.S
    # final pocket scene (defines pocket colours/dashes) and its camera
    sc.style_pocket()
    views.pocket_view(OBJ, "lig", "pocket", sc.dash_pairs())
    v1 = pocket_fit(sc, 1.0)
    labels = sc.label_items()
    dash_objs = cmd.get_names("objects", 0, "int_*")
    # overview camera
    views.overview_view(OBJ, "lig", sc.view_mode)
    v0 = views.fit_view(f"{OBJ} and polymer", 1.0, margin=0.06)
    # add overview elements on top of the pocket scene
    cmd.create("surf_obj", f"{OBJ} and polymer")
    cmd.hide("everything", "surf_obj")
    cmd.show("surface", "surf_obj")
    cmd.color(hex_color(S["surface_c"]), "surf_obj")
    cmd.show("spheres", "lig")

    def state(t):
        """t in [0,1] over travel+morph."""
        a = min(1.0, t / 0.55)              # surface fade
        b = max(0.0, (t - 0.35) / 0.65)      # detail fade-in
        cmd.set("transparency", S["surface_alpha"] + (1 - S["surface_alpha"]) * a, "surf_obj")
        if a >= 0.999:
            cmd.disable("surf_obj")
        else:
            cmd.enable("surf_obj")
        # space-filling spheres shrink into the ball-and-stick balls
        from .figures import BALL
        cmd.set("sphere_scale", 1.0 - b * (1.0 - BALL), "lig")
        cmd.show("spheres", "lig")
        cmd.set("stick_transparency", 1 - b, "pocket and not lig")
        cmd.set("cartoon_transparency", 0.55 * b)
        for o in dash_objs:
            cmd.set("dash_transparency", 1 - b, o)
            if b <= 0.02:
                cmd.disable(o)
            else:
                cmd.enable(o)

    d = _frames_dir(sc, "fly")
    frames = []
    total = hold + travel + morph + rock
    k = 0

    def shot(view, label_alpha=0.0):
        nonlocal k
        p = os.path.join(d, f"{k:04d}.png")
        img = sc.render(p, size, size, view, labels=labels if label_alpha > 0 else None,
                        label_alpha=label_alpha, legend=label_alpha > 0.99)
        frames.append(img)
        k += 1
        print(f"\r[molfig] fly-through frame {k}/{total}", end="", flush=True)

    state(0)
    first = None
    for i in range(hold):
        if first is None:
            first = os.path.join(d, "hold.png")
            img = sc.render(first, size, size, v0)
        frames.append(img)
        k += 1
    for i in range(travel + morph):
        t = i / (travel + morph - 1)
        vt = min(1.0, i / (travel - 1)) if travel > 1 else 1.0
        state(t)
        shot(views.interpolate(v0, v1, views.ease(vt)))
    state(1.0)
    for i in range(rock):
        ang = rock_deg * np.sin(2 * np.pi * i / rock)
        cmd.set_view(v1)
        cmd.turn("y", ang)
        shot(cmd.get_view(), label_alpha=min(1.0, i / 12))
    print()
    cmd.delete("surf_obj")
    if outro and os.path.exists(outro):
        # cross-fade into the 2D interaction map
        from .compose import _contain
        last = frames[-1].convert("RGB")
        end = _contain(Image.open(outro), size, size, "white")
        for i in range(outro_fade):
            frames.append(Image.blend(last, end, (i + 1) / outro_fade))
        frames += [end] * outro_hold
    return write_video(frames, path_noext)


def wipe(before_path, after_path, path_noext, size=1080):
    from .compose import wipe_frames
    return write_video(wipe_frames(before_path, after_path, size), path_noext)

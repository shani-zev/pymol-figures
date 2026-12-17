"""Crisp 2D annotation (residue labels, legends, panel letters) drawn with Pillow
on top of ray-traced PyMOL images, with simple label collision avoidance."""
import os

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from .views import project

_FONT_CANDIDATES = {
    "bold": ["arialbd.ttf", "Arial Bold.ttf", "Helvetica-Bold.ttf", "DejaVuSans-Bold.ttf",
             "LiberationSans-Bold.ttf"],
    "regular": ["arial.ttf", "Arial.ttf", "Helvetica.ttf", "DejaVuSans.ttf",
                "LiberationSans-Regular.ttf"],
    "italic": ["ariali.ttf", "Arial Italic.ttf", "DejaVuSans-Oblique.ttf"],
}
_FONT_DIRS = [os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"),
              "/Library/Fonts", "/System/Library/Fonts", "/usr/share/fonts/truetype/dejavu",
              "/usr/share/fonts/truetype/liberation"]


def font(size, weight="bold"):
    for name in _FONT_CANDIDATES[weight]:
        for d in _FONT_DIRS:
            p = os.path.join(d, name)
            if os.path.exists(p):
                return ImageFont.truetype(p, size)
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            pass
    return ImageFont.load_default(size=size)


THREE_TO_ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
                "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
                "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
                "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U"}


def residue_text(resn, resi, style="one"):
    if style == "one":
        return f"{THREE_TO_ONE.get(resn, resn)}{resi}"
    return f"{resn.capitalize()}{resi}"


def _hex(h, alpha=255):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4)) + (alpha,)


def _overlaps(b, boxes, pad=3):
    x0, y0, x1, y1 = b
    for c in boxes:
        if x0 < c[2] + pad and x1 > c[0] - pad and y0 < c[3] + pad and y1 > c[1] - pad:
            return True
    return False


def draw_labels(img, view, items, color="#1F1F1F", halo="#FFFFFF", size=None,
                avoid_points=None, alpha=1.0, leader=True):
    """items: list of dicts {text, anchor(xyz), toward(xyz, optional), bold(bool), color}
    Labels are pushed away from `toward` (e.g. ligand centroid) and from each other."""
    W, H = img.size
    size = size or max(14, int(H * 0.026))
    f_b = font(size, "bold")
    layer = Image.new("RGBA", img.size, (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    boxes = []
    if avoid_points is not None and len(avoid_points):
        ap, _ = project(avoid_points, view, W, H)
        r = size * 0.35
        boxes += [(x - r, y - r, x + r, y + r) for x, y in ap]
    a = int(255 * alpha)
    placed = []
    for it in items:
        (px, py), = project(np.array([it["anchor"]]), view, W, H)[0]
        if not (0 <= px < W and 0 <= py < H):
            continue
        tw, th = d.textbbox((0, 0), it["text"], font=f_b)[2:]
        # preferred direction: away from the ligand centre
        if it.get("toward") is not None:
            (cx, cy), = project(np.array([it["toward"]]), view, W, H)[0]
            base = np.arctan2(py - cy, px - cx)
        else:
            base = -np.pi / 2
        best = None
        for rad in (0.9, 1.6, 2.4, 3.4):
            for k in range(12):
                ang = base + (k // 2 + (k % 2) * 0.5) * (np.pi / 6) * (1 if k % 2 == 0 else -1)
                r = rad * size
                cxl, cyl = px + np.cos(ang) * r, py + np.sin(ang) * r
                b = (cxl - tw / 2, cyl - th / 2, cxl + tw / 2, cyl + th / 2)
                if b[0] < 4 or b[1] < 4 or b[2] > W - 4 or b[3] > H - 4:
                    continue
                if not _overlaps(b, boxes):
                    best = (b, rad)
                    break
            if best:
                break
        if best is None:
            continue
        b, rad = best
        boxes.append(b)
        placed.append((it, b, (px, py), rad))
    stroke = max(2, size // 7)
    for it, b, (px, py), rad in placed:
        col = _hex(it.get("color", color), a)
        if leader and rad > 1.0:
            cx, cy = (b[0] + b[2]) / 2, (b[1] + b[3]) / 2
            v = np.array([cx - px, cy - py])
            n = np.linalg.norm(v)
            if n > 1:
                e = np.array([cx, cy]) - v / n * (min(b[2] - b[0], b[3] - b[1]) * 0.55)
                d.line([(px, py), tuple(e)], fill=_hex(it.get("color", color), int(a * 0.55)),
                       width=max(1, size // 12))
        d.text((b[0], b[1]), it["text"], font=f_b, fill=col,
               stroke_width=stroke, stroke_fill=_hex(halo, a))
    img.alpha_composite(layer) if img.mode == "RGBA" else img.paste(layer, (0, 0), layer)
    return img


def legend(img, entries, corner="bl", bg="#FFFFFF", fg="#1F1F1F", size=None, alpha=1.0):
    """entries: list of (label, hex_color, kind) where kind in {'dash','swatch','dot'}"""
    if not entries:
        return img
    W, H = img.size
    size = size or max(13, int(H * 0.022))
    f = font(size, "regular")
    pad = int(size * 0.7)
    sw = int(size * 1.9)
    rows = [(t, c, k) for t, c, k in entries]
    tw = max(ImageDraw.Draw(img).textbbox((0, 0), t, font=f)[2] for t, _, _ in rows)
    bw = pad * 3 + sw + tw
    bh = pad * 2 + len(rows) * int(size * 1.45)
    x0 = pad if "l" in corner else W - bw - pad
    y0 = H - bh - pad if "b" in corner else pad
    layer = Image.new("RGBA", img.size, (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a = int(255 * alpha)
    d.rounded_rectangle([x0, y0, x0 + bw, y0 + bh], radius=size // 2,
                        fill=_hex(bg, int(a * 0.85)), outline=_hex(fg, int(a * 0.25)))
    for i, (t, c, k) in enumerate(rows):
        yy = y0 + pad + i * int(size * 1.45) + size * 0.6
        xs = x0 + pad
        if k == "dash":
            for s in range(0, sw, max(4, size // 2)):
                d.line([(xs + s, yy), (xs + min(s + size // 3, sw), yy)], fill=_hex(c, a),
                       width=max(2, size // 6))
        elif k == "line":
            d.line([(xs, yy), (xs + sw, yy)], fill=_hex(c, a), width=max(3, size // 4))
        elif k == "dot":
            r = size * 0.4
            d.ellipse([xs + sw / 2 - r, yy - r, xs + sw / 2 + r, yy + r], fill=_hex(c, a))
        else:
            d.rounded_rectangle([xs, yy - size * 0.4, xs + sw, yy + size * 0.4], radius=3,
                                fill=_hex(c, a))
        d.text((xs + sw + pad, yy - size * 0.62), t, font=f, fill=_hex(fg, a))
    img.alpha_composite(layer)
    return img


def title(img, text, sub=None, color="#1F1F1F", corner="tl", size=None):
    W, H = img.size
    size = size or max(16, int(H * 0.034))
    d = ImageDraw.Draw(img)
    x, y = int(size * 0.8), int(size * 0.6)
    d.text((x, y), text, font=font(size, "bold"), fill=_hex(color))
    if sub:
        d.text((x, y + int(size * 1.25)), sub, font=font(int(size * 0.7), "regular"),
               fill=_hex(color, 200))
    return img


def panel_letter(img, letter, color="#1F1F1F", size=None):
    W, H = img.size
    size = size or max(20, int(H * 0.06))
    ImageDraw.Draw(img).text((int(size * 0.4), int(size * 0.2)), letter,
                             font=font(size, "bold"), fill=_hex(color))
    return img

"""Image composition: panel grids, before/after comparisons, wipe transitions."""
import numpy as np
from PIL import Image, ImageDraw

from .annotate import font, _hex


def grid(files, path, cols=2, bg="white", gap=0):
    ims = [Image.open(f).convert("RGB") for f in files]
    w, h = ims[0].size
    rows = (len(ims) + cols - 1) // cols
    canvas = Image.new("RGB", (cols * w + (cols - 1) * gap, rows * h + (rows - 1) * gap), bg)
    for i, im in enumerate(ims):
        canvas.paste(im.resize((w, h)), ((i % cols) * (w + gap), (i // cols) * (h + gap)))
    canvas.save(path, dpi=(300, 300))
    return path


def _fit(im, w, h, bg):
    im = im.convert("RGB")
    s = max(w / im.width, h / im.height)
    im = im.resize((int(im.width * s + 0.5), int(im.height * s + 0.5)), Image.LANCZOS)
    x, y = (im.width - w) // 2, (im.height - h) // 2
    return im.crop((x, y, x + w, y + h))


def _contain(im, w, h, bg):
    """Scale to fit entirely inside w x h, pad with bg (no cropping)."""
    im = im.convert("RGB")
    s = min(w / im.width, h / im.height)
    im = im.resize((max(1, int(im.width * s)), max(1, int(im.height * s))), Image.LANCZOS)
    canvas = Image.new("RGB", (w, h), bg)
    canvas.paste(im, ((w - im.width) // 2, (h - im.height) // 2))
    return canvas


def tag(img, text, corner="tl", dark=False, size=None):
    W, H = img.size
    size = size or max(18, int(H * 0.045))
    f = font(size, "bold")
    d = ImageDraw.Draw(img, "RGBA")
    tw, th = d.textbbox((0, 0), text, font=f)[2:]
    pad = int(size * 0.45)
    x = int(size * 0.6) if "l" in corner else W - tw - 2 * pad - int(size * 0.6)
    y = int(size * 0.6) if "t" in corner else H - th - 2 * pad - int(size * 0.6)
    bgc = (20, 20, 20, 190) if not dark else (255, 255, 255, 215)
    fgc = (255, 255, 255, 255) if not dark else (20, 20, 20, 255)
    d.rounded_rectangle([x, y, x + tw + 2 * pad, y + th + 2 * pad + size // 6], radius=size // 3, fill=bgc)
    d.text((x + pad, y + pad), text, font=f, fill=fgc)
    return img


def before_after(before_path, after_path, path, size=(1080, 1350), layout="vertical",
                 caption=None):
    """Stack 'Before' (raw PyMOL) and 'After' (molfig) images for social media."""
    W, H = size
    cap_h = int(H * 0.08) if caption else 0
    if layout == "vertical":
        ph = (H - cap_h) // 2
        a = tag(_contain(Image.open(before_path), W, ph, "black"), "Before", dark=False)
        b = tag(_contain(Image.open(after_path), W, ph, "white"), "After", corner="tr", dark=False)
        canvas = Image.new("RGB", (W, H), "white")
        canvas.paste(a, (0, 0))
        canvas.paste(b, (0, ph))
        d = ImageDraw.Draw(canvas)
        d.line([(0, ph), (W, ph)], fill=(255, 255, 255), width=4)
    else:
        pw = W // 2
        a = tag(_contain(Image.open(before_path), pw, H - cap_h, "black"), "Before")
        b = tag(_contain(Image.open(after_path), pw, H - cap_h, "white"), "After", corner="tr")
        canvas = Image.new("RGB", (W, H), "white")
        canvas.paste(a, (0, 0))
        canvas.paste(b, (pw, 0))
    if caption:
        d = ImageDraw.Draw(canvas)
        f = font(int(cap_h * 0.38), "bold")
        tw = d.textbbox((0, 0), caption, font=f)[2]
        d.text(((W - tw) // 2, H - cap_h + int(cap_h * 0.28)), caption, font=f, fill=(30, 30, 30))
    canvas.save(path, dpi=(300, 300))
    return path


def hero(overview_path, pocket_path, path, size=(2160, 1200), split=0.42, bg="white"):
    """'After' panel: whole-protein overview (left) + binding-site close-up (right)."""
    W, H = size
    wl = int(W * split)
    a = _contain(Image.open(overview_path), wl, H, bg)
    b = _contain(Image.open(pocket_path), W - wl, H, bg)
    canvas = Image.new("RGB", (W, H), bg)
    canvas.paste(a, (0, 0))
    canvas.paste(b, (wl, 0))
    d = ImageDraw.Draw(canvas)
    d.line([(wl, int(H * 0.06)), (wl, int(H * 0.94))], fill=(200, 205, 212), width=3)
    canvas.save(path, dpi=(300, 300))
    return path


def wipe_frames(before_path, after_path, size=1080, n=90, hold=30):
    """Frames of a slider revealing 'after' over 'before' (and back)."""
    A = _fit(Image.open(before_path), size, size, "black")
    B = _fit(Image.open(after_path), size, size, "white")
    A = tag(A.copy(), "Before")
    B = tag(B.copy(), "After", corner="tr")
    frames = [A] * hold
    for k in range(n):
        t = k / (n - 1)
        t = t * t * (3 - 2 * t)
        x = int(size * t)
        f = Image.composite(B, A, _mask(size, size - x))
        d = ImageDraw.Draw(f)
        xs = size - x
        d.line([(xs, 0), (xs, size)], fill=(255, 255, 255), width=6)
        d.ellipse([xs - 22, size // 2 - 22, xs + 22, size // 2 + 22], fill=(255, 255, 255),
                  outline=(60, 60, 60), width=3)
        d.polygon([(xs - 6, size // 2), (xs - 14, size // 2 - 8), (xs - 14, size // 2 + 8)], fill=(60, 60, 60))
        d.polygon([(xs + 6, size // 2), (xs + 14, size // 2 - 8), (xs + 14, size // 2 + 8)], fill=(60, 60, 60))
        frames.append(f)
    frames += [B] * hold * 2
    return frames


def _mask(size, x0):
    """White (=show B) right of x0."""
    m = np.zeros((size, size), np.uint8)
    m[:, x0:] = 255
    return Image.fromarray(m, "L")


def _step_badge(img, n, text, xy, size=30):
    d = ImageDraw.Draw(img, "RGBA")
    f = font(size, "bold")
    x, y = xy
    r = int(size * 0.75)
    d.ellipse([x, y, x + 2 * r, y + 2 * r], fill=(242, 142, 43, 255))
    nw, nh = d.textbbox((0, 0), str(n), font=f)[2:]
    d.text((x + r - nw / 2, y + r - nh / 2 - size * 0.12), str(n), font=f, fill=(255, 255, 255))
    d.text((x + 2 * r + 12, y + r - nh / 2 - size * 0.12), text, font=f, fill=(35, 35, 35),
           stroke_width=4, stroke_fill=(255, 255, 255))


def _arrow(img, p, q, width=8, color=(242, 142, 43)):
    d = ImageDraw.Draw(img)
    p, q = np.array(p, float), np.array(q, float)
    d.line([tuple(p), tuple(q)], fill=color, width=width)
    u = (q - p) / np.linalg.norm(q - p)
    n = np.array([-u[1], u[0]])
    h = width * 3
    d.polygon([tuple(q + u * h * 0.6), tuple(q - u * h + n * h * 0.7), tuple(q - u * h - n * h * 0.7)],
              fill=color)


STEPS = ("Zoom out", "Zoom in: active site", "2D interaction map")
STEPS_SIMPLE = ("The protein", "The binding site", "The key contacts")


def story(overview, pocket, map2d, path, size=(3600, 1200), steps=STEPS):
    """Landscape storyboard: overview -> active site -> 2D map."""
    W, H = size
    gap = 90
    pw = (W - 2 * gap) // 3
    canvas = Image.new("RGB", (W, H), "white")
    for i, f in enumerate((overview, pocket, map2d)):
        canvas.paste(_contain(Image.open(f), pw, H - 40, "white"), (i * (pw + gap), 40))
    for i in range(2):
        x = (i + 1) * pw + i * gap
        _arrow(canvas, (x + 12, H // 2), (x + gap - 12, H // 2))
    for i, t in enumerate(steps):
        _step_badge(canvas, i + 1, t, (i * (pw + gap) + 20, 20), size=38)
    canvas.save(path, dpi=(300, 300))
    return path


def story_portrait(overview, pocket, map2d, W=1080, H=900, steps=STEPS):
    """Portrait 'after' block: [overview -> active site] on top, 2D map below."""
    canvas = Image.new("RGB", (W, H), "white")
    top_h = int(H * 0.44)
    lw = int(W * 0.36)
    gap = 44
    canvas.paste(_contain(Image.open(overview), lw, top_h - 10, "white"), (0, 10))
    canvas.paste(_contain(Image.open(pocket), W - lw - gap, top_h - 10, "white"), (lw + gap, 10))
    _arrow(canvas, (lw + 4, top_h // 2), (lw + gap - 4, top_h // 2), width=6)
    canvas.paste(_contain(Image.open(map2d), W, H - top_h - 10, "white"), (0, top_h + 10))
    _arrow(canvas, (W * 0.68, top_h - 18), (W * 0.68, top_h + 26), width=6)
    _step_badge(canvas, 1, steps[0], (12, 14), size=22)
    _step_badge(canvas, 2, steps[1], (lw + gap + 6, 14), size=22)
    _step_badge(canvas, 3, steps[2], (12, top_h + 22), size=22)
    return canvas


def before_after_story(before_path, overview, pocket, map2d, path, size=(1080, 1350), steps=STEPS):
    W, H = size
    bh = int(H * 0.27)
    canvas = Image.new("RGB", (W, H), "white")
    canvas.paste(tag(_contain(Image.open(before_path), W, bh, "black"), "Before"), (0, 0))
    after = story_portrait(overview, pocket, map2d, W, H - bh - 6, steps=steps)
    after = tag(after, "After", corner="tr")
    canvas.paste(after, (0, bh + 6))
    ImageDraw.Draw(canvas).line([(0, bh + 3), (W, bh + 3)], fill=(225, 228, 232), width=6)
    canvas.save(path, dpi=(300, 300))
    return path


def rotation_pair(left, right, path, label="90°", gap=200, color=(242, 142, 43)):
    """[left] (curved rotation arrow + label) [right]."""
    a, b = Image.open(left).convert("RGB"), Image.open(right).convert("RGB")
    H = max(a.height, b.height)
    W = a.width + gap + b.width
    canvas = Image.new("RGB", (W, H), "white")
    canvas.paste(a, (0, (H - a.height) // 2))
    canvas.paste(b, (a.width + gap, (H - b.height) // 2))
    d = ImageDraw.Draw(canvas)
    cx, cy = a.width + gap / 2, H / 2
    r = gap * 0.36
    width = max(6, gap // 22)
    box = [cx - r, cy - r * 0.55, cx + r, cy + r * 0.55]          # flat ellipse = turn about Y
    d.arc(box, start=200, end=520, fill=color, width=width)
    # arrow head at the end of the arc (angle 520 = 160 deg)
    t = np.radians(160)
    tip = np.array([cx + r * np.cos(t), cy + r * 0.55 * np.sin(t)])
    tang = np.array([-np.sin(t) * r, np.cos(t) * r * 0.55])
    tang /= np.linalg.norm(tang)
    n = np.array([-tang[1], tang[0]])
    hsz = width * 2.6
    d.polygon([tuple(tip + tang * hsz), tuple(tip - n * hsz * 0.8), tuple(tip + n * hsz * 0.8)], fill=color)
    f = font(int(gap * 0.2), "bold")
    tw, th = d.textbbox((0, 0), label, font=f)[2:]
    d.text((cx - tw / 2, cy + r * 0.55 + gap * 0.08), label, font=f, fill=(40, 40, 40))
    f2 = font(int(gap * 0.12), "regular")
    t2 = "about Y"
    tw2 = d.textbbox((0, 0), t2, font=f2)[2]
    d.text((cx - tw2 / 2, cy + r * 0.55 + gap * 0.08 + th * 1.25), t2, font=f2, fill=(110, 110, 110))
    canvas.save(path, dpi=(300, 300))
    return path

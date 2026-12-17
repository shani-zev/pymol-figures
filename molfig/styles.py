"""Journal-style rendering presets and colour palettes."""
import os

from pymol import cmd

# muted, colour-blind-friendly chain palettes
PALETTES = {
    "nature": ["#8FB3D9", "#E6B98A", "#A9CFA4", "#C9A9D6", "#E8A0A0", "#9FD3D1", "#D6CF8F"],
    "pastel": ["#B7CCE6", "#F2D0B0", "#C8E2C3", "#DDCBE8", "#F1C1C1", "#BFE3E1", "#E8E3B5"],
    "dark":   ["#5DA5DA", "#FAA43A", "#60BD68", "#B276B2", "#F15854", "#4DC9C9", "#DECF3F"],
}

STYLES = {
    "nature": dict(bg="white", ligand_c="#F28E2B", pocket_c="#D4D4D4", highlight_c="#3D6DB5",
                   label="#1F1F1F", halo="white", cartoon_alpha=0.0, surface_alpha=0.78,
                   surface_c="#E9EDF1", context_c="#D5DAE0", palette="nature", outline="black"),
    "pastel": dict(bg="white", ligand_c="#D6336C", pocket_c="#D3D7DB", highlight_c="#7CC4B4",
                   label="#1F1F1F", halo="white", cartoon_alpha=0.0, surface_alpha=0.8,
                   surface_c="#F1F3F5", context_c="#DCDFE3", palette="pastel", outline="black"),
    "dark":   dict(bg="black", ligand_c="#FFC857", pocket_c="#9AA5B1", highlight_c="#3A8FD0",
                   label="#F5F5F5", halo="black", cartoon_alpha=0.0, surface_alpha=0.85,
                   surface_c="#2A3442", context_c="#56606B", palette="dark", outline="black"),
}

_registered = {}


def hex_color(h):
    """Register a hex colour with PyMOL once and return its name."""
    h = h.lstrip("#").upper()
    name = f"mf_{h}"
    if name not in _registered:
        rgb = [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
        cmd.set_color(name, rgb)
        _registered[name] = rgb
    return name


def reset_registry():
    _registered.clear()


def global_settings(style):
    s = STYLES[style]
    cmd.bg_color(s["bg"])
    for k, v in {
        "orthoscopic": 1,
        "antialias": 2,
        "ray_trace_mode": 1,              # colour + black outline (journal look)
        "ray_trace_gain": 0.004,
        "ray_trace_color": s["outline"],
        "ray_shadows": 0,
        "ray_opaque_background": 1,
        # soft, modern lighting (no "plastic" highlights)
        "ambient": 0.4,
        "direct": 0.45,
        "reflect": 0.3,
        "light_count": 4,
        "spec_reflect": 0.2,
        "spec_power": 100,
        "spec_count": 1,
        "depth_cue": 1,
        "fog": 0.6,
        "fog_start": 0.55,
        "cartoon_fancy_helices": 1,
        "cartoon_smooth_loops": 1,
        "cartoon_highlight_color": -1,
        "cartoon_oval_length": 0.9,       # slimmer helices: airy, do not hide the ligand
        "cartoon_oval_width": 0.22,
        "cartoon_loop_radius": 0.25,
        "cartoon_discrete_colors": 1,
        "cartoon_side_chain_helper": 0,
        "stick_radius": 0.18,
        "stick_ball": 0,
        "sphere_scale": 0.3,
        # bold, dense dashes that survive printing
        "dash_width": 2.5,
        "dash_gap": 0.2,
        "dash_length": 0.25,
        "dash_radius": 0.09,
        "dash_round_ends": 1,
        "surface_quality": 1,
        "transparency_mode": 1,           # multi-layer transparency
        "surface_cavity_mode": 1,         # no internal cavity surfaces
        "two_sided_lighting": 1,
        "valence": 0,
        "field_of_view": 20,
        "hash_max": 400,
        "max_threads": os.cpu_count() or 4,   # PyMOL defaults to a single ray-tracing thread
    }.items():
        cmd.set(k, v)
    return s


def color_protein(obj, scheme, style):
    s = STYLES[style]
    pal = PALETTES[s["palette"]]
    chains = cmd.get_chains(f"{obj} and polymer")
    if scheme == "spectrum":
        cmd.spectrum("count", "rainbow", f"{obj} and polymer and name CA")
        cmd.set("cartoon_discrete_colors", 0)
    elif scheme == "ss":
        cmd.color(hex_color(pal[0]), f"{obj} and polymer and ss H")
        cmd.color(hex_color(pal[1]), f"{obj} and polymer and ss S")
        cmd.color(hex_color("#D9D9D9"), f"{obj} and polymer and not ss H+S")
    elif scheme == "single":
        cmd.color(hex_color(pal[0]), f"{obj} and polymer")
    else:  # chain
        for i, ch in enumerate(chains):
            cmd.color(hex_color(pal[i % len(pal)]), f"{obj} and polymer and chain {ch}")


def lighten(h, f):
    h = h.lstrip("#")
    rgb = [int(h[i:i + 2], 16) for i in (0, 2, 4)]
    return "#" + "".join(f"{int(c + (255 - c) * f):02X}" for c in rgb)


def color_context(obj, style):
    """Pale cartoon colours for close-up views (keeps chains distinguishable)."""
    s = STYLES[style]
    chains = cmd.get_chains(f"{obj} and polymer")
    if len(chains) <= 1:
        cmd.color(hex_color(s["context_c"]), f"{obj} and polymer")
        return
    pal = PALETTES[s["palette"]]
    for i, ch in enumerate(chains):
        c = pal[i % len(pal)]
        cmd.color(hex_color(lighten(c, 0.35) if style != "dark" else c), f"{obj} and polymer and chain {ch}")


def color_by_element(sel, carbon_hex):
    cmd.color(hex_color(carbon_hex), f"({sel}) and elem C")
    for el, hx in {"N": "#3B5BDB", "O": "#E03131", "S": "#E8C547", "P": "#F08C00",
                   "F": "#22A7C9", "Cl": "#1C8FA8", "Br": "#A0522D", "I": "#7048E8"}.items():
        cmd.color(hex_color(hx), f"({sel}) and elem {el}")


# ------------------------------------------------------------ grayscale test
def _lum(h):
    h = h.lstrip("#")
    c = [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    c = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in c]
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


def contrast(a, b):
    la, lb = sorted((_lum(a), _lum(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


def grayscale_check(style, min_ratio=1.5):
    """'Black-and-white test': the ligand must differ from its surroundings in
    brightness, not only in hue. Returns a list of warnings (empty = passes)."""
    s = STYLES[style]
    warn = []
    for k in ("pocket_c", "highlight_c", "context_c", "surface_c"):
        r = contrast(s["ligand_c"], s[k])
        if r < min_ratio:
            warn.append(f"ligand vs {k}: contrast {r:.2f} < {min_ratio} in grayscale")
    return warn

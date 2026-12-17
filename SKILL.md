---
name: pymol-figures
description: Create publication-quality PyMOL figures and animations of a protein or protein–ligand complex from a PDB ID or an uploaded .pdb/.cif file — whole-protein overview, multi-perspective panels, binding-pocket close-up with labelled residues and coloured interaction dashes (H-bonds, salt bridges, π-stacking, cation-π, metal coordination, covalent bonds), an RDKit 2D ligand interaction map, a PyMOL session (.pse) with ready-made scenes, before/after comparisons, 360° spins and zoom-in fly-through videos (MP4/GIF). Use when the user asks for a PyMOL/protein/structure/binding-site/ligand figure, a molecular image for a paper or slide, or a protein animation.
---

# PyMOL publication figures (molfig)

This skill folder is self-contained: the `molfig` Python package next to this file
does the work; you drive it, look at the results, and iterate. Everything runs
headless with open-source PyMOL. Below, `<skill>` is the folder containing this
SKILL.md and `<py>` is a Python that has the dependencies.

## 0. Environment
- Pick `<py>`, in this order:
  1. `<skill>/.venv/Scripts/python.exe` (Windows) or `<skill>/.venv/bin/python`, if it exists;
  2. a project `.venv` in the current working directory, if it has the packages;
  3. otherwise `python`, if `python -c "import pymol, rdkit, imageio_ffmpeg, yaml"` works.
- If none works, create one (takes a few minutes):
  `python -m venv <skill>/.venv` then `<skill>/.venv/Scripts/python -m pip install -r <skill>/requirements.txt`.
- Structures are downloaded from RCSB and cached in `~/.molfig_cache`.
- Outputs go to `./out/<name>/` in the current working directory (change with `--out`).

## 1. Understand the request
Collect (ask only if it cannot be inferred):
- **Structure**: a PDB ID or a file path the user provided.
- **Ligand**: 3-letter code (`--ligand CAU`, or `CAU:A:1201`). Default is auto-detection
  (largest non-polymer, ignoring buffers, detergents, lipids, glycans, ions).
  If unsure, run once and read `out/<ID>/summary.json` to see what was detected.
- **Cleanup**: chains to keep (`--chains A`), parts to drop (`--remove "resi 1000-1200"`
  e.g. a T4L/BRIL fusion in GPCR structures).
- **Orientation**: `--view membrane` for membrane proteins (TM bundle vertical,
  ligand side up); otherwise `auto` (camera searched for best ligand visibility).
- **Emphasis**: `--highlight D113,N312` residues to label/colour as key.
- **Audience** (`--mode`):
  - `article` (default): full detail for papers — every pocket residue, distances, backbone "(bb)" bubbles, hydrophobic contacts.
  - `commercial`: simple and clear for websites, slides, LinkedIn, marketing — only residues that make real contacts, few big labels, no numbers, one bubble per residue, step labels "The protein → The binding site → The key contacts". Outputs go to `out/<ID>_commercial/`.
  If the user wants both, run twice (once per mode).
- **Look**: `--style nature|pastel|dark`, `--color chain|spectrum|ss|single`, `--title`, `--subtitle`.

## 2. Run
```
<py> <skill>/run.py <PDB_ID|file> [options] --recipes <list>
<py> <skill>/run.py --preset sarscov2          # bundled preset (or a path to your own YAML)
<py> <skill>/run.py --preset sarscov2 --mode commercial   # clean, simple version
```
Recipes (comma-separated or `all`):
| recipe | output |
|---|---|
| `overview` | `overview.png` whole protein, ligand as spheres, transparent surface |
| `pocket` | `pocket.png` close-up, labelled residues, interaction dashes, legend |
| `pocket90` | `pocket_90.png` binding site + the same site turned 90° about Y, with a rotation arrow (shows contacts hidden in one view) |
| `apoholo` | `apo.png` + `holo.png` same camera, ligand hidden / shown — two slides for a PowerPoint Morph/Fade |
| `gray` | `*_grayscale.png` black-and-white test of the figures; warns if ligand and surroundings differ only in hue |
| `map2d` | `interactions_2d.png` clean RDKit 2D structure of the ligand (CoordGen layout, stereo wedges from the 3D pose, covalent attachment labelled). `--map2d-style`: `halo` (default, soft glow on atoms in polar contact), `clean` (structure only), `full` (detailed interaction map with residue bubbles and distances) |
| `panels` | `panels.png` A–D: front / 90° / top / pocket |
| `story` | `story.png` 1 zoom out → 2 active site → 3 2D map (landscape) |
| `session` | `<ID>_session.pse` PyMOL session with scenes `1_overview` and `2_active_site` (PgUp/PgDn), interactions grouped by type |
| `zoom` | `zoom_1..4.png` overview → pocket stills |
| `before` | `before.png` default PyMOL rendering, same camera |
| `compare` | `before_after.png` portrait: default PyMOL vs. zoom out → active site → 2D map |
| `spin` | `spin.mp4/.gif` 360° rotation |
| `fly` | `flythrough.mp4/.gif` zoom from overview into the pocket, interactions fade in, ends on the 2D map |
| `wipe` | `before_after_wipe.mp4/.gif` slider reveal |
Default recipes: `before,overview,pocket,map2d,panels,story,session`.
Suggested extras: article → `pocket90,gray`; commercial/investors → `apoholo`.
Built-in look (all modes): slim helices (`cartoon_oval_length 0.9`), bold dense dashes,
soft 4-light lighting with low specular, colour-blind-safe palette (no red next to green).
Commercial mode adds a pocket surface (residues ≤ 9 Å, 0.45 transparency, multi-layer,
no cavities) kept only *behind* the ligand so it never veils it. `--charge-surface` colours
that surface pale blue (+) / pale red (−): use it only when charge drives binding.
`--poster` gives a flat-colour poster look (ray_trace_mode 3); `--cell` draws and frames the unit cell in the overview.
Also always written: `interactions.csv`, `summary.json`.
The 2D map takes bond orders from the wwPDB Chemical Component Dictionary for the
ligand code (atom names then match the 3D structure); for unknown ligands it falls back
to connectivity from the coordinates. Pass `--ligand-name Nirmatrelvir` for a readable title.
Tell the user they can open the `.pse` in PyMOL to inspect and adjust the scene themselves.
Use `--fast` for quick animation previews; full animations take several minutes.
Stills default to 2400×1800 px at 300 dpi (`--width/--height`).

## 3. Check every image before reporting
Open the PNGs with the Read tool and check:
- ligand clearly visible (not hidden behind helices); pocket labels legible, not overlapping;
- 2D map: bubbles not covering the molecule, few crossing lines, the same contacts as the 3D pocket;
- interactions plausible (compare `interactions.csv` with known literature contacts);
- nothing irrelevant displayed (fusion proteins, extra copies in the asymmetric unit → `--chains`).
Fix with options (`--chains`, `--remove`, `--ligand`, `--cutoff`, `--max-labels`,
`--highlight`, `--hydrophobic`, `--surface-pocket`) and re-run only the affected recipes.

## 4. Report
List the produced files with full paths, the detected ligand and the key interactions
(type, residue, distance) from `interactions.csv`. Mention any heuristic caveats:
interactions are geometric (heavy-atom distances, no explicit hydrogens).

## Examples
- GPCR: `--preset gpcr` (β2AR–carazolol, 2RH1)
- Viral protease: `--preset sarscov2` (Mpro–nirmatrelvir, 7SI9, covalent)
- Terpene cyclase: `--preset cotb2` (CotB2–GGSPP–Mg²⁺, 5GUE)
- Showcase set (before/after images + videos): `<py> <skill>/examples/make_showcase.py` (`--only all` for all three)

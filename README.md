# pymol-figures — publication-quality PyMOL figures from any PDB

A **Claude Code skill** plus a standalone **Python tool** (`molfig`). Give it a PDB ID or
your own `.pdb`/`.cif` and you get journal-style figures, a 2D interaction map, a
ready-to-open PyMOL session and animations. It runs fully headless with open-source PyMOL.

![Before / after: default PyMOL vs. zoom out → active site → 2D interaction map](assets/before_after.png)

*SARS-CoV-2 main protease with nirmatrelvir (PDB 7SI9): default PyMOL (top) vs. one command.*

![Storyboard](assets/story.png)

| Fly-through | Before/after wipe |
|---|---|
| ![fly-through](assets/flythrough.gif) | ![wipe](assets/before_after_wipe.gif) |

## Two looks: article and commercial
`--mode article` (default) gives full detail for papers: every pocket residue, distances and backbone contacts.
`--mode commercial` is simple and clear for slides, websites and social posts: only the key contacts, big labels and no numbers.

![Commercial mode](assets/commercial_story.png)

## What you get
- **Overview**: clean cartoon with a transparent surface and the ligand as spheres. The camera is chosen automatically so the ligand is visible; membrane proteins are shown with the TM bundle vertical.
- **Binding pocket**: residues within 4.5 Å as sticks, key residues highlighted, labels that avoid each other, interaction dashes coloured by type, and a legend.
- **Interaction detection**: H-bonds, salt bridges, π-stacking, cation-π, metal coordination, covalent adducts and hydrophobic contacts, written to `interactions.csv`.
- **2D ligand structure** (RDKit): a clean CoordGen layout with stereo wedges taken from the 3D pose. Bond orders come from the wwPDB Chemical Component Dictionary. A soft glow marks atoms in polar contact with the protein, and `--map2d-style full` gives a detailed interaction map instead.
- **PyMOL session** (`.pse`) with `1_overview` / `2_active_site` scenes to open and adjust yourself.
- **Composites**: storyboard (zoom out → active site → 2D map), multi-perspective panels (A–D) and before/after images.
- **Animations**: 360° spin, an overview → pocket fly-through ending on the 2D map, and a before/after slider wipe (MP4 + GIF).

## Install
**As a Claude Code skill** (recommended). Clone into your personal skills folder:
```
git clone https://github.com/shani-zev/pymol-figures ~/.claude/skills/pymol-figures
```
Then ask Claude Code something like *"make a publication figure of PDB 6LU7 with its ligand"*.
On first use, the skill creates a Python environment in its folder and installs the dependencies.

**Python dependencies** (if you want to set them up yourself):
```
cd ~/.claude/skills/pymol-figures
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt     # Windows
.venv/bin/python -m pip install -r requirements.txt         # Linux / macOS
```

## Use without Claude
```
python run.py 6LU7                                      # auto-detect the ligand
python run.py my_complex.pdb --ligand LIG --recipes overview,pocket,map2d,fly
python run.py 2RH1 --ligand CAU --remove "resi 1000-1200" --view membrane --recipes all
python run.py --preset sarscov2                         # bundled example
python run.py --preset sarscov2 --mode commercial       # simple, clean version
```
`run.py` works from any directory, and outputs land in `./out/<name>/`. Run `python run.py -h` to see all options.

| recipe | output |
|---|---|
| `overview` | whole protein, ligand as spheres, transparent surface |
| `pocket` | close-up with labelled residues, interaction dashes, legend |
| `map2d` | RDKit 2D ligand structure (`--map2d-style halo/clean/full`) |
| `pocket90` | binding site + 90° rotated view with a rotation arrow |
| `apoholo` | apo / holo pair from the same camera (for a PowerPoint Morph) |
| `gray` | grayscale previews: the black-and-white contrast test |
| `panels` | A–D: front / 90° / top / pocket |
| `story` | zoom out → active site → 2D map |
| `session` | `<ID>_session.pse` with scenes |
| `before`, `compare` | default PyMOL render and the before/after composite |
| `spin`, `fly`, `wipe` | MP4 + GIF animations |

Default recipes: `before,overview,pocket,map2d,panels,story,session`. Use `--recipes all` for everything, and `--fast` for quick previews of the animations.

## Built-in design choices
- Slim helices (`cartoon_oval_length 0.9`) that do not hide the ligand.
- Bold, dense interaction dashes that survive printing.
- Soft four-light illumination with low specular highlights, for a modern, non-plastic look.
- Colour-blind-safe colours: blue, magenta, turquoise and dark yellow, never red next to green.
- A grayscale contrast check: the ligand must differ from its surroundings in brightness, not only in hue.
- Commercial mode adds a semi-transparent pocket surface, shown only behind the ligand.
- Optional `--charge-surface` for pockets where charge drives binding.
- Optional `--poster` for a flat-colour poster look (`ray_trace_mode 3`), and `--cell` to draw the crystallographic unit cell.

![Binding site from two angles](assets/pocket_90.png)

## Bundled examples
| preset | system |
|---|---|
| `sarscov2` | SARS-CoV-2 Mpro + nirmatrelvir, covalent (7SI9) |
| `gpcr` | β2-adrenergic receptor + carazolol (2RH1) |
| `cotb2` | CotB2 diterpene cyclase + GGSPP + Mg²⁺ (5GUE) |

## Notes
- **Interactions are geometric heuristics on heavy atoms**, because crystal structures usually lack hydrogens. The cut-offs are:
  - H-bond N/O···N/O ≤ 3.5 Å;
  - salt bridge ≤ 4.0 Å between charged groups;
  - π-stacking between aromatic rings: centroid ≤ 5.5 Å (parallel) or ≤ 6.0 Å (T-shaped);
  - cation-π ≤ 5.0 Å;
  - metal coordination ≤ 2.8 Å.
- Check the interactions against the literature before you publish.
- Built on [open-source PyMOL](https://github.com/schrodinger/pymol-open-source) and [RDKit](https://www.rdkit.org/).

MIT License.

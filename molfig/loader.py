"""Load a structure from a local file or a PDB ID, and clean it for figure making."""
import os
import urllib.request

from pymol import cmd

try:  # corporate networks often re-sign TLS; trust the OS certificate store
    import truststore

    truststore.inject_into_ssl()
except Exception:  # pragma: no cover
    pass

CACHE = os.path.join(os.path.expanduser("~"), ".molfig_cache")


def fetch_pdb(pdb_id, cache=CACHE):
    """Download an mmCIF from RCSB (cached) and return the local path."""
    os.makedirs(cache, exist_ok=True)
    pdb_id = pdb_id.upper()
    path = os.path.join(cache, f"{pdb_id}.cif")
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        with urllib.request.urlopen(url, timeout=60) as r, open(path, "wb") as fh:
            fh.write(r.read())
    return path


def resolve_source(src):
    """Return (local_path, name) for a file path or a 4-character PDB ID."""
    if os.path.exists(src):
        name = os.path.splitext(os.path.basename(src))[0]
        return os.path.abspath(src), name
    if len(src) == 4 and src.isalnum():
        return fetch_pdb(src), src.upper()
    raise FileNotFoundError(f"'{src}' is neither a file nor a PDB ID")


def load(src, obj="prot", chains=None, remove=None, keep_waters=False):
    """Load and clean a structure into object `obj`. Returns the display name."""
    path, name = resolve_source(src)
    cmd.load(path, obj)
    # first model only (NMR / ensemble entries)
    if cmd.count_states(obj) > 1:
        cmd.split_states(obj, 1, 1)
        cmd.delete(obj)
        cmd.set_name(f"{obj}_0001", obj)
    # alternate locations: keep A (or blank)
    cmd.remove(f"{obj} and not alt ''+A")
    cmd.alter(obj, "alt=''")
    cmd.remove(f"{obj} and hydro")
    if not keep_waters:
        cmd.remove(f"{obj} and solvent")
    if chains:
        sel = "+".join(c.strip() for c in chains.split(","))
        cmd.remove(f"{obj} and not chain {sel}")
    if remove:
        cmd.remove(f"{obj} and ({remove})")
    cmd.sort(obj)
    return name

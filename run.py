"""Launcher: run molfig from any working directory.

    python path/to/pymol-figures/run.py 7SI9 --preset sarscov2

Outputs go to ./out/<name>/ relative to the current directory.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from molfig.cli import main  # noqa: E402

if __name__ == "__main__":
    main()

"""Repository paths, all relative to the repository root.

``config/``        hand-maintained tables: element coordinates, ENCODE accession
                   manifests, locus windows. Committed.
``data/derived/``  tables and arrays written by the fetch scripts. Committed.
``data/raw/``      bulky downloads. Not committed; safe to delete.
``figures/``       figure output. Not committed.
"""
from pathlib import Path
import sys

#: Repository root, found from this file.
ROOT = Path(__file__).resolve().parent.parent

CONFIG = ROOT / "config"
DATA = ROOT / "data"
DERIVED = DATA / "derived"
RAW = DATA / "raw"
FIGURES = ROOT / "figures"


def ensure_dirs():
    """Create the output directories if they are missing."""
    for d in (DERIVED, RAW, FIGURES):
        d.mkdir(parents=True, exist_ok=True)


def bootstrap():
    """Put the repository root on ``sys.path`` and create the output directories.

    Scripts in ``scripts/`` call this first:

        import sys, pathlib
        sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
        from fgfr4lic.paths import bootstrap; bootstrap()
    """
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    ensure_dirs()

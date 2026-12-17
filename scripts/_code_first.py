"""Import this repo's modules before same-named copies in the Bio-GO-SHIP tree.

The coverage scripts were copied from biogoship_granite_kegg (2026-12-17), and the old copies stay there. Shared
modules of that tree (main_model and others) put its scripts folder first on sys.path when imported, so a plain import
could pick up the frozen old copy. This finder looks in this repo's scripts/ and figures/ first, for every import.
"""

import importlib.machinery
import sys
from pathlib import Path

_DIRS = [str(Path(__file__).resolve().parents[1] / d) for d in ("scripts", "figures")]


class _CodeFirst:
    @staticmethod
    def find_spec(name, path=None, target=None):
        if "." in name:
            return None
        return importlib.machinery.PathFinder.find_spec(name, _DIRS)


if not any(isinstance(f, _CodeFirst) for f in sys.meta_path):
    sys.meta_path.insert(0, _CodeFirst())

"""Local NeXus definitions = pynxtools' bundled definitions + our NXmpes_peem (shipped with this package).

pynxtools reads its definitions from the folder in ``NEXUS_DEF_PATH`` (read when pynxtools is imported).
``ensure_overlay()`` builds such a folder in the user cache and sets the variable; call it *before* importing
pynxtools modules.  For plain ``dataconverter`` / ``pynx validate`` runs use ``nanoesca-definitions``.
"""

from __future__ import annotations

import hashlib
import importlib.util
import os
import shutil
import sys
from pathlib import Path

NXDL = Path(__file__).with_name("NXmpes_peem.nxdl.xml")


def _bundled() -> Path:
    spec = importlib.util.find_spec("pynxtools")
    return Path(spec.submodule_search_locations[0]) / "definitions"


def build_overlay(dst: Path) -> Path:
    """Copy pynxtools' definitions to ``dst`` and add NXmpes_peem."""
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(_bundled(), dst)
    shutil.copy(NXDL, dst / "applications" / NXDL.name)
    return dst


def ensure_overlay() -> Path:
    """Cached overlay (rebuilt when our NXDL or pynxtools' definitions change); sets NEXUS_DEF_PATH."""
    if "NEXUS_DEF_PATH" in os.environ:
        return Path(os.environ["NEXUS_DEF_PATH"])
    ident = NXDL.read_bytes() + (_bundled() / "NXDL_VERSION").read_bytes()
    dst = Path.home() / ".cache" / "pynxtools_nanoesca" / f"definitions-{hashlib.sha1(ident).hexdigest()[:12]}"
    if not dst.exists():
        tmp = dst.with_name(dst.name + ".tmp")
        build_overlay(tmp)
        tmp.rename(dst)
    os.environ["NEXUS_DEF_PATH"] = str(dst)
    return dst


def main(argv: list[str] | None = None) -> int:
    """``nanoesca-definitions [DIR]``: build the overlay in DIR (default ./.nxdl_overlay) and print the export line."""
    args = sys.argv[1:] if argv is None else argv
    dst = build_overlay(Path(args[0] if args else ".nxdl_overlay").resolve())
    print(f"definitions ready: {dst}\nexport NEXUS_DEF_PATH={dst}")
    return 0


def validate_main(argv: list[str] | None = None) -> int:
    """``nanoesca-validate FILE...``: ``pynx validate`` with NXmpes_peem available (sets NEXUS_DEF_PATH itself)."""
    args = [a for a in (sys.argv[1:] if argv is None else argv) if a != "--ignore-undocumented"]
    ignore = len(args) != len(sys.argv[1:] if argv is None else argv)
    if not args:
        print("usage: nanoesca-validate [--ignore-undocumented] FILE.nxs [FILE.nxs ...]")
        return 2
    ensure_overlay()  # before pynxtools is imported
    import logging

    from pynxtools.dataconverter.validate_file import validate

    logging.getLogger("pynxtools").setLevel(logging.INFO)
    if not logging.getLogger("pynxtools").handlers:
        logging.getLogger("pynxtools").addHandler(logging.StreamHandler())
    for f in args:
        validate(f, ignore)
    return 0

"""Batch conversion of NanoESCA measurements into NXmpes_peem files with the nanoesca reader.

    uv run src/data_converter.py data -o nexus_out -e eln          # stack file + one file per image
    uv run src/data_converter.py data/<measurement> -o nexus_out -e eln --no-individual

Every measurement folder gives ``<name>.nxs`` (all energies) and, in the sub-folder ``<name>/``, one ``.nxs`` per
TIF image. Files are validated by pynxtools during the conversion; invalid files are not written.
"""

from __future__ import annotations

import argparse
import logging
import re
import sys
from pathlib import Path

from pynxtools_nanoesca import definitions


def safe_name(s: str) -> str:
    return re.sub(r"[^\w.\-]+", "_", s).strip("_")


def _set_missing_nx_classes(path: Path) -> None:
    """pynxtools writes the named groups sample/history and sample_preparation without an NX_class attribute
    (and does not allow setting it through the template); add them so that the groups are recognised and validated."""
    import h5py

    with h5py.File(path, "r+") as f:
        for group, nx_class in (("sample/history", "NXhistory"), ("sample/history/sample_preparation", "NXactivity")):
            if group in f["entry"] and "NX_class" not in f["entry"][group].attrs:
                f["entry"][group].attrs["NX_class"] = nx_class


def convert_all(root: Path, outdir: Path, eln: list[str], overwrite: bool = False, individual: bool = True,
                scans: bool = False) -> int:
    definitions.ensure_overlay()  # sets NEXUS_DEF_PATH: must happen before pynxtools is imported
    from pynxtools.dataconverter.convert import convert as pynx_convert

    from pynxtools_nanoesca import core

    logging.getLogger("pynxtools").setLevel(logging.WARNING)
    outdir.mkdir(parents=True, exist_ok=True)
    ok = failed = skipped = 0
    used: set[str] = set()
    found = core.discover(root)
    series_done: set[Path] = set()
    scan_roots = {m.folder.parent.parent for m in found if core.is_scan_folder(m)}
    for m in found:
        label = str(m.folder.relative_to(root.parent))
        if not (m.dat or m.meas):
            print(f"[skip] {label}: {len(m.tifs)} TIF file(s) but no .DAT/.meas metadata")
            skipped += 1
            continue
        series = core.is_scan_folder(m)
        if series and not scans:
            skipped += 1
            continue
        if not series and scans and m.folder.name == "Sum" and m.folder.parent.parent in scan_roots:
            continue  # replaced by the single scans
        if series:
            if m.folder.parent.parent in series_done:
                continue
            series_done.add(m.folder.parent.parent)
            label = str(m.folder.parent.parent.relative_to(root.parent))
        stem = safe_name(m.folder.parent.parent.name if series else m.name)
        if stem in used:  # identical measurement names in different runs: add the run folder
            stem = safe_name(f"{stem}__{m.folder.parent.name if m.folder.name == 'Sum' else m.folder.name}")
        used.add(stem)
        out = outdir / f"{stem}.nxs"
        if out.exists() and not overwrite:
            print(f"[skip] {label}: {out.name} exists (use --overwrite)")
            skipped += 1
            continue
        inputs = tuple(str(p) for p in (m.dat, m.meas, m.exp) if p) + tuple(str(p) for p in eln)
        rows = core.parse_ini(m.dat)[1] if m.dat else []
        rows = rows or (core.parse_ini(m.meas)[1] if m.meas else [])
        if series:
            rows = [f["row"] for f in core.scan_series(m.dat)]
        opts = {"series": True} if series else {}
        jobs = [(out, opts)]
        if individual and len(rows) > 1:  # one file per image next to the stack file
            (outdir / stem).mkdir(exist_ok=True)
            jobs += [(outdir / stem / f"{safe_name(Path(r[11]).stem)}.nxs", {**opts, "image_index": i})
                     for i, r in enumerate(rows)]
        bad = 0
        for target, kwargs in jobs:
            try:
                pynx_convert(input_file=inputs, reader="nanoesca", nxdl="NXmpes_peem", output=str(target),
                             fail=True, **kwargs)
                if not target.exists():  # pynxtools did not write the file: validation failed
                    raise RuntimeError("validation failed (see warnings above)")
                _set_missing_nx_classes(target)
            except Exception as exc:  # keep going with the other files
                print(f"[FAIL] {label} -> {target.name}: {exc}")
                bad += 1
        ok, failed = ok + (bad == 0), failed + (bad > 0)
        print(f"[{'ok' if not bad else 'FAIL'}]   {out.name}  ({len(rows)} images"
              + (f", {len(jobs) - 1} single-image files" if len(jobs) > 1 else "") + ")")
    if scan_roots and not scans:
        print(f"[note] {len(scan_roots)} folder(s) with Scan/ sub-folders: only Sum/ was converted, use --scans "
              "for the single scans")
    print(f"\n{ok} measurements converted, {failed} with failures, {skipped} skipped")
    return 1 if failed else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", type=Path, help="folder (searched recursively) with TIF/.DAT/.meas/.exp files")
    ap.add_argument("-o", "--output", type=Path, default=Path("nexus_out"), help="output folder for .nxs files")
    ap.add_argument("-e", "--eln", type=Path, action="append", default=[],
                    help="ELN YAML file or folder of YAML files (repeatable; later files override earlier ones)")
    ap.add_argument("--no-individual", action="store_true", help="do not write one .nxs per TIF image")
    ap.add_argument("--scans", action="store_true",
                    help="where steps have Sum/ and Scan/ sub-folders, convert the single scans of all steps "
                         "(one stack plus one file per scan) instead of the sums")
    ap.add_argument("--overwrite", action="store_true", help="replace existing .nxs files")
    a = ap.parse_args(argv)
    from pynxtools_nanoesca.core import eln_files_in

    return convert_all(a.input.resolve(), a.output, [str(p) for p in eln_files_in(a.eln)], a.overwrite,
                       not a.no_individual, a.scans)


if __name__ == "__main__":
    sys.exit(main())

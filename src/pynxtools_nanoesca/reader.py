"""pynxtools reader for energy-filtered PEEM data of the NanoESCA at ELI ALPS (NXmpes_peem).

Usage (the NXmpes_peem definition has to be visible to pynxtools, see ``nanoesca-definitions``):

    uv run nanoesca-definitions                  # writes ./.nxdl_overlay and prints the export line
    export NEXUS_DEF_PATH=$PWD/.nxdl_overlay
    dataconverter --reader nanoesca --nxdl NXmpes_peem \\
        data/<measurement>/<name>.DAT data/<measurement>/<name>.meas [<name>.exp] eln/*.yaml \\
        --output out.nxs

Input files
  .DAT / .meas   header + [DataSum] table of the measurement (at least one with the table is needed)
  .exp           optional, experiment file
  .yaml / .yml   optional ELN files (pynxtools ELN format) with metadata that is not in the instrument files;
                 several files are layered in the given order (see eln/)
The TIF images listed in the [DataSum] table are read from the folder of the .DAT/.meas file.
For the .DAT of a ``Scan/`` folder (one [SCAN_nn] table per scan) the option ``series=True`` stacks the single scans
of all steps of the series. Images may also lie in a sub-folder named like the .DAT/.meas file.
Option ``image_index=i`` (``pynxtools.dataconverter.convert.convert(..., image_index=i)``) writes only image i.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Any

import numpy as np
import tifffile
from pynxtools.dataconverter.readers.multi.reader import MultiFormatReader

from pynxtools_nanoesca import core

logger = logging.getLogger("pynxtools")

_CONCEPT = re.compile(r"([A-Z][A-Z_0-9]*)\[[^\]]+\]")


class _KeyMapper:
    """Maps our ``entry``-relative NeXus paths to pynxtools template keys (``CONCEPT[name]`` notation)."""

    def __init__(self, template):
        self.prefixes: set[str] = set()
        for key in template.keys():
            parts = _CONCEPT.sub(lambda m: m.group(1) + "[*]", key).split("/")
            for i in range(2, len(parts) + 1):
                self.prefixes.add("/".join(parts[:i]))

    def key(self, rel: str) -> tuple[str, bool]:
        """Return (template key, documented in the application definition?)."""
        parts = rel.split("/")
        cur, out, documented = "/ENTRY[*]", "/ENTRY[entry]", True
        for i, seg in enumerate(parts):
            cls = core.GROUP_CLASSES.get("/".join(parts[: i + 1]))
            cands = [(seg, seg)]
            if cls:
                concept = cls[2:].upper()
                cands.append((f"{concept}[*]", f"{concept}[{seg}]"))
            for norm, name in cands:
                if f"{cur}/{norm}" in self.prefixes:
                    cur, out = f"{cur}/{norm}", f"{out}/{name}"
                    break
            else:  # not in the definition
                if cls:
                    norm, name = cands[-1]
                elif i < len(parts) - 1:  # undocumented intermediate group (e.g. inside raw_metadata)
                    norm, name = "COLLECTION[*]", f"COLLECTION[{seg}]"
                else:
                    norm, name = cands[0]
                cur, out, documented = f"{cur}/{norm}", f"{out}/{name}", False
        return out, documented


class NanoESCAReader(MultiFormatReader):
    """Reader for NanoESCA PEEM measurements (TIF + .DAT/.meas/.exp [+ side-car .toml])."""

    supported_nxdls = ["NXmpes_peem"]

    def __init__(self, config_file: str | None = None):
        super().__init__(config_file)
        self.extensions = {
            ".dat": self._collect, ".meas": self._collect, ".exp": self._collect,
            ".yaml": self._eln, ".yml": self._eln,
        }
        self.paths: dict[str, Path] = {}
        self.eln_files: list[str] = []

    # ---- file handlers ------------------------------------------------------------------------ #
    def _collect(self, file_path: str) -> dict[str, Any]:
        self.paths[Path(file_path).suffix.lower()] = Path(file_path)
        return {}

    def _eln(self, file_path: str) -> dict[str, Any]:
        self.eln_files.append(file_path)  # layered in the given order
        return {}

    @staticmethod
    def _gzip(array: np.ndarray) -> dict:
        """Template entry for a gzip-compressed dataset with one image per chunk."""
        return {"compress": array, "filter": "gzip", "strength": 4, "chunks": (1, *array.shape[1:])}

    # ---- filling of the template -------------------------------------------------------------- #
    def read(self, template: dict | None = None, file_paths: tuple[str] | None = None,
             objects: tuple[Any] | None = None, **kwargs) -> dict:
        template = super().read(template, file_paths, objects, **kwargs)
        if ".dat" not in self.paths and ".meas" not in self.paths:
            raise ValueError("a .DAT or .meas file with the [DataSum] table is required")
        folder = (self.paths.get(".dat") or self.paths[".meas"]).parent
        tifs = sorted(p for p in folder.iterdir() if p.suffix.lower() in (".tif", ".tiff"))
        m = core.Measurement(folder=folder, tifs=tifs, dat=self.paths.get(".dat"), meas=self.paths.get(".meas"),
                             exp=self.paths.get(".exp"),
                             name=(self.paths.get(".dat") or self.paths[".meas"]).stem)
        scan_folder = core.is_scan_folder(m)
        if scan_folder:  # metadata of the first step applies to the whole series
            m.meas = m.meas or next(iter(sorted(folder.parent.glob("*.meas"))), None)
        doc, raw, rows, modules = core.build_doc(m, core.load_eln(self.eln_files))
        if not rows:
            raise ValueError("no [DataSum] table (image list) found in the .DAT/.meas file")

        if not tifs and (folder / m.name).is_dir():  # images in a sub-folder next to the .DAT/.meas
            m.folder = folder / m.name
            m.tifs = sorted(p for p in m.folder.iterdir() if p.suffix.lower() in (".tif", ".tiff"))
        frames: list[dict] = []
        energies = doc.energies
        if scan_folder and kwargs.get("series"):  # all steps of the series in one stack
            frames = core.scan_series(m.dat)
            rows = [f["row"] for f in frames]
            files = [f["file"] if f["file"].exists() else None for f in frames]
            energies = np.array([float(r[0]) for r in rows])
            doc.items["title"] = core.Item(m.dat.parent.parent.parent.name, kind="derived")
        elif scan_folder:
            files = [core.resolve_tif(m, r[11], len(rows)) for r in rows]
            frames = [f for f in core.scan_series(m.dat) if f["file"].parent == folder]
        else:
            files = [core.resolve_tif(m, r[11] if len(r) > 11 else "", len(rows)) for r in rows]
        if any(f is None for f in files):
            raise ValueError("TIF images listed in the [DataSum] table were not found in " + str(folder))
        series = bool(frames) or doc.image_series
        coords: dict[str, tuple[np.ndarray, str | None]] = {}  # additional axes along the first dimension
        if series:
            coords["frame"] = (np.arange(1, len(rows) + 1), None)
            start, per_image = (doc.items.pop(f"data/delay_{k}", None) for k in ("start", "per_image"))
            if start and per_image:  # nominal delay from the ELN
                coords["delay"] = (start.value + per_image.value * np.arange(len(rows)), start.units)
        if frames:
            for key in ("delay_step", "scan_number", "delay_stage_position"):
                if all(f[key] is not None for f in frames):
                    coords[key] = (np.array([f[key] for f in frames]), None)
        image_index = kwargs.get("image_index")
        if image_index is not None:  # single-image file: same metadata, one energy
            rows, files = [rows[image_index]], [files[image_index]]
            energies = energies[[image_index]]
            coords = {k: (v[[image_index]], u) for k, (v, u) in coords.items()}
            if frames:
                frames = [frames[image_index]]
                doc.items["start_time"] = core.Item(frames[0]["step_start_time"], kind="derived")
            doc.items["title"] = core.Item(f"{doc.items['title'].value} [{files[0].stem}]", kind="derived")
            doc.items["instrument/electronanalyzer/energydispersion/energy_scan_mode"] = core.Item(
                "fixed_energy", kind="derived")
        stack = np.stack([tifffile.imread(f) for f in files])
        n, ny, nx = stack.shape
        # first axis of the stack: energy for spectra, delay (or image number) for series at fixed energy
        first = "delay" if "delay" in coords else "frame" if "frame" in coords else "energy"

        mapper = _KeyMapper(template)
        entries: dict[str, Any] = {}

        def put(rel: str, value, units: str | None = None):
            if "@" in rel:  # attribute of a group or dataset
                gpath, attr = rel.split("@")
                entries[(mapper.key(gpath)[0] if gpath else "/ENTRY[entry]") + "/@" + attr] = value
                return
            key, documented = mapper.key(rel)
            if value is not None and not documented:
                logger.debug("%s is not part of the application definition", rel)
            entries[key] = value
            if units:
                entries[key + "/@units"] = units

        # 1. metadata items (instrument files, side-car, converter defaults)
        for rel, it in doc.items.items():
            if it.value is not core._PLACEHOLDER and rel != "definition@version":  # set by pynxtools
                put(rel, it.value, it.units)
        put("@default", "data")

        # 2. image stack and axes
        put("data/data", self._gzip(stack), "counts")
        put("data@signal", "data")
        put("data/energy", energies, "eV")
        put("data@energy_indices", 0)
        axes = core.compute_axes(doc, ny, nx)
        for name, (values, units, _long_name) in axes["datasets"].items():
            put(f"data/{name}", values, units)
        for name, (values, units) in coords.items():
            put(f"data/{name}", values, units)
            put(f"data@{name}_indices", 0)
        put("data@axes", [first, *axes["order"]])
        for k, v in axes["indices"].items():
            put(f"data@{k}", v)
        put("instrument/electronanalyzer/fast_axes", axes["order"])

        # 3. NXmpes detector raw_data (links to the same data), energy calibration
        rd = "instrument/electronanalyzer/detector/raw_data"
        entries[mapper.key(f"{rd}/raw")[0]] = {"link": "/entry/data/data"}
        entries[mapper.key(f"{rd}/energy")[0]] = {"link": "/entry/data/energy"}
        entries[mapper.key(f"{rd}/energy")[0] + "/@units"] = "eV"
        put(f"{rd}@signal", "raw")
        put(f"{rd}@axes", ["energy", "pixel_y", "pixel_x"])
        put(f"{rd}@energy_indices", 0)
        put(f"{rd}/pixel_y", np.arange(1, ny + 1))
        put(f"{rd}/pixel_x", np.arange(1, nx + 1))
        put("energy_axis_calibration/calibrated_axis", energies, "eV")

        # 4. contrast-stretched 8-bit preview
        preview = np.zeros(stack.shape, dtype=np.uint8)
        window = np.zeros((n, 2))
        for i in range(n):
            preview[i], window[i] = core.stretch(stack[i])
        put("additional_data/preview/data", self._gzip(preview))
        put("additional_data/preview/window_min", window[:, 0], "counts")
        put("additional_data/preview/window_max", window[:, 1], "counts")
        put("additional_data/preview@signal", "data")
        put("additional_data/preview@axes", [first, *axes["order"]])
        if first != "energy":
            put(f"additional_data/preview/{first}", *coords[first])
            put(f"additional_data/preview@{first}_indices", 0)
        put("additional_data/preview/energy", energies, "eV")
        for name, (values, units, _long_name) in axes["datasets"].items():
            put(f"additional_data/preview/{name}", values, units)
        put("additional_data/preview@energy_indices", 0)
        for k, v in axes["indices"].items():
            put(f"additional_data/preview@{k}", v)

        # 5. original instrument metadata (not part of the application definition)
        clean = lambda s: re.sub(r"[/\s]", "_", s)  # noqa: E731
        for kind, sections in raw.items():
            for sec, kv in sections.items():
                for k, v in kv.items():
                    put(f"raw_metadata/{kind}/{clean(sec)}/{clean(k)}", v)
        if frames:
            put("raw_metadata/datasum/step_start_time", [f["step_start_time"] for f in frames])
        for j, cname in enumerate(core.DATASUM_COLUMNS):
            col = [r[j] for r in rows]
            put(f"raw_metadata/datasum/{cname}", col if cname == "file" else np.array(col, dtype=float))
        for mod, paras in modules.items():
            for k, v in paras.items():
                put(f"instrument/electronanalyzer/module_settings/{clean(mod)}/{k}", v)

        template.update(entries)
        template.remove_none_values()
        return template


READER = NanoESCAReader

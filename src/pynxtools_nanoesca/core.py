#!/usr/bin/env python3
"""Parsing of NanoESCA (ELI-ALPS) PEEM measurements and metadata assembly for the NXmpes_peem definition.

Input  : directories holding the per-energy ``*.TIF`` images together with the ``.DAT`` / ``.meas`` /
         ``.exp`` text files written by FOCUS ProNanoESCA, plus optional ELN YAML files (pynxtools format)
         with metadata that is not in the instrument files.
Output : a ``Doc`` (NeXus path -> value/units/provenance) that the pynxtools reader fills into the template.
"""

from __future__ import annotations

import fnmatch
import re
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
import yaml

__version__ = "0.1.0"
PEEM_DEFINITION_VERSION = "0.1.0"  # version of NXmpes_peem (NXmpes_peem.nxdl.xml)
INSTRUMENT_TZ = ZoneInfo("Europe/Budapest")  # ELI-ALPS, Szeged

# --------------------------------------------------------------------------- #
# Constants that are NOT stored in the instrument files (reported as "default")
# --------------------------------------------------------------------------- #
DEFAULTS = {
    "instrument/device_information/vendor": "Scienta Omicron",
    "instrument/device_information/model": "NanoESCA",
    "instrument/electronanalyzer/device_information/vendor": "Scienta Omicron",
    "instrument/electronanalyzer/device_information/model": "NanoESCA energy filter",
    "instrument/electronanalyzer/description": (
        "Imaging double-hemispherical energy filter of the NanoESCA photoemission electron microscope"
    ),
    "instrument/electronanalyzer/energydispersion/scheme": "double hemispherical",
    "instrument/electronanalyzer/energydispersion/device_information/vendor": "Scienta Omicron",
    "instrument/electronanalyzer/energydispersion/device_information/model": "NanoESCA double hemispherical analyser",
    "instrument/electronanalyzer/detector/amplifier_type": "MCP",
    "sample/situation": "vacuum",
}
CAM_TYPES = {4: ("Hamamatsu", "ORCA C13 camera", "Phosphor+CMOS")}

GROUP_CLASSES = {
    "user": "NXuser", "instrument": "NXinstrument",
    "instrument/device_information": "NXfabrication",
    "instrument/source_probe": "NXsource",
    "instrument/source_probe/device_information": "NXfabrication",
    "instrument/beam_probe": "NXbeam",
    "instrument/source_pump": "NXsource",
    "instrument/source_pump/device_information": "NXfabrication",
    "instrument/beam_pump": "NXbeam",
    "instrument/electronanalyzer": "NXelectronanalyzer",
    "instrument/electronanalyzer/device_information": "NXfabrication",
    "instrument/electronanalyzer/collectioncolumn": "NXcollectioncolumn",
    "instrument/electronanalyzer/collectioncolumn/device_information": "NXfabrication",
    "instrument/electronanalyzer/collectioncolumn/field_aperture": "NXaperture",
    "instrument/electronanalyzer/collectioncolumn/contrast_aperture": "NXaperture",
    "instrument/electronanalyzer/collectioncolumn/iris": "NXaperture",
    "instrument/electronanalyzer/energy_resolution": "NXresolution",
    "instrument/electronanalyzer/energydispersion": "NXenergydispersion",
    "instrument/electronanalyzer/energydispersion/device_information": "NXfabrication",
    "instrument/electronanalyzer/energydispersion/entrance_slit": "NXaperture",
    "instrument/electronanalyzer/energydispersion/exit_slit": "NXaperture",
    "instrument/electronanalyzer/detector": "NXelectron_detector",
    "instrument/electronanalyzer/detector/device_information": "NXfabrication",
    "instrument/electronanalyzer/detector/raw_data": "NXdata",
    "instrument/pressure_gauge": "NXsensor",
    "energy_axis_calibration": "NXcalibration", "sample": "NXsample",
    "sample/history": "NXhistory", "sample/history/sample_preparation": "NXactivity",
    "sample/temperature_env": "NXenvironment",
    "sample/temperature_env/temperature_sensor": "NXsensor",
    "sample/gas_pressure_env": "NXenvironment",
    "sample/gas_pressure_env/pressure_gauge": "NXsensor",
    "sample/bias_env": "NXenvironment", "sample/bias_env/voltmeter": "NXsensor",
    "data": "NXdata", "raw_metadata": "NXcollection",
    "additional_data": "NXcollection", "additional_data/preview": "NXdata",
}

DATASUM_COLUMNS = ["axis", "counter1", "counter2", "counter3", "ai1", "ai2", "ai3", "ai4",
                   "unassigned_9", "unassigned_10", "unassigned_11", "file"]


# --------------------------------------------------------------------------- #
# Parsing of the FOCUS ProNanoESCA text files
# --------------------------------------------------------------------------- #
def _coerce(raw: str):
    raw = raw.strip()
    if len(raw) >= 2 and raw[0] == raw[-1] == '"':
        return raw[1:-1]
    if raw in ("TRUE", "FALSE"):
        return raw == "TRUE"
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        return raw


def read_text(path: Path) -> str:
    return path.read_bytes().decode("latin-1").replace("\r\n", "\n").replace("\r", "\n")


def parse_ini(path: Path) -> tuple[dict[str, dict], list[list[str]]]:
    """Return ({section: {key: value}}, datasum_rows) of a .DAT/.meas/.exp file.

    The .DAT of a ``Scan/`` folder has one table per scan ([SCAN_01], ...) instead of [DataSum]; the rows of all
    scans are returned, each with the scan number appended as last column."""
    sections: dict[str, dict] = {}
    rows: list[list[str]] = []
    cur: dict | None = None
    in_sum = False
    scan = None
    for line in read_text(path).split("\n"):
        if not line.strip():
            continue
        m = re.fullmatch(r"\[(.+)\]", line.strip())
        if m:
            sm = re.fullmatch(r"SCAN_(\d+)", m.group(1))
            scan = int(sm.group(1)) if sm else None
            in_sum = m.group(1) == "DataSum" or scan is not None
            cur = sections.setdefault(m.group(1), {})
            continue
        if in_sum:
            row = [c.strip().strip('"') for c in line.split("\t")]
            rows.append(row if scan is None else [*row, scan])
        elif cur is not None and "=" in line:
            k, v = line.split("=", 1)
            cur[k.strip()] = _coerce(v)
    return sections, rows


def lens_modules(sections: dict[str, dict]) -> dict[str, dict]:
    """Voltages of the electron-optical modules from the PEEM section of old-style .meas/.exp."""
    peem = sections.get("PEEM") or sections.get("MEAS01_PEEM") or {}
    mods: dict[str, dict] = {}
    for k, v in peem.items():
        m = re.fullmatch(r"MOD(\d+)_NAME", k)
        if m:
            n = m.group(1)
            paras = {}
            for i in range(1, 9):
                pn = peem.get(f"MOD{n}_PARA{i}_NAME")
                if pn is None:
                    break
                paras[pn] = peem.get(f"MOD{n}_PARA{i}_VALUE")
            mods[str(v)] = paras
    return mods


# --------------------------------------------------------------------------- #
# Discovery of measurements
# --------------------------------------------------------------------------- #
@dataclass
class Measurement:
    folder: Path
    tifs: list[Path]
    dat: Path | None = None
    meas: Path | None = None
    exp: Path | None = None
    name: str = ""


def _find(folder: Path, suffix: str) -> list[Path]:
    return sorted(p for p in folder.iterdir() if p.is_file() and p.suffix.lower() == suffix)


def discover(root: Path) -> list[Measurement]:
    found = []
    for d in sorted({p.parent for p in root.rglob("*") if p.suffix.lower() in (".tif", ".tiff")}):
        m = Measurement(folder=d, tifs=_find(d, ".tif") + _find(d, ".tiff"))
        for up in (d, d.parent, d.parent.parent):  # Sum/ sub-folders keep .meas/.exp one or two levels up
            dats, meass, exps = _find(up, ".dat"), _find(up, ".meas"), _find(up, ".exp")
            m.dat = m.dat or (dats[0] if dats else None)
            m.meas = m.meas or (meass[0] if meass else None)
            m.exp = m.exp or (exps[0] if exps else None)
        m.name = (m.dat or m.meas).stem if (m.dat or m.meas) else d.name
        found.append(m)
    return found


def is_scan_folder(m: Measurement) -> bool:
    """True for a ``Scan/`` folder holding the single scans of one step ([SCAN_nn] tables in its .DAT)."""
    return bool(m.dat) and m.dat.parent == m.folder and "SCAN_01" in parse_ini(m.dat)[0]


def scan_series(dat: Path) -> list[dict]:
    """All single scans of the series that ``dat`` (``<series>/<step>/Scan/<name>.DAT``) belongs to.

    Steps are ordered by acquisition time, images by scan number within a step. The delay-stage position is
    accumulated from the stage commands of the steps (EXCOM_PARA02: absolute, EXCOM_PARA03: relative move)."""
    steps = []
    for d in sorted(dat.parent.parent.parent.glob("*/Scan")):
        dats, meass = _find(d, ".dat"), _find(d.parent, ".meas")
        if not dats:
            raise ValueError(f"no .DAT file in {d}")
        sections, rows = parse_ini(dats[0])
        config = parse_ini(meass[0])[0].get("CONFIG", {}) if meass else {}
        stamp = datetime.strptime(sections["HEAD"]["TIMESTAMP"], "%d.%m.%Y %H:%M:%S")
        steps.append((stamp, d, rows, config))
    frames, position = [], None
    for step, (stamp, folder, rows, config) in enumerate(sorted(steps, key=lambda s: s[:2]), 1):
        if config.get("EXCOM_PARA02_MODE") == 1:
            position = config["EXCOM_PARA02_VALUE"]
        if config.get("EXCOM_PARA03_MODE") == 1 and position is not None:
            position += config["EXCOM_PARA03_VALUE"]
        for r in rows:
            frames.append({"row": r, "file": folder / r[11], "delay_step": step, "scan_number": r[-1],
                           "delay_stage_position": position,
                           "step_start_time": stamp.replace(tzinfo=INSTRUMENT_TZ).isoformat()})
    return frames


# --------------------------------------------------------------------------- #
# Collected NeXus content with provenance
# --------------------------------------------------------------------------- #
@dataclass
class Item:
    value: object
    units: str | None = None
    kind: str = "measured"  # measured | derived | inferred | default | sidecar
    source: str = ""
    note: str = ""


@dataclass
class Doc:
    items: dict[str, Item] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    energies: np.ndarray | None = None  # kinetic energy of every row of the image table
    image_series: bool = False  # images taken one after the other at fixed energy

    def put(self, path, value, units=None, kind="measured", source="", note=""):
        if value is None or (isinstance(value, str) and value.strip() == ""):
            return
        self.items[path] = Item(value, units, kind, source, note)

    def warn(self, msg):
        self.warnings.append(msg)


_PLACEHOLDER = object()  # marks datasets that are written separately (image stack, axes)


def _time_iso(stamp: str) -> str:
    return datetime.strptime(stamp, "%d.%m.%Y %H:%M:%S").replace(tzinfo=INSTRUMENT_TZ).isoformat()


def infer_polarization(*texts: str) -> str | None:
    for t in texts:
        m = re.search(r"(?<![A-Za-z])([sSpP])[-_ ]?pol", t)
        if m:
            return m.group(1).lower()
    return None


def build_doc(m: Measurement, sidecar: dict) -> tuple[Doc, dict, list[list[str]], dict]:
    doc = Doc()
    dat_s, dat_rows = parse_ini(m.dat) if m.dat else ({}, [])
    meas_s, meas_rows = parse_ini(m.meas) if m.meas else ({}, [])
    exp_s, _ = parse_ini(m.exp) if m.exp else ({}, [])
    rows = dat_rows or meas_rows

    # parameter lookup: .DAT [HEAD]  >  .meas ([HEAD] or [CONFIG])  >  matching .exp measurement
    layers = []
    if "HEAD" in dat_s:
        layers.append((m.dat.name, dat_s["HEAD"]))
    if "HEAD" in meas_s:
        layers.append((m.meas.name, meas_s["HEAD"]))
    if "CONFIG" in meas_s:
        cfg = dict(meas_s["CONFIG"])
        for sec in ("DLD", "CAM", "EVENT_COUNTING"):
            cfg.update({k: v for k, v in meas_s.get(sec, {}).items() if k not in cfg})
        layers.append((m.meas.name, cfg))
    meas_name = next((l.get("MEASUREMENT_NAME") or l.get("NAME") for _, l in layers), m.name)
    for sec in exp_s:
        if re.fullmatch(r"MEAS\d+_CONFIG", sec) and exp_s[sec].get("NAME") == meas_name:
            layers.append((m.exp.name, exp_s[sec]))
    if not layers:
        doc.warn("no .DAT/.meas metadata found for this folder")

    def P(key, default=None):
        for _, layer in layers:
            if key in layer:
                return layer[key]
        return default

    def S(key):
        return next((src for src, layer in layers if key in layer), "")

    def put(path, key, units=None, conv=lambda v: v, **kw):
        v = P(key)
        if v is not None and v != "":
            doc.put(path, conv(v), units, source=f"{S(key)}:{key}", **kw)
        return v

    dirs = " ".join(p.name for p in [m.folder, *m.folder.parents][:3])
    real_space = P("FOV_MODE") == 1
    reciprocal = P("FOV_MODE") == 2

    # ---- entry ----------------------------------------------------------- #
    doc.put("definition", "NXmpes_peem", kind="default", source="converter")
    doc.put("definition@version", PEEM_DEFINITION_VERSION, kind="default", source="converter",
            note="version of the NXmpes_peem application definition (extends NXmpes)")
    doc.put("title", meas_name, source=f"{S('MEASUREMENT_NAME') or S('NAME')}:MEASUREMENT_NAME")
    ts = P("TIMESTAMP")
    if ts:
        doc.put("start_time", _time_iso(ts), source=f"{S('TIMESTAMP')}:TIMESTAMP", kind="derived",
                note="TIMESTAMP assumed to be the acquisition start in local time Europe/Budapest")
    if real_space:
        doc.put("method", "energy-filtered photoemission electron microscopy, real-space imaging",
                kind="derived", source="FOV_MODE=1")
    elif reciprocal:
        doc.put("method", "energy-filtered photoemission electron microscopy, momentum-space imaging",
                kind="derived", source="FOV_MODE=2")

    # ---- user ------------------------------------------------------------ #
    op = put("user/name", "OPERATOR")
    put("user/affiliation", "INSTITUTION")
    if op and len(str(op)) <= 4:
        doc.warn(f"operator '{op}' is only initials; a full name/ORCID is needed for FAIR user info")

    # ---- instrument ------------------------------------------------------ #
    doc.put("instrument/name", "NanoESCA", kind="default", source="converter")
    for k, v in DEFAULTS.items():
        doc.put(k, v, kind="default", source="converter")
    dev_id = P("DEVICE_ID")
    if dev_id is not None:
        for p in ("instrument", "instrument/electronanalyzer"):
            doc.put(f"{p}/device_information/identifier", str(dev_id), source=f"{S('DEVICE_ID')}:DEVICE_ID")
    # light source
    pol = infer_polarization(meas_name or "", dirs)
    src_txt = f"{meas_name} {dirs}"
    if re.search(r"HH|XUV", src_txt):
        doc.put("instrument/source_probe/type", "HHG laser", kind="inferred", source="file/folder name")
    elif re.search(r"He[-_ ]?I", src_txt):
        doc.put("instrument/source_probe/type", "UV lamp", kind="inferred", source="file/folder name")
    doc.put("instrument/source_probe/probe", "photon", kind="default", source="converter")
    doc.put("instrument/source_probe/associated_beam", "/entry/instrument/beam_probe", kind="derived",
            source="converter")
    doc.put("instrument/beam_probe/associated_source", "/entry/instrument/source_probe", kind="derived",
            source="converter")
    eph = put("instrument/beam_probe/incident_energy", "E_PH", "eV")
    eph_comment = P("E_PH_COMMENT", "")
    if eph is not None and eph_comment in ("Not Specified", "Hg-Lamp", ""):
        doc.warn(f"E_PH={eph} eV carries the comment '{eph_comment}' - it is a manually entered "
                 "configuration value, not a measured photon energy; please confirm")
    if eph is not None and eph < 10 and re.search(r"HH|XUV|He", src_txt):
        doc.warn(f"E_PH={eph} eV looks like the instrument default (Hg lamp) but the name indicates "
                 "an XUV/He source: the photon energy is probably WRONG in the files; "
                 "supply it via the side-car file")
    if pol:
        doc.put("instrument/beam_probe/polarization_label", pol + "-polarised", kind="inferred",
                source="file/folder name")
        doc.put("instrument/beam_probe/incident_polarization", [1.0, 1.0 if pol == "p" else -1.0, 0.0, 0.0],
                kind="inferred", source="s/p label in file/folder name",
                note="Stokes vector in the scattering-plane frame (S1=+1: p, S1=-1: s), ideal linear polarisation assumed")

    # electron analyser / column
    ea = "instrument/electronanalyzer"
    put(f"{ea}/work_function", "W_ANA", "eV")
    doc.put(f"{ea}/slow_axes", "energy", kind="derived", source="converter",
            note="energy is scanned image by image; 2-D image acquired in parallel")
    cc = f"{ea}/collectioncolumn"
    if real_space:
        doc.put(f"{cc}/scheme", "spatial dispersive", kind="derived", source="FOV_MODE=1")
        doc.put(f"{cc}/lens_mode", "real-space imaging", kind="derived", source="FOV_MODE=1")
        doc.put(f"{cc}/projection", "real", kind="derived", source="FOV_MODE=1")
    elif reciprocal:
        doc.put(f"{cc}/scheme", "momentum dispersive", kind="derived", source="FOV_MODE=2")
        doc.put(f"{cc}/lens_mode", "momentum-space imaging", kind="derived", source="FOV_MODE=2")
        doc.put(f"{cc}/projection", "reciprocal", kind="derived", source="FOV_MODE=2")
    doc.put(f"{cc}/device_information/vendor", "Scienta Omicron", kind="default", source="converter")
    doc.put(f"{cc}/device_information/model", "NanoESCA PEEM column", kind="default", source="converter")
    for grp, key, nm in (("contrast_aperture", "CONTRAST_APERTURE", "contrast aperture"),
                         ("field_aperture", "FIELD_APERTURE", "field aperture"),
                         ("iris", "IRIS_DIAMETER", "iris")):
        v = put(f"{cc}/{grp}/size", key, "um",
                note=f"unit micrometre assumed for {nm} (not stated in file)")
        if v is not None:
            doc.put(f"{cc}/{grp}/shape", "circle", kind="default", source="converter")
    for ax in ("X", "Y"):
        put(f"{cc}/contrast_aperture/position_{ax.lower()}", f"CONTRAST_POS_{ax}")
    ed = f"{ea}/energydispersion"
    put(f"{ed}/pass_energy", "EPASS", "eV")
    put(f"{ed}/entrance_slit/size", "SLIT_EA1_VALUE", "mm", note="unit mm assumed")
    put(f"{ed}/exit_slit/size", "SLIT_EA2_VALUE", "mm", note="unit mm assumed")
    n_axis = len(set(row_energies(rows, P))) if rows else P("AXIS_N", 0)
    doc.put(f"{ed}/energy_scan_mode", "fixed_analyzer_transmission" if n_axis > 1 else "fixed_energy",
            kind="derived", source="AXIS_N", note="constant pass energy, sample-voltage scan assumed")
    det = f"{ea}/detector"
    cam = P("CAM_TYPE", P("USED_CAM_TYPE"))
    if cam in CAM_TYPES:
        doc.put(f"{det}/device_information/vendor", CAM_TYPES[cam][0], kind="derived",
                source=f"CAM_TYPE={cam}")
        doc.put(f"{det}/device_information/model", CAM_TYPES[cam][1], kind="derived",
                source=f"CAM_TYPE={cam}")
        doc.put(f"{det}/detector_type", CAM_TYPES[cam][2], kind="derived", source=f"CAM_TYPE={cam}",
                note="camera behind MCP + phosphor screen assumed")
    elif cam is not None:
        doc.warn(f"unknown CAM_TYPE={cam}; detector_type not set")
    put(f"{det}/dwell_time", "DWELL_TIME", "ms", conv=float, note="unit ms assumed")
    put(f"{det}/binning", "BINNING")
    put(f"{det}/n_scans", "N_SCAN")
    for k in ("ROI_LEFT", "ROI_TOP", "ROI_RIGHT", "ROI_BOTTOM"):
        put(f"{det}/{k.lower()}", k)

    # ---- sample ---------------------------------------------------------- #
    put("sample/name", "SAMPLE")
    put("sample/position_x", "SAMPLE_POS_X")
    put("sample/position_y", "SAMPLE_POS_Y")

    # ---- calibration check of energy axis -------------------------------- #
    energies = row_energies(rows, P)
    start, stop, step = P("AXIS_START"), P("AXIS_STOP"), P("AXIS_STEP")
    if rows:
        if P("AXIS_N") is not None and P("AXIS_N") != len(rows):
            doc.warn(f"AXIS_N={P('AXIS_N')} but DataSum lists {len(rows)} images")
        if len(rows) > 1 and start is not None and stop is not None:
            tol = abs(step or 0) * 1.01 + 1e-3  # AXIS_STOP is only nominal (last point may overshoot by < 1 step)
            if abs(energies[0] - start) > tol or abs(energies[-1] - stop) > tol:
                doc.warn(f"energy axis in DataSum ({energies[0]}..{energies[-1]}) differs from "
                         f"AXIS_START/STOP ({start}..{stop}); DataSum values are used")
    axis_name = P("AXIS_NAME", "")
    if axis_name and axis_name != "E-EF" and P("AXIS_TYPE") != 0:
        doc.warn(f"unexpected AXIS_NAME '{axis_name}'")
    # confirmed by the instrument scientist: E-EF is kinetic energy relative to the Fermi level
    doc.put("data/energy@type", "kinetic", kind="derived", source=f"AXIS_NAME='{axis_name}'")
    doc.put("energy_axis_calibration/physical_quantity", "energy", kind="derived", source="converter")
    doc.put("instrument/electronanalyzer/detector/raw_data/energy@type", "kinetic", kind="derived",
            source="AXIS_NAME")

    # ---- spatial / momentum calibration ---------------------------------- #
    fov = None
    mm = re.search(r"FoV(\d+)", meas_name or "")
    if real_space and mm:
        fov = float(mm.group(1))
        doc.put("data/field_of_view", fov, "um", kind="inferred", source="'FoV..' in measurement name",
                note="assumed to be the full 1024-px image width in micrometres")
    elif real_space:
        doc.warn("no field-of-view in the files: real-space axes remain in pixels")
    if reciprocal:
        doc.warn("momentum-space image: k-axis calibration (1/Angstrom per pixel) is not in the files; "
                 "axes remain in pixels")

    # ---- sources / flags --------------------------------------------------- #
    # placeholders for datasets written by write_nexus()
    for p in ("data/data", "data/energy", "data@signal", "data@energy_indices",
              "instrument/electronanalyzer/detector/raw_data/raw",
              "instrument/electronanalyzer/detector/raw_data@signal",
              "instrument/electronanalyzer/detector/raw_data/energy",
              "energy_axis_calibration/calibrated_axis"):
        doc.items[p] = Item(_PLACEHOLDER, kind="derived", source="converter")
    doc.items["data/energy"].units = "eV"

    # operator initials -> full name / ORCID from the side-car [operators.<initials>] tables
    info = sidecar.get("operators", {}).get(str(op))
    if info:
        for key, path in (("name", "user/name"), ("ORCID", "user/ORCID"), ("affiliation", "user/affiliation")):
            if key in info:
                doc.items[path] = Item(info[key], kind="sidecar", source=f"side-car operators.{op}")
        doc.warnings = [w for w in doc.warnings if not w.startswith("operator '")]

    # side-car overrides (defaults first, then the entry matching this measurement)
    over = dict(sidecar.get("defaults", {}))
    for pat, vals in sidecar.get("measurements", {}).items():
        # a pattern may list several globs separated by "|"
        if any(fnmatch.fnmatch(t, g) for g in pat.split("|")
               for t in (meas_name or "", m.folder.name, m.folder.as_posix())):
            over.update(vals)
    for path, val in over.items():
        units = None
        if isinstance(val, dict):
            units, val = val.get("units"), val["value"]
        doc.items[path] = Item(val, units, "sidecar", "side-car file")
    # momentum scale (1/Angstrom per pixel), origin and rotation: only meaningful for momentum-space images
    kkeys = ("data/k_per_pixel", "data/k_origin_pixel", "data/k_rotation", "data/k_rotation_description")
    if reciprocal and "data/k_per_pixel" in doc.items:
        doc.warnings = [w for w in doc.warnings if not w.startswith("momentum-space image: k-axis")]
        if "data/k_origin_pixel" not in doc.items:
            doc.put("data/k_origin_pixel", "image centre", kind="inferred",
                    source="converter", note="Gamma (k=0) assumed at the image centre")
        doc.put("data/k_axes_convention", "kx along image columns, decreasing from left to right; ky along image "
                "rows, decreasing from top to bottom (k = 0 at the origin pixel), as in the paper",
                kind="derived", source="converter")
    else:
        for k in kkeys:
            doc.items.pop(k, None)
    if "instrument/beam_probe/incident_energy" in over:  # E_PH of the file is superseded
        doc.warnings = [w for w in doc.warnings if not w.startswith("E_PH=")]

    doc.energies = row_energies(rows, P)
    doc.image_series = P("AXIS_TYPE") == 0 and len(rows) > 1

    raw = {"dat": dat_s, "meas": meas_s, "exp": exp_s}
    return doc, raw, rows, lens_modules(meas_s) or lens_modules(exp_s)


def row_energies(rows: list, P) -> np.ndarray:
    """Kinetic energy of every image. With AXIS_TYPE=0 (image series at fixed energy) the first column of the
    table is only the image number; the energy is then the fixed analyser energy E_SPL."""
    if P("AXIS_TYPE") == 0 and P("E_SPL") is not None:
        return np.full(len(rows), float(P("E_SPL")))
    return np.array([float(r[0]) for r in rows])


PREVIEW_PERCENTILES = (0.5, 99.5)


def stretch(img: np.ndarray) -> tuple[np.ndarray, tuple[float, float]]:
    """8-bit contrast-stretched copy of one image (like ImageJ's auto brightness/contrast)."""
    lo, hi = np.percentile(img, PREVIEW_PERCENTILES)
    if hi <= lo:  # sparse low-count image: percentile window collapsed, fall back to the full range
        lo, hi = float(img.min()), float(img.max())
    if hi <= lo:
        return np.zeros(img.shape, np.uint8), (float(lo), float(hi))
    out = np.clip((img.astype(np.float32) - lo) / (hi - lo), 0, 1) * 255
    return out.round().astype(np.uint8), (float(lo), float(hi))


def resolve_tif(m: Measurement, name: str, n_rows: int) -> Path | None:
    p = m.folder / name
    if p.exists():
        return p
    low = {t.name.lower(): t for t in m.tifs}
    if name.lower() in low:
        return low[name.lower()]
    if n_rows == 1 and len(m.tifs) == 1:
        return m.tifs[0]
    return None


def compute_axes(doc: "Doc", ny: int, nx: int) -> dict:
    """Image axes of the (energy, rows, columns) stack: calibrated spatial (real space), calibrated
    momentum (momentum space, if k_per_pixel is known) or plain pixel numbers.

    Returns {"datasets": {name: (values, units, long_name)}, "order": [row axis, column axis],
    "indices": {"<axis>_indices": dim}}."""
    fov = doc.items.get("data/field_of_view")
    if fov is not None and fov.value is not None:
        um = float(fov.value) / nx
        return {"datasets": {
                    "spatial0": ((np.arange(ny) - (ny - 1) / 2) * um, "um", "vertical image axis"),
                    "spatial1": ((np.arange(nx) - (nx - 1) / 2) * um, "um", "horizontal image axis")},
                "order": ["spatial0", "spatial1"], "indices": {"spatial0_indices": 1, "spatial1_indices": 2}}
    if "data/k_per_pixel" in doc.items:  # momentum-space image with calibrated scale
        dk = float(doc.items["data/k_per_pixel"].value)
        org = doc.items["data/k_origin_pixel"].value if "data/k_origin_pixel" in doc.items else None
        cx, cy = (float(org[0]), float(org[1])) if isinstance(org, (list, tuple, np.ndarray)) \
            else ((nx - 1) / 2, (ny - 1) / 2)
        return {"datasets": {  # kx decreases left -> right, ky decreases top -> bottom (as in the paper)
                    "ky": ((cy - np.arange(ny)) * dk, "1/angstrom", "k_parallel along image rows (decreases top to bottom)"),
                    "kx": ((cx - np.arange(nx)) * dk, "1/angstrom", "k_parallel along image columns (decreases left to right)")},
                "order": ["ky", "kx"], "indices": {"ky_indices": 1, "kx_indices": 2}}
    return {"datasets": {"pixel_y": (np.arange(1, ny + 1), None, None),  # NX_POSINT: pixel numbers start at 1
                         "pixel_x": (np.arange(1, nx + 1), None, None)},
            "order": ["pixel_y", "pixel_x"], "indices": {"pixel_y_indices": 1, "pixel_x_indices": 2}}


# --------------------------------------------------------------------------- #
# ELN YAML files (pynxtools format)
# --------------------------------------------------------------------------- #
_ELN_NAMES = {"orcid": "ORCID"}  # the ELN scaffold writes lower-case names


def _flatten_eln(node: dict, prefix: str = "") -> dict:
    """Nested ELN YAML -> {"sample/work_function": {"value": 4.35, "units": "eV"}, "sample/name": "..."}."""
    out: dict = {}
    for key, val in node.items():
        key = _ELN_NAMES.get(str(key).lower(), str(key))
        path = f"{prefix}/{key}" if prefix else key
        if isinstance(val, dict):
            if "value" in val and not isinstance(val["value"], dict) and set(val) <= {"value", "unit", "units"}:
                if val["value"] is not None:
                    value = val["value"]
                    if isinstance(value, str):  # YAML reads e.g. 1.0e5 (no sign in the exponent) as a string
                        try:
                            value = float(value)
                        except ValueError:
                            pass
                    out[path] = {"value": value, "units": val.get("unit", val.get("units"))}
            else:
                out.update(_flatten_eln(val, path))
        elif val is not None:
            out[path] = val
    return out


def eln_files_in(paths) -> list[Path]:
    """Expand directories to their ``*.yaml``/``*.yml`` files (sorted); keep explicit files in the given order."""
    files: list[Path] = []
    for p in map(Path, paths):
        files += sorted([*p.glob("*.yaml"), *p.glob("*.yml")]) if p.is_dir() else [p]
    return files


def load_eln(paths) -> dict:
    """Layer ELN YAML files into the side-car structure used by ``build_doc``.

    Each file is an ELN in pynxtools format (nested NXDL names, ``{value, unit}`` for quantities). Two optional
    top-level keys select the measurements a file applies to (later files override earlier ones):
      match:           glob or list of globs, matched against measurement name, folder name and folder path
      match_operator:  operator initials as written in the instrument files (file must only contain ``user:``)
    Files without these keys apply to all measurements.
    """
    side: dict = {"defaults": {}, "measurements": {}, "operators": {}}
    for path in eln_files_in(paths):
        node = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        match, operators = node.pop("match", None), node.pop("match_operator", None)
        flat = _flatten_eln(node)
        if isinstance(operators, bool):
            raise ValueError(f"{path}: quote the operator initials (a bare ON/NO/YES is read as a boolean by YAML)")
        if operators:
            info = {k: flat[f"user/{k}"] for k in ("name", "ORCID", "affiliation") if f"user/{k}" in flat}
            for ini in ([operators] if isinstance(operators, str) else operators):
                side["operators"].setdefault(str(ini), {}).update(info)
        elif match:
            pat = "|".join([match] if isinstance(match, str) else match)
            side["measurements"].setdefault(pat, {}).update(flat)
        else:
            side["defaults"].update(flat)
    return side

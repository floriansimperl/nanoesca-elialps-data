# NanoESCA PEEM data -> NeXus (NXmpes_peem)

Converts measurements of the NanoESCA end station at ELI ALPS (per-energy `.TIF` images plus the metadata in
the `.DAT`, `.meas` and `.exp` files) into NeXus/HDF5 files (`.nxs`) following our application definition
**`NXmpes_peem`**, which extends FAIRmat's [`NXmpes`](https://fairmat-nfdi.github.io/nexus_definitions/classes/contributed_definitions/NXmpes.html)
for energy-filtered PEEM in real-space and momentum-space imaging mode. The conversion is done by a
[pynxtools](https://fairmat-nfdi.github.io/pynxtools/) reader plugin (`pynxtools_nanoesca`); files are validated
by pynxtools during the conversion and invalid files are not written.

## Convert

```console
uv sync
uv run src/data_converter.py data -o nexus_out -e eln          # everything below data/ (folder is searched recursively)
uv run src/data_converter.py "data/<measurement folder>" -o nexus_out -e eln
```

For every measurement folder this writes `<name>.nxs` (all energies, `entry/data/data` as `[energy, rows, columns]`,
gzip-compressed) and, in the sub-folder `<name>/`, one `.nxs` per TIF image. Options: `--no-individual` (stack files
only), `--overwrite`, `-e` (repeatable; ELN file or folder). A full run of `data/` needs several GB of disk space.

### Delay series (RABBITT)

```console
uv run src/data_converter.py "data/20240308_RABBITT_XUV-IR_60-2eV" -o nexus_out -e eln --scans
```

If each step folder has `Sum/` and `Scan/` sub-folders, `--scans` converts the single scans instead of the sums:
one stack `<series folder>.nxs` (all steps and scans, in order of acquisition) and one `.nxs` per scan. Without
`--scans` the sums are converted as before. The axes `frame`, `delay_step`, `scan_number` and
`delay_stage_position` (instrument units) describe the first dimension.

A series recorded as one image list at fixed energy (`AXIS_TYPE = 0`, e.g. 2025-10-18) needs no flag. Its energy is
`E_SPL`, and if the ELN gives `data/delay_start` and `data/delay_per_image` a nominal `delay` axis is written.

What is needed per measurement folder: the `.TIF` images and a `.DAT` or `.meas` file with the `[DataSum]` table
(image list) in the folder, its parent or its grandparent; an `.exp` file is optional. Folders without `.DAT`/`.meas`
are skipped.

## ELN files (metadata that is not in the instrument files)

`eln/*.yaml` are ELN files in pynxtools format (nested names of the definition, quantities as `{value, unit}`);
they hold sample, preparation, environment, light source, photon energies, operators (name, ORCID), momentum
scale/origin/rotation and so on. They are layered in file-name order, later files override earlier ones. Besides
standard ELN content a file may have `match` (glob or list of globs, matched against measurement name, folder name
and folder path) or `match_operator` (operator initials in the instrument files, quoted!) to restrict it to the
measurements it applies to; files without these apply to all. To add new measurements copy the closest file in
`eln/` and adapt `match` and the values.

## Single files with the reader / validation

```console
uv run nanoesca-definitions                  # writes ./.nxdl_overlay (pynxtools definitions + NXmpes_peem)
export NEXUS_DEF_PATH=$PWD/.nxdl_overlay
uv run dataconverter --reader nanoesca --nxdl NXmpes_peem <name>.DAT <name>.meas [<name>.exp] eln/*.yaml --output out.nxs
uv run pynx validate out.nxs
```

`data_converter.py` does this itself (it builds the definitions in `~/.cache/pynxtools_nanoesca/`), so the export
is only needed for direct `dataconverter` / `pynx validate` calls. A plain `pynx validate` without it fails with
`'NoneType' object has no attribute 'search_add_child_for'`, because stock pynxtools does not know `NXmpes_peem`.
The easy way to validate converted files is

```console
uv run nanoesca-validate nexus_out/<name>.nxs [more files ...]
```

## Layout

* `src/pynxtools_nanoesca/NXmpes_peem.nxdl.xml` - the application definition
* `src/pynxtools_nanoesca/reader.py` - the pynxtools reader (`dataconverter --reader nanoesca`)
* `src/pynxtools_nanoesca/core.py` - parsing of `.DAT`/`.meas`/`.exp`, ELN loading, assembly of the metadata
* `src/pynxtools_nanoesca/convert.py` - batch driver (`data_converter.py`, `nanoesca-convert`)
* `eln/` - ELN YAML files

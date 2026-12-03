#!/usr/bin/env python3
"""Command-line converter (TIF + .DAT/.meas/.exp -> NXmpes_peem .nxs); see pynxtools_nanoesca/core.py.

    uv run src/data_converter.py data -o nexus_out -e eln
"""
import sys

from pynxtools_nanoesca.convert import main

if __name__ == "__main__":
    sys.exit(main())

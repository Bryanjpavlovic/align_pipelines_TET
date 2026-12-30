#!/usr/bin/env python3
"""Render donor QC from saved WGS reports without activating the calling workflow."""
import sys
from pathlib import Path

if __name__ == "__main__":
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later.")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from donor_qc.cli import main
    main()

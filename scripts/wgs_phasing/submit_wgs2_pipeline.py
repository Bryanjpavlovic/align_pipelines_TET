#!/usr/bin/env python3
"""Run WGS_2 from FASTQs through native CHM13 small-variant calling and phasing."""
import subprocess
from submit_wgs2_mapping import main

if __name__ == '__main__':
    try:
        main(default_stage='all')
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise SystemExit(str(exc))

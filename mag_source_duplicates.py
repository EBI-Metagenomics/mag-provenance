#!/usr/bin/env python3
"""Run mag-provenance: python3 mag_source_duplicates.py --help

The code is in src/mag_provenance/. This file only starts it, so the command stays the
same.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from mag_provenance.cli import main  # noqa: E402

if __name__ == "__main__":
    main()

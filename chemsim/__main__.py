"""Module entrypoint for `python -m chemsim`."""

import sys

from chemsim.cli import main

if __name__ == "__main__":
    sys.exit(main())

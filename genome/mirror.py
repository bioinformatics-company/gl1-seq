#!/usr/bin/env python3
"""A verified local copy of the chain's genome data, as a genome pack.

    python3 -I genome/mirror.py --rpc URL --registry 0xREGISTRY --out genome.gsqpack [--update]
    python3 -I genome/mirror.py --rpc URL --registry 0xREGISTRY --check genome.gsqpack

The same as `python3 -m gl1seq.genome.mirror` (genome/README.md, "A local copy").
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gl1seq.genome.mirror import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())

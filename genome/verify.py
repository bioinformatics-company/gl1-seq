#!/usr/bin/env python3
"""Read genomes back from a pack and rebuild them, checking every id.

    python3 -I genome/verify.py list PACK
    python3 -I genome/verify.py verify PACK [--genome NAME]
    python3 -I genome/verify.py reconstruct PACK --genome NAME --chrom chr21 --hap 1 [-o out.fa]

The same as `python3 -m gl1seq.genome.reader` (genome/README.md).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gl1seq.genome.reader import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())

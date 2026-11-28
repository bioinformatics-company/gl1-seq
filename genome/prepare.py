#!/usr/bin/env python3
"""Prepare a reference genome and public genomes exactly as they will be written on chain.

    python3 -I genome/prepare.py --reference GRCh38.fa --name "GRCh38" --out OUT \
        [--genomes genomes.json] [--chromosomes chr21,chr22] [--jobs 16]

The same as `python3 -m gl1seq.genome.prepare` (genome/README.md), runnable with -I, which the
inputs call for: FASTA and VCF files are downloads, read as data.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gl1seq.genome.prepare import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())

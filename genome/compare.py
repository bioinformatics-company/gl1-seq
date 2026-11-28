#!/usr/bin/env python3
"""Compare a gene across genomes: variants, consequences, frequencies, proteins and their alignment.

    python3 -I genome/compare.py --pack genome.gsqpack --gene BRCA1 [--format summary|json|tsv|vcf|fasta|aln|clustal]
    python3 -I genome/compare.py --rpc URL --registry 0xREGISTRY --gene TP53 --genomes HG00096,HG00097

The same as `python3 -m gl1seq.genome.compare` (genome/README.md, "Genes and proteins across genomes").
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gl1seq.genome.compare import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())

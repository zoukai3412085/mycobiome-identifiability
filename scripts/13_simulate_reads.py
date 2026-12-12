#!/usr/bin/env python3
"""
13_simulate_reads.py

Simulate error-free (or error-bearing) 150-bp reads from a fungal genome, to test
what the classifier does when a species is present in, or absent from, the
reference database.

Usage:
    python3 13_simulate_reads.py <genome.fna.gz> <out.fa> <n_reads> <error_rate>

Example (positive control, 40,000 reads from a database species):
    python3 13_simulate_reads.py data/genomes/Tislandicus.fna.gz pos_Tislandicus.fa 40000 0

Example (negative control, 40,000 reads from a species absent from the database):
    python3 13_simulate_reads.py data/genomes/GCA_003706265.2.fna.gz neg_Nakazawaea.fa 40000 0

Classification (run separately, requires a Kraken2 database):
    kraken2 --db fungi_k2 --confidence 0.1 --report neg_Nakazawaea.report \
            --use-names --output /dev/null neg_Nakazawaea.fa

Then summarise:
    python3 14_summarise_controls.py

The error rate is a uniform per-base substitution probability. 0.005 (0.5%)
approximates Illumina error and was used to confirm that the pattern is a
property of the database rather than of read quality.
"""

import gzip
import random
import sys


def load_genome(path):
    """Read a (possibly gzipped) FASTA into one concatenated string."""
    opener = gzip.open if path.endswith(".gz") else open
    seqs, cur = [], []
    with opener(path, "rt", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                    cur = []
            else:
                cur.append(line.strip())
        if cur:
            seqs.append("".join(cur))
    # keep only contigs long enough to yield a read
    return "".join(s for s in seqs if len(s) >= 500)


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)

    src, out, n, err = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
    random.seed(7)                      # fixed for reproducibility

    genome = load_genome(src)
    length = 150
    bases = "ACGT"

    with open(out, "w") as fh:
        for i in range(n):
            start = random.randint(0, len(genome) - length)
            read = list(genome[start:start + length])
            if err > 0:
                for j in range(length):
                    if random.random() < err:
                        read[j] = random.choice([b for b in bases if b != read[j]])
            fh.write(">r%d\n%s\n" % (i, "".join(read)))

    print("%s: %d reads, error rate %g, source length %d bp"
          % (out, n, err, len(genome)))


if __name__ == "__main__":
    main()

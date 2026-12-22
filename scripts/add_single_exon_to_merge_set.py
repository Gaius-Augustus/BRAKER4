#!/usr/bin/env python3
"""
ET mode: add the single-exon genes of the GeneMark training set to the set
of GeneMark genes that TSEBRA merges with AUGUSTUS.

The merge set (genemark.f.anchored.gtf) holds GeneMark genes confirmed by
hints: multi-exon genes whose introns all have intron hints, and single-exon
genes whose start and stop codon have start/stop hints. RNA-Seq gives no
start/stop hints, so in ET mode no single-exon gene is ever confirmed and
the merge set has none. filterGenemark.pl still puts single-exon genes into
the training set (genemark.f.good.gtf), in proportion to GeneMark's
single-exon rate. BRAKER4 up to 1.0.0 merged them, and on A. thaliana ET
they raised locus sensitivity from 69.2 % to 70.8 % (about half of them are
real genes that AUGUSTUS misses). braker.pl does not merge them.

This script appends those single-exon genes to the merge set. It must run
before scripts/pad_training_genes.py, so that genes added by the padding
never reach braker.gtf. Genes already in the merge set are skipped.

Prints the number of genes added.

Usage:
    add_single_exon_to_merge_set.py genemark.f.good.gtf genemark.f.anchored.gtf
"""

import re
import sys
from collections import OrderedDict

GENE_RE = re.compile(r'gene_id "([^"]+)"')


def genes(path):
    out = OrderedDict()
    with open(path) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            m = GENE_RE.search(cols[8])
            if m:
                out.setdefault(m.group(1), []).append(
                    (cols[2], line if line.endswith("\n") else line + "\n"))
    return out


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    good_path, merge_path = sys.argv[1:]
    merge = genes(merge_path)
    added = []
    for gid, rows in genes(good_path).items():
        if gid in merge:
            continue
        if sum(1 for feat, _ in rows if feat == "CDS") == 1:
            added.append(rows)
    with open(merge_path, "a") as fh:
        for rows in added:
            fh.writelines(line for _, line in rows)
    print(len(added))


if __name__ == "__main__":
    main()

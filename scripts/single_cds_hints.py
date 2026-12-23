#!/usr/bin/env python3
"""
Write the single-exon CDSpart hints for filterGenemark.pl --singleCDSfile.

A hint group (grp= attribute) with exactly one CDSpart hint is an alignment
of a single-exon protein, in BRAKER4 ET mode a single-exon BUSCO protein
aligned by compleasm (c2h hints in hintsfile.gff). filterGenemark.pl then
puts the single-exon GeneMark genes that contain such a hint into the
AUGUSTUS training set before it adds randomly chosen single-exon genes.

This is braker.pl's sub filter_genemark logic: no file when the hints hold
start or stop hints (they anchor single-exon genes already, and
filterGenemark.pl ignores --singleCDSfile then), identical hints collapsed
into one with mult=N. braker.pl writes the file with newlines where the tab
separators belong ("$locus\\n.\\nCDSpart\\n..."), so filterGenemark.pl reads
no coordinates from it and the option has no effect there; this file is tab
separated.

Prints the number of hints written (0: no file written, do not pass
--singleCDSfile).

Usage:
    single_cds_hints.py hintsfile.gff singlecds.hints
"""

import re
import sys
from collections import Counter, defaultdict

GRP_RE = re.compile(r"grp=([^;\s]+)")


def single_cds_hints(hints_path):
    """Return [(seq, source, start, end, strand, mult)] or [] when the hints
    contain start/stop hints."""
    groups = defaultdict(list)
    with open(hints_path) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            if cols[2] in ("start", "stop"):
                return []
            if cols[2] != "CDSpart":
                continue
            m = GRP_RE.search(cols[8])
            if m:
                groups[(cols[1], m.group(1))].append(cols)
    mult = Counter()
    source = {}
    for members in groups.values():
        if len(members) != 1:
            continue
        c = members[0]
        key = (c[0], c[6], int(c[3]), int(c[4]))
        mult[key] += 1
        source.setdefault(key, c[1])
    return [(s, source[(s, st, a, b)], a, b, st, n)
            for (s, st, a, b), n in sorted(mult.items())]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    hints = single_cds_hints(sys.argv[1])
    if hints:
        with open(sys.argv[2], "w") as fh:
            for seq, src, a, b, strand, n in hints:
                fh.write(f"{seq}\t{src}\tCDSpart\t{a}\t{b}\t.\t{strand}\t0\t"
                         f"src=P;mult={n};\n")
    print(len(hints))


if __name__ == "__main__":
    main()

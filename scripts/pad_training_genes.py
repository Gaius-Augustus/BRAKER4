#!/usr/bin/env python3
"""
Top up the GeneMark training set for AUGUSTUS (genemark.f.good.gtf) to at
least N genes, best supported genes first.

Replaces ensure_n_training_genes.py (BRAKER, Tomas Bruna) in the ET/EP
branch of filter_genemark. That script has the same aim but two problems
with the current GeneMark and filterGenemark.pl:

1. It ranks the candidate genes by an `anchored "X_Y"` attribute on the CDS
   rows. Current GeneMark-EP writes the hint support as `evidence "X_Y"`,
   GeneMark-ET writes neither, so every candidate scored 0 and genes were
   added in file order: all multi-exon genes of genemark.f.bad.gtf first,
   because filterGenemark.pl writes them before the single-exon genes.
2. Its only candidates are the genes in genemark.f.bad.gtf. When
   filterGenemark.pl finds at least as many start/stop-anchored single-exon
   genes as it wants in the training set (add_single_cds, $stillLacking <= 0),
   the other complete single-exon genes go to neither file. On intron-poor
   genomes that removed nearly all single-exon genes from the candidates.

On the Wickerhamiella versatilis test (EP, 6302 GeneMark genes) the padded
set held 2671 unsupported multi-exon genes, 1 % of them with the published
CDS structure, while 3255 unsupported single-exon genes (76 % with the
published structure) were never candidates.

Here the candidates are the genes of genemark.f.bad.gtf plus every gene of
the GeneMark GTF that is in neither file (their CDS rows as in that GTF;
scripts/restore_genemark_codons.py adds their codon rows afterwards). They
are ranked by

  1. hint support: per CDS, 0, 1 or 2 supported ends, averaged over the
     gene's CDS, highest first. An end next to an intron is supported when
     an intron hint has exactly that intron; the first and last end of the
     gene when a start or stop hint is at the gene's start or end codon
     (the hints given to filterGenemark.pl, start/stop hints named start
     and stop). This is what GeneMark's X_Y flags mean, computed the same
     way in ET and EP mode;
  2. at equal support, single-exon before multi-exon genes: an unsupported
     single-exon gene adds no intron to the training set, an unsupported
     multi-exon gene adds introns that no hint confirms;
  3. at equal support and exon class, a random order (seeded, reproducible).

The first N - |good| candidates move to the good file; the others stay in
or are added to the bad file. Both files are rewritten in place.

Usage:
    pad_training_genes.py --genemark genemark.sorted.gtf --hints hints.gff \\
        --goodGenes genemark.f.good.gtf --badGenes genemark.f.bad.gtf \\
        --N 4000 [--seed 1]
"""

import argparse
import os
import random
import re
import sys
from collections import OrderedDict

GENE_RE = re.compile(r'gene_id "([^"]+)"')


class Hints:
    """Intron hints and start/stop hint positions, as filterGenemark.pl
    reads them."""

    def __init__(self, path):
        self.introns = set()
        self.start = set()
        self.stop = set()
        with open(path) as fh:
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) < 9:
                    continue
                seq, a, b, strand = c[0], int(c[3]), int(c[4]), c[6]
                if c[2] == "intron":
                    self.introns.add((seq, strand, a, b))
                elif c[2] in ("start", "stop"):
                    # position of the gene end the codon lies at
                    pos = a if (c[2] == "start") == (strand == "+") else b
                    (self.start if c[2] == "start" else self.stop).add((seq, strand, pos))


class Gene:
    def __init__(self, gid):
        self.gid = gid
        self.rows = []
        self.cds = []
        self.support = 0

    def add(self, line, cols):
        self.rows.append(line if line.endswith("\n") else line + "\n")
        if cols[2] == "CDS":
            self.cds.append((cols[0], cols[6], int(cols[3]), int(cols[4])))

    @property
    def n_cds(self):
        return len(self.cds)

    def score(self, hints):
        """Number of CDS ends supported by hints."""
        cds = sorted(self.cds, key=lambda x: x[2])
        if not cds:
            self.support = 0
            return
        seq, strand = cds[0][0], cds[0][1]
        lo_hint = hints.start if strand == "+" else hints.stop
        hi_hint = hints.stop if strand == "+" else hints.start
        n = int((seq, strand, cds[0][2]) in lo_hint)
        n += int((seq, strand, cds[-1][3]) in hi_hint)
        for left, right in zip(cds, cds[1:]):
            if (seq, strand, left[3] + 1, right[2] - 1) in hints.introns:
                n += 2    # the intron supports both adjacent CDS ends
        self.support = n

    @property
    def ratio(self):
        return self.support / self.n_cds if self.n_cds else 0.0

    @property
    def single(self):
        return self.n_cds == 1


def load(path, features=None):
    genes = OrderedDict()
    if not os.path.exists(path):
        return genes
    with open(path) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            if features is not None and cols[2] not in features:
                continue
            m = GENE_RE.search(cols[8])
            if not m:
                continue
            gid = m.group(1)
            if gid not in genes:
                genes[gid] = Gene(gid)
            genes[gid].add(line, cols)
    return genes


def write(path, genes):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        for g in genes.values():
            fh.writelines(g.rows)
    os.replace(tmp, path)


def pad(good, bad, genemark, hints, n, seed):
    """Move the best candidates into good; return (candidates, moved)."""
    # genes filterGenemark.pl wrote to neither file: CDS rows only, as
    # filterGenemark.pl writes single-exon genes
    for gid, g in genemark.items():
        if gid not in good and gid not in bad and g.n_cds > 0:
            bad[gid] = g
    candidates = list(bad.values())
    for g in candidates:
        g.score(hints)
    need = n - len(good)
    if need <= 0:
        return candidates, []
    rng = random.Random(seed)
    tiebreak = {g.gid: rng.random() for g in candidates}
    ranked = sorted(candidates,
                    key=lambda g: (-g.ratio, not g.single, tiebreak[g.gid]))
    moved = ranked[:need]
    for g in moved:
        good[g.gid] = bad.pop(g.gid)
    return candidates, moved


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--genemark", required=True,
                    help="GeneMark GTF given to filterGenemark.pl")
    ap.add_argument("--hints", required=True,
                    help="hints given to filterGenemark.pl (intron, start, stop)")
    ap.add_argument("--goodGenes", required=True, help="edited in place")
    ap.add_argument("--badGenes", required=True, help="edited in place")
    ap.add_argument("--N", type=int, required=True,
                    help="minimum number of training genes")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    good = load(args.goodGenes)
    bad = load(args.badGenes)
    n_bad_file = len(bad)
    genemark = load(args.genemark, features=("CDS",))
    n_good = len(good)
    candidates, moved = pad(good, bad, genemark, Hints(args.hints), args.N, args.seed)

    log = sys.stderr
    print(f"[INFO] pad_training_genes: {n_good} training genes from "
          f"filterGenemark.pl, target {args.N}", file=log)
    print(f"[INFO] pad_training_genes: {len(candidates)} candidates "
          f"({n_bad_file} in the bad file, {len(candidates) - n_bad_file} "
          f"left out of both files by filterGenemark.pl)", file=log)
    if moved:
        n_single = sum(g.single for g in moved)
        n_supp = sum(g.support > 0 for g in moved)
        print(f"[INFO] pad_training_genes: added {len(moved)} genes "
              f"({n_single} single-exon, {len(moved) - n_single} multi-exon; "
              f"{n_supp} with hint support at a CDS end)", file=log)
        if len(moved) < args.N - n_good:
            print(f"[WARNING] pad_training_genes: only {len(moved)} candidates, "
                  f"training set has {len(good)} genes (target {args.N})",
                  file=log)
    write(args.goodGenes, good)
    write(args.badGenes, bad)


if __name__ == "__main__":
    main()

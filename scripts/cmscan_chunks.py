#!/usr/bin/env python3
"""
Split the Infernal cmscan search of a genome into chunks and merge the results.

cmscan searches every query sequence on its own: the hits, the clan overlap
marks of --oclan and the E-values of one sequence do not depend on the other
sequences in the file, and --rfam fixes the filter thresholds independently of
the database size. A chunk of whole sequences therefore gives the hits of
these sequences exactly as one cmscan run over the whole genome does. The
chunks run as separate jobs, so a large genome is searched on several nodes.

Two subcommands:

  plan   reads the sequence lengths of the genome and assigns every sequence
         to one of exactly --chunks chunks (longest sequence first, each to
         the chunk with the fewest bases so far). Sequences are never cut, so
         a chunk is at least as long as its longest sequence. With fewer
         sequences than chunks, the rest of the chunks stay empty.
         Output: TSV with sequence, length, chunk, in genome order.

  merge  joins the --tblout tables of all chunks into the table one cmscan
         run over the whole genome writes: the hits ordered by the genome
         order of their sequence (within a sequence in cmscan's order), the
         comment header and footer of one chunk table, the query file line
         set to the genome.

The chunk FASTA files are written by the cmscan rule itself
(rules/ncrna/run_infernal.smk), from the plan and the genome.

Usage:
    cmscan_chunks.py plan --genome genome.fa --chunks 13 --chunk-size 250000000 \
        -o chunks.tsv
    cmscan_chunks.py merge --plan chunks.tsv --genome genome.fa \
        -o infernal.tblout chunk_0.tblout chunk_1.tblout ...
"""

import argparse
import heapq
import sys


def read_lengths(genome):
    """[(name, length)] in genome order; the name is the header up to the
    first whitespace, as cmscan reads it."""
    lengths = []
    name = None
    length = 0
    with open(genome) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths.append((name, length))
                fields = line[1:].split()
                name = fields[0] if fields else ""
                length = 0
            else:
                length += len(line.strip())
    if name is not None:
        lengths.append((name, length))
    return lengths


def assign_chunks(lengths, n_chunks):
    """{name: chunk}: longest sequence first, each into the chunk with the
    fewest bases so far (ties: the lower chunk number)."""
    if n_chunks < 1:
        raise ValueError(f"number of chunks must be at least 1, got {n_chunks}")
    heap = [(0, chunk) for chunk in range(n_chunks)]
    order = sorted(range(len(lengths)), key=lambda i: (-lengths[i][1], i))
    assignment = {}
    for i in order:
        total, chunk = heapq.heappop(heap)
        assignment[lengths[i][0]] = chunk
        heapq.heappush(heap, (total + lengths[i][1], chunk))
    return assignment


def cmd_plan(args):
    lengths = read_lengths(args.genome)
    names = [name for name, _ in lengths]
    if len(set(names)) != len(names):
        raise SystemExit("[ERROR] the genome has duplicate sequence names; "
                         "cmscan tables could not be merged by sequence")
    assignment = assign_chunks(lengths, args.chunks)
    sizes = [0] * args.chunks
    counts = [0] * args.chunks
    with open(args.output, "w") as out:
        out.write("#sequence\tlength\tchunk\n")
        for name, length in lengths:
            chunk = assignment[name]
            sizes[chunk] += length
            counts[chunk] += 1
            out.write(f"{name}\t{length}\t{chunk}\n")

    total = sum(sizes)
    longest = max(lengths, key=lambda item: item[1]) if lengths else ("-", 0)
    log = sys.stderr
    print(f"[INFO] {len(lengths)} sequences, {total:,} bp in {args.chunks} chunk(s)", file=log)
    for chunk in range(args.chunks):
        print(f"[INFO]   chunk {chunk}: {counts[chunk]} sequences, {sizes[chunk]:,} bp", file=log)
    print(f"[INFO] longest sequence: {longest[0]} ({longest[1]:,} bp)", file=log)
    empty = [chunk for chunk in range(args.chunks) if counts[chunk] == 0]
    if empty:
        print(f"[INFO] {len(empty)} chunk(s) without sequences (fewer sequences than "
              "chunks); their cmscan jobs end at once", file=log)
    if args.chunk_size and longest[1] > 4 * args.chunk_size:
        print(f"[WARNING] {longest[0]} alone has {longest[1]:,} bp, more than four times "
              f"cmscan_chunk_size ({args.chunk_size:,}). Sequences are not cut, so its "
              "chunk may run longer than the other chunks; check max_runtime for "
              "repeat-rich genomes.", file=log)


def read_plan(path):
    """[(name, chunk)] in genome order."""
    plan = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            name, _length, chunk = line.rstrip("\n").split("\t")
            plan.append((name, int(chunk)))
    return plan


def read_table(path):
    """(comment lines before the hits, hit lines, comment lines after them)."""
    head, hits, tail = [], [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                (tail if hits or tail else head).append(line)
            elif line.strip():
                hits.append(line)
    return head, hits, tail


def cmd_merge(args):
    plan = read_plan(args.plan)
    order = {name: i for i, (name, _) in enumerate(plan)}
    hits_by_seq = {}
    head = tail = None
    for path in args.tables:
        t_head, t_hits, t_tail = read_table(path)
        # header and footer of the first table cmscan wrote (an empty chunk
        # writes a table with one comment line only)
        if head is None and t_tail:
            head, tail = t_head, t_tail
        for line in t_hits:
            fields = line.split(None, 4)
            if len(fields) < 4:
                raise SystemExit(f"[ERROR] {path}: not a cmscan --fmt 2 hit line: {line.rstrip()}")
            seq = fields[3]
            if seq not in order:
                raise SystemExit(f"[ERROR] {path}: hit on {seq}, which is not in {args.plan}")
            hits_by_seq.setdefault(seq, []).append(line)

    with open(args.output, "w") as out:
        out.writelines(head or [])
        for name, _ in plan:
            out.writelines(hits_by_seq.get(name, []))
        for line in tail or []:
            if line.startswith("# Query file:"):
                line = f"# Query file:      {args.genome}  (searched in {len(args.tables)} chunk(s))\n"
            out.write(line)

    n_hits = sum(len(lines) for lines in hits_by_seq.values())
    print(f"[INFO] merged {n_hits} hits of {len(args.tables)} chunk table(s)", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("plan", help="assign the genome sequences to chunks")
    p.add_argument("--genome", required=True)
    p.add_argument("--chunks", type=int, required=True)
    p.add_argument("--chunk-size", type=int, default=0,
                   help="target bp per chunk; only for the warning about long sequences")
    p.add_argument("-o", "--output", required=True)
    p.set_defaults(func=cmd_plan)

    m = sub.add_parser("merge", help="merge the cmscan tables of the chunks")
    m.add_argument("--plan", required=True)
    m.add_argument("--genome", required=True, help="written into the query file line")
    m.add_argument("-o", "--output", required=True)
    m.add_argument("tables", nargs="+")
    m.set_defaults(func=cmd_merge)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()

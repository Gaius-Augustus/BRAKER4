#!/usr/bin/env bash
# Index parameters for rustar-aligner --runMode genomeGenerate (rule
# rustar_index), following the STAR manual for small and fragmented genomes.
#
# Usage: rustar_index_params.sh GENOME.fa
#
# Prints one line with five fields, separated by spaces:
#   GENOME_LENGTH  N_SEQUENCES  SA_INDEX_NBASES  CHR_BIN_NBITS  EST_RAM_MB
#
#   SA_INDEX_NBASES  --genomeSAindexNbases = min(14, log2(length)/2 - 1),
#                    at least 1. 14 (the default) is too large for small
#                    genomes: the build fails or wastes RAM.
#   CHR_BIN_NBITS    --genomeChrBinNbits = min(18, log2(max(length /
#                    sequences, 100))), for assemblies with many scaffolds.
#   EST_RAM_MB       rough RAM estimate for index build and mapping:
#                    10 bytes per base (upstream: about 30 GB for a human
#                    genome) plus 1 GB. Not validated on large genomes.
#
# Needs only bash and awk (mawk in the rustar image).
set -euo pipefail

if [ $# -ne 1 ] || [ ! -r "$1" ]; then
    echo "usage: $(basename "$0") GENOME.fa" >&2
    exit 1
fi

awk '
    /^>/ { n++; next }
    { gsub(/[ \t\r]/, ""); l += length($0) }
    END {
        if (n == 0 || l == 0) { print "ERROR: no sequences in genome file" > "/dev/stderr"; exit 1 }
        sa = int(log(l) / log(2) / 2 - 1)
        if (sa > 14) sa = 14
        if (sa < 1) sa = 1
        x = l / n
        if (x < 100) x = 100
        cb = int(log(x) / log(2))
        if (cb > 18) cb = 18
        ram = int(l * 10 / 1048576) + 1024
        printf "%d %d %d %d %d\n", l, n, sa, cb, ram
    }
' "$1"

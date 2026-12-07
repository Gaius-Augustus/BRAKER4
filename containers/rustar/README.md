# rustar container

Image `gaiusaugustus/rustar:0.2.0-32fbbc1`, used by the rules `rustar_index` and `rustar_align` when `[PARAMS] rnaseq_aligner = rustar` (issue #115).

Contents:

- [rustar-aligner](https://github.com/scverse/rustar-aligner) 0.2.0, commit `32fbbc13f6355675dfe87bcced2df04c855ffdd4` (2026-10-29), built with Rust 1.99.0 and `cargo build --release --locked` for the baseline x86-64 target, so it runs on every x86-64 node. `rustar-aligner --version` reports the commit.
- samtools 1.21, built without libcurl and curses.
- `debian:bookworm-20261123-slim` with procps. bash, awk, grep (`-P`), flock, mktemp, df and gzip, which the rules use, come with the base image.
- The licence files that a binary distribution of rustar-aligner has to carry (MIT licence, ported code, linked crates) under `/usr/share/doc/rustar-aligner/`, generated the way the upstream Dockerfile does it.

Upstream publishes only moving `dev` tags (`ghcr.io/scverse/rustar-aligner`) and no versioned image or bioconda package, which is why BRAKER4 builds its own image.

## Build and push

```bash
containers/rustar/build_push.sh          # build and check
containers/rustar/build_push.sh --push   # build, check and push (docker login needed)
```

A tag is never reused. To update rustar, change `RUSTAR_COMMIT` in the `Dockerfile`, `TAG` in `build_push.sh`, and the default `rustar_image` in `Snakefile` (`_container_defaults`), `rules/common.smk` (`RUSTAR_CONTAINER`), `README.md` and `config.ini.example`.

## Use before the push

Build with Docker, convert to a SIF and point BRAKER4 to the file:

```bash
docker build -t gaiusaugustus/rustar:0.2.0-32fbbc1 containers/rustar
singularity build rustar.sif docker-daemon://gaiusaugustus/rustar:0.2.0-32fbbc1
```

```ini
[containers]
rustar_image = /absolute/path/rustar.sif
```

## Checks done on 2026-12-02

- The binary of this recipe and the upstream image of the same commit (`ghcr.io/scverse/rustar-aligner@sha256:adb68e90d3ad7868be37387d9c87851f1dbb192800abefcd74485f8b753bd86b`) give identical BAM records and `SJ.out.tab` on 200,000 read pairs of SRR33123034 against the *O. tauri* genome (two-pass).
- Speed on all 2.27 million read pairs of SRR33123034, 8 threads: rustar one-pass 3 min 8 s (3.3 GB peak RAM), two-pass 6 min 12 s (3.5 GB); HISAT2 with samtools sort 55 s (2.1 GB). Index: rustar 5.8 s, HISAT2 4.6 s.

## Comparison with HISAT2 in BRAKER4 (2026-12-03)

Scenario 11 (HISAT2) and scenario 22 (rustar) of `test_scenarios/`: *O. tauri*, SRR33123034, Viridiplantae proteins, ETP mode, on one node without SLURM (8 threads, 28 GB), both with `skip_optimize_augustus = 1` (scenario 11 sets 0 itself; it was run with the same commands and only this setting changed).

| | HISAT2 | rustar (two-pass) |
|---|---|---|
| RNA-Seq intron hints (`b2h`) | 2,524 | 3,269 (2,239 shared) |
| Genes / transcripts | 6,621 / 9,299 | 6,443 / 8,721 |
| Transcripts with identical CDS structure | 6,884 in both | |
| BUSCO chlorophyta, proteins | C:80.6% (D:4.7%) | C:80.6% (D:3.1%) |
| Gene-model introns supported by RNA-Seq | 79.0% | 80.9% |
| Alignment (time, peak RAM) | 42 s, 1.1 GB | 351 s, 3.4 GB |
| GeneMark-ETP | 8,665 s | 8,485 s |

Of the 1,030 intron hints that only rustar produced, 815 are longer than 5 kb and weakly supported (mean multiplicity 5.4, against 218 for the shared ones), although their splice sites are canonical (856 GT-AG, 152 GC-AG, 22 AT-AC). *O. tauri* introns are short (3 of 1,909 introns of the HISAT2 gene set are longer than 1 kb, 6 of 1,777 in the rustar gene set), so most of them are probably spurious; they hardly reach the gene models. In these runs rustar used its own intron window of 589,824 bp.

## Intron length limit

BRAKER4 sets `--alignIntronMax` and `--alignMatesGapMax` to `[PARAMS] max_intron_len` (default 500,000; README, max_intron_len). rustar searches every read in a window of that size. On 200,000 read pairs of two ciliates against their chromosome-level assemblies (one pass, 16 threads), rustar took 242 s (*Stentor coeruleus*) and 290 s (*Paramecium bursaria*) with its own window, and 10 to 11 s and 28 s with `--alignIntronMax 20000 --alignMatesGapMax 20000`; the junctions up to 100 bp, which include all real introns of both species, were the same, and rustar's own window only added junctions longer than 20 kb. For compact genomes, set `max_intron_len` to the longest intron expected. `--outFilterType BySJout`, `--outSJfilter*` and `--outFilterIntronMotifs` are not set.

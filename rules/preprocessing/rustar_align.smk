"""
rustar alignment of RNA-Seq reads to the genome (#115).

Used instead of hisat2_align.smk when [PARAMS] rnaseq_aligner = rustar.
rustar-aligner (https://github.com/scverse/rustar-aligner) is a Rust
reimplementation of STAR (Dobin et al., 2013). It builds an index of the
masked genome, then aligns the FASTQ reads (SRA downloads, local paired-end
or single-end libraries) in two-pass mode, writes a coordinate-sorted BAM
with the XS strand tag on spliced reads (--outSAMstrandField intronMotif,
needed by bam2hints and by StringTie in GeneMark-ETP), and SAMtools indexes
it.

With [PARAMS] min_intron_len below 21 (rustar's default --alignIntronMin),
--alignIntronMin is set to it, so that shorter gaps are aligned as introns
and not as deletions.

--alignIntronMax and --alignMatesGapMax are set to [PARAMS] max_intron_len
(default 500,000; rustar's own window is 589,824 bp). rustar searches every
read in a window of that size, so a short limit makes it much faster: on
200,000 read pairs of two chromosome-level ciliate genomes, 16 threads, one
pass, 10 to 11 s (Stentor coeruleus) and 28 s (Paramecium bursaria) with
20,000, against 242 s and 290 s with rustar's own window.

pyVARUS samples (run_varus.smk) are aligned by pyVARUS with the same
aligner.

Input:
    - Genome FASTA (masked)
    - FASTQ files (paired or single-end, plain or gzipped)

Output:
    - output/{sample}/rustar_aligned/{align_id}.sorted.bam and .csi

Container: RUSTAR_CONTAINER (BRAKER4's own image, containers/rustar/:
rustar-aligner at a pinned commit, samtools)
"""


rule rustar_index:
    """Build the rustar (STAR-format) genome index, once per sample.

    --genomeSAindexNbases and --genomeChrBinNbits are derived from the
    genome length and number of sequences (scripts/rustar_index_params.sh),
    as the STAR manual advises for small and fragmented genomes. Index
    build and mapping need about 10 bytes of RAM per base (much more than
    HISAT2); the estimate is logged and compared with the job's memory.
    """
    input:
        genome=lambda wildcards: get_masked_genome(wildcards.sample)
    output:
        sentinel="output/{sample}/rustar/.index_complete"
    log:
        "logs/{sample}/rustar/rustar_index.log"
    benchmark:
        "benchmarks/{sample}/rustar/rustar_index.txt"
    params:
        index_dir=lambda wildcards: f"output/{wildcards.sample}/rustar/index",
        params_script=f"{script_dir}/rustar_index_params.sh"
    threads: int(config['slurm_args']['cpus_per_task'])
    resources:
        mem_mb=int(config['slurm_args']['mem_of_node']),
        runtime=int(config['slurm_args']['max_runtime'])
    container:
        RUSTAR_CONTAINER
    shell:
        r"""
        set -euo pipefail
        # A partial index of an interrupted build must not be reused
        rm -rf {params.index_dir}
        mkdir -p {params.index_dir}

        if ! INDEX_PARAMS=$(bash {params.params_script} {input.genome} 2> {log}); then
            echo "ERROR: could not read the genome {input.genome}" >> {log}
            exit 1
        fi
        read GLEN NSEQ SA_NBASES CHR_NBITS EST_MB <<< "$INDEX_PARAMS"
        echo "Genome: $GLEN bp in $NSEQ sequences" >> {log}
        echo "--genomeSAindexNbases $SA_NBASES --genomeChrBinNbits $CHR_NBITS" >> {log}
        echo "Estimated RAM for index build and mapping: $EST_MB MB (10 bytes per base + 1 GB)" >> {log}
        if [ {resources.mem_mb} -gt 0 ] && [ "$EST_MB" -gt {resources.mem_mb} ]; then
            echo "WARNING: the estimate is above the memory of this job ({resources.mem_mb} MB," \
                 "[SLURM_ARGS] mem_of_node); the index build or the alignment may run" \
                 "out of memory. HISAT2 (rnaseq_aligner = hisat2) needs far less." >> {log}
        fi

        if ! rustar-aligner --runMode genomeGenerate \
                --runThreadN {threads} \
                --genomeDir {params.index_dir} \
                --genomeFastaFiles {input.genome} \
                --genomeSAindexNbases "$SA_NBASES" \
                --genomeChrBinNbits "$CHR_NBITS" \
                --outFileNamePrefix {params.index_dir}/genomeGenerate_ \
                >> {log} 2>&1; then
            echo "ERROR: rustar-aligner genomeGenerate failed. If the log ends without" \
                 "an error message, the job probably ran out of memory (estimate:" \
                 "$EST_MB MB, job: {resources.mem_mb} MB)." >> {log}
            exit 1
        fi

        for f in Genome SA SAindex chrName.txt genomeParameters.txt; do
            if [ ! -s {params.index_dir}/$f ]; then
                echo "ERROR: rustar index file $f missing in {params.index_dir}" >> {log}
                exit 1
            fi
        done

        echo "rustar index built successfully" >> {log}
        touch {output.sentinel}
        """


def _get_rustar_align_deps(wildcards):
    """Input files of rustar_align: the download marker of an SRA run, or
    the local FASTQ files of a paired-end or single-end library."""
    sample = wildcards.sample
    align_id = wildcards.align_id

    if align_id in get_sra_ids(sample):
        return f"output/{sample}/sra_fastq/{align_id}/.download_complete"
    elif align_id in get_fastq_single_ids(sample):
        return [get_fastq_single(sample, align_id)]
    elif align_id in get_fastq_ids(sample):
        return [get_fastq_r1(sample, align_id), get_fastq_r2(sample, align_id)]
    else:
        raise ValueError(f"Unknown alignment ID: {align_id} for sample {sample}")


def _rustar_local_reads(wildcards):
    """Local FASTQ files of the library, in --readFilesIn order (R1 R2, or
    the single-end file); empty for an SRA run."""
    if wildcards.align_id in get_sra_ids(wildcards.sample):
        return ""
    return " ".join(f'"{f}"' for f in _get_rustar_align_deps(wildcards))


def _rustar_sort_ram(wildcards, resources):
    """--limitBAMsortRAM in bytes: a quarter of the job's memory, at least
    1 GB; 4 GB when the job requests no memory (skip_mem_request)."""
    mem_mb = int(resources.mem_mb)
    if mem_mb <= 0:
        return 4 * 1024 ** 3
    return max(1024 ** 3, mem_mb * 1024 ** 2 // 4)


rule rustar_align:
    """Align one library (SRA run, local paired-end or single-end FASTQ)
    with rustar in two-pass mode and produce a sorted, indexed BAM.

    Two-pass (--twopassMode Basic): the junctions found in a first pass are
    inserted into the index for a second pass, per library.

    Scratch: rustar has no option for its temporary files; it writes the
    BAM sort bins, the two-pass index (_STARgenome, _STARpass1) and the BAM
    next to --outFileNamePrefix. The prefix points into a private
    directory below a scratch directory on the node-local disk
    (scripts/tmp_dir.sh, [paths] tmp_dir); BAM and .csi are then copied to
    their output paths. NEED 2 x the FASTQ files + 5 GB; with less free the
    job works in output/<sample>/rustar_aligned/, and the private
    directory is removed on exit in both cases.
    """
    input:
        index="output/{sample}/rustar/.index_complete",
        deps=_get_rustar_align_deps
    output:
        bam="output/{sample}/rustar_aligned/{align_id}.sorted.bam",
        csi="output/{sample}/rustar_aligned/{align_id}.sorted.bam.csi"
    log:
        "logs/{sample}/rustar/{align_id}.log"
    benchmark:
        "benchmarks/{sample}/rustar/{align_id}.txt"
    params:
        source=lambda wildcards: "sra" if wildcards.align_id in get_sra_ids(wildcards.sample) else "fastq",
        sra_dir=lambda wildcards: f"output/{wildcards.sample}/sra_fastq",
        reads=_rustar_local_reads,
        index_dir=lambda wildcards: f"output/{wildcards.sample}/rustar/index",
        sort_ram=_rustar_sort_ram,
        # [PARAMS] min_intron_len below rustar's default of 21
        intron_min=lambda wildcards: (f"--alignIntronMin {config['min_intron_len']}"
                                      if config.get("min_intron_len") and config["min_intron_len"] < 21
                                      else ""),
        # [PARAMS] max_intron_len: longest intron and longest gap between mates
        intron_max=config["max_intron_len"],
        tmp_root=TMP_ROOT
    threads: int(config['slurm_args']['cpus_per_task'])
    resources:
        mem_mb=int(config['slurm_args']['mem_of_node']),
        runtime=int(config['slurm_args']['max_runtime'])
    container:
        RUSTAR_CONTAINER
    shell:
        r"""
        set -euo pipefail

        echo "Aligning {wildcards.align_id} with rustar (source: {params.source})..." > {log}

        source {script_dir}/tmp_dir.sh
        BAM_ABS=$PWD/{output.bam}
        CSI_ABS=$PWD/{output.csi}
        scratch_dir outDir "rustar_{wildcards.sample}_{wildcards.align_id}" "{params.tmp_root}" \
            "$(need_gb 2 {params.reads} {params.sra_dir}/{wildcards.align_id}_1.fastq {params.sra_dir}/{wildcards.align_id}_2.fastq {params.sra_dir}/{wildcards.align_id}.fastq)" \
            "$(dirname "$BAM_ABS")" 2>> {log}
        # rustar's files in a private dir: in the fallback (no scratch) all
        # jobs share outDir, and rustar's fixed file names would collide
        RUSTAR_TMP=$(mktemp -d "$outDir/.rustar_XXXXXX")
        trap 'rm -rf -- "$SCRATCH" "$RUSTAR_TMP"' EXIT
        SORTED_BAM="$outDir/{wildcards.align_id}.sorted.bam"

        if [ "{params.source}" = "sra" ]; then
            if [ -f "{params.sra_dir}/{wildcards.align_id}_1.fastq" ] && \
               [ -f "{params.sra_dir}/{wildcards.align_id}_2.fastq" ]; then
                echo "Paired-end SRA alignment" >> {log}
                READS=("{params.sra_dir}/{wildcards.align_id}_1.fastq" "{params.sra_dir}/{wildcards.align_id}_2.fastq")
            elif [ -f "{params.sra_dir}/{wildcards.align_id}.fastq" ]; then
                echo "Single-end SRA alignment" >> {log}
                READS=("{params.sra_dir}/{wildcards.align_id}.fastq")
            else
                echo "ERROR: No FASTQ files found for SRA ID {wildcards.align_id}" >> {log}
                ls -la {params.sra_dir}/ >> {log} 2>&1 || true
                exit 1
            fi
        else
            READS=({params.reads})
            if [ ${{#READS[@]}} -eq 2 ]; then
                echo "Paired-end FASTQ alignment: ${{READS[*]}}" >> {log}
            else
                echo "Single-end FASTQ alignment: ${{READS[*]}}" >> {log}
            fi
        fi

        # Gzipped FASTQ is recognised from the file content.
        rustar-aligner \
            --runThreadN {threads} \
            --genomeDir {params.index_dir} \
            --readFilesIn "${{READS[@]}}" \
            --twopassMode Basic \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMstrandField intronMotif {params.intron_min} \
            --alignIntronMax {params.intron_max} --alignMatesGapMax {params.intron_max} \
            --outBAMcompression 6 \
            --limitBAMsortRAM {params.sort_ram} \
            --outFileNamePrefix "$RUSTAR_TMP/" \
            >> {log} 2>&1
        if [ -s "$RUSTAR_TMP/Log.final.out" ]; then
            cat "$RUSTAR_TMP/Log.final.out" >> {log}
        fi
        if [ ! -s "$RUSTAR_TMP/Aligned.sortedByCoord.out.bam" ]; then
            echo "ERROR: rustar-aligner wrote no BAM file" >> {log}
            exit 1
        fi
        mv "$RUSTAR_TMP/Aligned.sortedByCoord.out.bam" "$SORTED_BAM"
        if ! samtools quickcheck "$SORTED_BAM" 2>> {log}; then
            echo "ERROR: samtools quickcheck rejects the BAM written by rustar-aligner" >> {log}
            exit 1
        fi

        samtools index -c -@ {threads} "$SORTED_BAM" 2>> {log}

        # rustar writes no unmapped reads into the BAM (HISAT2 does)
        N_READS=$(samtools view -c "$SORTED_BAM")
        if [ -n "$SCRATCH" ]; then
            cp "$SORTED_BAM" "$BAM_ABS.tmp"
            mv "$BAM_ABS.tmp" "$BAM_ABS"
            cp "$SORTED_BAM.csi" "$CSI_ABS.tmp"
            mv "$CSI_ABS.tmp" "$CSI_ABS"
        fi
        if [ ! -s "$BAM_ABS" ] || [ ! -s "$CSI_ABS" ]; then
            echo "ERROR: {output.bam} or its .csi missing after the copy back" >> {log}
            exit 1
        fi
        echo "Alignment complete: $N_READS alignment records in the BAM" >> {log}

        # Record software versions: "0.2.0 (32fbbc1)"
        VERSIONS_FILE=output/{wildcards.sample}/software_versions.tsv
        RUSTAR_VER=$(rustar-aligner --version 2>&1 | awk 'NR == 1 {{v = $2}} NR == 2 {{c = $1}} END {{if (v == "") v = "unknown"; print (c != "" ? v " (" c ")" : v)}}')
        SAM_VER=$(samtools --version 2>&1 | head -1 | awk '{{print $2}}' || echo "unknown")
        ( flock 9
          printf "rustar-aligner\t%s\n" "$RUSTAR_VER" >> "$VERSIONS_FILE"
          printf "SAMtools\t%s\n" "$SAM_VER" >> "$VERSIONS_FILE"
        ) 9>"$VERSIONS_FILE.lock"

        # Remove SRA FASTQ files after alignment (no longer needed downstream)
        if [ "{params.source}" = "sra" ]; then
            rm -f {params.sra_dir}/{wildcards.align_id}_1.fastq \
                  {params.sra_dir}/{wildcards.align_id}_2.fastq \
                  {params.sra_dir}/{wildcards.align_id}.fastq 2>/dev/null || true
            echo "Removed SRA FASTQ files for {wildcards.align_id}" >> {log}
        fi

        # Report
        REPORT_DIR=output/{wildcards.sample}
        source {script_dir}/report_citations.sh
        cite rustar "$REPORT_DIR"
        cite star "$REPORT_DIR"
        cite samtools "$REPORT_DIR"
        """

"""
Normalize CDS boundaries and validate gene structures.

Fixes BRAKER issues:
- #833: Stop codon included in CDS (GeneMark convention vs AUGUSTUS convention)
- #904: Internal stop codons in protein-coding genes
- #283: Reports non-ATG start codons (warning only, does not discard)
- #97: Gene IDs used on several loci (sequence, strand, or non-overlapping
  transcripts) are split into one gene per locus (<gene_id>_2, ...)
- #71: Transcripts whose CDS chain (coordinates and frames) repeats an earlier
  transcript are removed; TSEBRA misses these when the transcript spans
  differ, e.g. an AUGUSTUS partial gene with a leading intron feature
- #751: start and stop codons are read across introns; a split stop codon is
  trimmed from the CDS and written as one stop_codon line per part (a split
  start codon likewise gets one start_codon line per part)
- Transcripts whose protein is shorter than [PARAMS] min_protein_length amino
  acids (default 10; 0 keeps all) are removed, a gene left without
  transcripts too: degenerate models, mostly GeneMark.hmm3 (e.g. a 1 bp CDS,
  or a start codon exon and a 6 bp exon)

This rule runs after filter_internal_stop_codons and produces the final braker.gtf.
Genes with broken structures after stop codon trimming are discarded entirely.
check_gtf_loci.py then fails the rule if any gene or transcript is not on a
single sequence and strand, or its gene/transcript line span does not match
its children (#62).

Container: BRAKER3_CONTAINER (teambraker/braker3, tag pinned in the Snakefile; has BioPython)
"""


rule normalize_cds:
    """Normalize CDS boundaries: trim stop codons, validate structures, report start codons."""
    input:
        gtf="output/{sample}/braker.filtered.gtf",
        genome=lambda w: os.path.join(get_braker_dir(w), "genome.fa")
    output:
        gtf="output/{sample}/braker.gtf",
        log_file="output/{sample}/normalize_cds.log"
    log:
        "logs/{sample}/normalize_cds/normalize.log"
    benchmark:
        "benchmarks/{sample}/normalize_cds/normalize.txt"
    params:
        script=os.path.join(script_dir, "normalize_gtf.py"),
        check=os.path.join(script_dir, "check_gtf_loci.py"),
        translation_table=config.get("translation_table", 1),
        min_protein_length=config.get("min_protein_length", 10)
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    container:
        BRAKER3_CONTAINER
    shell:
        r"""
        set -euo pipefail
        export PATH=/opt/conda/bin:$PATH
        export PYTHONNOUSERSITE=1
        python3 {params.script} \
            -g {input.genome} \
            -f {input.gtf} \
            -o {output.gtf} \
            -l {output.log_file} \
            -t {params.translation_table} \
            -m {params.min_protein_length} \
            2> {log}

        # Every gene and transcript on one sequence and strand, spans consistent (#62)
        python3 {params.check} {output.gtf} 2>> {log}

        # Report
        REPORT_DIR=output/{wildcards.sample}
        N_GENES_OUT=$(awk '$3=="gene"{{n++}}END{{print n+0}}' {output.gtf})
        """

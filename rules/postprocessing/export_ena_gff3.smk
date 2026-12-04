"""
GFF3 for submission to ENA as decoupled annotation (Webin-CLI, -context
annotation, ANALYSIS_TYPE DECOUPLED_ANNOTATION;
https://ena-docs.readthedocs.io/en/latest/submit/gff3.html).

Runs only for samples with ena_locus_tag_prefix in samples.csv. Optional
columns: ena_taxid (NCBI taxonomy ID, written as ##species) and
ena_seqid_map (TSV: BRAKER sequence name, ENA sequence name or accession;
needed when the genome was submitted under other names, or when a name
contains a '.' that is not a version suffix), ena_assembly_report (NCBI
assembly report of the submitted assembly, GCA_*_assembly_report.txt:
sequences are written under their GenBank accessions and their lengths are
checked against the genome).

Input is braker_with_ncRNA.gff3 when run_ncrna = 1, else braker.gff3.
scripts/gff3_to_ena.py keeps only INSDC qualifiers, adds locus_tag,
product, transl_table and inference, marks partial models from start/stop
codons in the genome, and leaves out what ENA rejects (see the report),
among them complete CDS below 25 aa whose transcript has no hint support in
gene_support.tsv.

Runs on the host Python (standard library only), no container.
"""


def _ena_gff3_input(wildcards):
    if config.get('run_ncrna', False):
        return f"output/{wildcards.sample}/braker_with_ncRNA.gff3"
    return f"output/{wildcards.sample}/braker.gff3"


def _ena_inputs(wildcards):
    inputs = {
        "gff3": _ena_gff3_input(wildcards),
        "genome": get_genome(wildcards.sample),
        "gene_support": f"output/{wildcards.sample}/gene_support.tsv",
    }
    seqid_map = get_ena_settings(wildcards.sample)["seqid_map"]
    if seqid_map:
        inputs["seqid_map"] = seqid_map
    assembly_report = get_ena_settings(wildcards.sample)["assembly_report"]
    if assembly_report:
        inputs["assembly_report"] = assembly_report
    return inputs


rule export_ena_gff3:
    """Write braker.ena.gff3 for ENA decoupled annotation (host Python)."""
    input:
        unpack(_ena_inputs)
    output:
        gff3="output/{sample}/braker.ena.gff3",
        ids="output/{sample}/braker.ena.ids.tsv",
        report="output/{sample}/braker.ena.report.txt"
    log:
        "logs/{sample}/ena/export_ena_gff3.log"
    benchmark:
        "benchmarks/{sample}/ena/export_ena_gff3.txt"
    params:
        prefix=lambda w: get_ena_settings(w.sample)["locus_tag_prefix"],
        taxid=lambda w: (f"--taxid {get_ena_settings(w.sample)['taxid']}"
                         if get_ena_settings(w.sample)["taxid"] else ""),
        seqid_map=lambda w, input: (f"--seqid-map {input.seqid_map}"
                                    if "seqid_map" in input.keys() else ""),
        assembly_report=lambda w, input: (f"--assembly-report {input.assembly_report}"
                                          if "assembly_report" in input.keys() else ""),
        table=config['translation_table'],
        tag_numbers=(f"--locus-tag-start {config['ena_locus_tag_start']} "
                     f"--locus-tag-step {config['ena_locus_tag_step']} "
                     f"--locus-tag-digits {config['ena_locus_tag_digits']}"),
        versions="output/{sample}/software_versions.tsv"
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    shell:
        r"""
        set -euo pipefail
        python3 {script_dir}/gff3_to_ena.py \
            --gff3 {input.gff3} \
            --genome {input.genome} \
            --locus-tag-prefix {params.prefix} {params.tag_numbers} \
            {params.taxid} {params.seqid_map} {params.assembly_report} \
            --translation-table {params.table} \
            --gene-support {input.gene_support} \
            --software-versions {params.versions} \
            -o {output.gff3} \
            --id-map {output.ids} \
            --report {output.report} \
            > {log} 2>&1
        echo "[INFO] ENA GFF3: $(grep -c -P '\tgene\t' {output.gff3} || true) genes" >> {log}
        """

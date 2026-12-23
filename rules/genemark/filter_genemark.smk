"""
Filter GeneMark predictions to extract high-quality genes for AUGUSTUS training.

Filters GeneMark predictions based on:
- Number of exons (multi-exon genes preferred)
- Intron support from RNA-Seq hints
- CDS length thresholds
- Gene completeness

Input:
    - genemark.gtf - Raw GeneMark predictions
    - hints for filtering: bam2hints.gff (ET), genemark_hints_ep.gff (EP)
    - hintsfile.gff (ET only) - scanned for single-exon CDSpart hint groups

Output:
    - genemark.f.good.gtf - Training genes for AUGUSTUS
    - genemark.f.bad.gtf - Filtered out genes
    - genemark.f.anchored.gtf - GeneMark genes merged into braker.gtf (ET/EP)
    - genemark.average_gene_length.out - Statistics

genemark.f.good.gtf is a training set, not a set of reliable genes: when too
few genes are supported by the hints, filterGenemark.pl adds unsupported
single-exon genes and scripts/pad_training_genes.py adds further GeneMark
genes until it holds 4000 genes, those with most hint support first and, at
equal support, single-exon genes before multi-exon genes (an unsupported
multi-exon gene brings introns no hint confirms). This replaces braker.pl's
ensure_n_training_genes.py, which ranks by an attribute current GeneMark no
longer writes and never sees the single-exon genes that filterGenemark.pl
leaves out of both files; on intron-poor genomes it filled the training set
with unsupported multi-exon genes.

In ET mode, single-exon CDSpart hint groups of hintsfile.gff (compleasm
single-exon BUSCO alignments) go to filterGenemark.pl --singleCDSfile
(scripts/single_cds_hints.py), as in braker.pl, whose own file for this
option is unreadable to filterGenemark.pl.

genemark.f.anchored.gtf
is what braker.pl merges with AUGUSTUS in ET and EP mode
(scripts/braker.pl, sub merge_transcript_sets): filterGenemark.pl's
f.multi_anchored.gtf (complete multi-exon genes whose introns are all
supported by intron hints) plus f.single_anchored.gtf (single-exon genes
whose start and stop codon are both supported by start/stop hints; the
GeneMark-format start_codon/stop_codon hints of EP mode are renamed to the
start/stop names that filterGenemark.pl reads). In ET mode it also holds
the single-exon genes that filterGenemark.pl chose for the training set
(scripts/add_single_exon_to_merge_set.py, before the padding): RNA-Seq gives
no start/stop hints, so no single-exon gene is anchored there; BRAKER4 up to
1.0.0 merged these genes and on A. thaliana ET they add 1.6 points of locus
sensitivity. braker.pl does not merge them. Genes added by the padding never
reach the merge set. In ES
mode genemark.f.anchored.gtf is empty; run_tsebra merges the full
genemark.f.good.gtf there, as braker.pl does.

In every mode except ES (which skips filtering), filterGenemark.pl writes only the CDS line of
single-exon genes; the start_codon/stop_codon rows of these genes are
restored from the sorted GeneMark GTF by scripts/restore_genemark_codons.py
after filterGenemark.pl and pad_training_genes.py have run.

Container: BRAKER3_CONTAINER (teambraker/braker3, tag pinned in the Snakefile; contains filterGenemark.pl)
"""

rule filter_genemark:
    input:
        gtf=get_genemark_output,
        hints=get_genemark_hints_for_filter,
        cds_hints_source=get_single_cds_hints_source,
        mode_decisions=mode_decision_files
    output:
        good_gtf="output/{sample}/genemark/genemark.f.good.gtf",
        bad_gtf="output/{sample}/genemark/genemark.f.bad.gtf",
        anchored_gtf="output/{sample}/genemark/genemark.f.anchored.gtf",
        stats="output/{sample}/genemark/genemark.average_gene_length.out"
    log:
        "logs/{sample}/filter_genemark/filter_genemark.log"
    benchmark:
        "benchmarks/{sample}/filter_genemark/filter_genemark.txt"
    threads: 1
    resources:
        mem_mb=mem_single_thread,
        runtime=int(config['slurm_args']['max_runtime'])
    params:
        mode=lambda wildcards: effective_mode_on_disk(wildcards.sample)
    container:
        BRAKER3_CONTAINER
    shell:
        r"""
        n_total=$(awk -F'\t' '$3=="gene"' {input.gtf} | wc -l)

        # Sort the GeneMark output by coordinates and renumber gene/transcript
        # IDs in ascending order. This makes filterGenemark.pl's tiebreaks
        # deterministic across runs. Mirrors braker.pl's sortGeneMark() call
        # before its filterGenemark.pl invocation.
        GENEMARK_DIR=$(dirname {output.good_gtf})
        mkdir -p "$GENEMARK_DIR"
        SORTED_GTF="$GENEMARK_DIR/genemark.sorted.gtf"
        sortGeneMark.py {input.gtf} > "$SORTED_GTF" 2>> {log}

        # In ES mode there is no evidence to filter by — use the sorted set
        # directly as the "good" output. (BRAKER4 does not currently apply the
        # CDS-length > 800 nt filter that braker.pl does in ES mode; see audit.)
        if [ "{params.mode}" = "es" ]; then
            echo "[INFO] ES mode: skipping evidence-based filtering, using all $n_total GeneMark genes" | tee -a {log}
            cp "$SORTED_GTF" {output.good_gtf}
            # No bad genes and no evidence-anchored genes in ES mode
            : > {output.bad_gtf}
            : > {output.anchored_gtf}
        else
            # filterGenemark.pl strips ".gtf" from --output= to get a prefix and
            # then writes FIVE files:
            #   <prefix>.gtf                       (the converted full set)
            #   <prefix>.f.good.gtf                (training genes, see docstring)
            #   <prefix>.f.bad.gtf                 (genes that fail)
            #   <prefix>.f.multi_anchored.gtf      (multi-exon genes, all introns supported)
            #   <prefix>.f.single_anchored.gtf     (single-exon genes, start and stop supported)
            # We need <prefix>.f.good.gtf as our declared good_gtf output, so we
            # call filterGenemark.pl with a TEMPORARY stem and then mv the right
            # files into place. Passing --output={output.good_gtf} directly is
            # WRONG: it overwrites good_gtf with the converted full set, not the
            # filtered subset.
            TEMP_STEM="$GENEMARK_DIR/_filtergenemark"
            export PATH=/opt/conda/bin:$PATH

            # filterGenemark.pl APPENDS to the two anchored files (open ">>"),
            # so files left over from an earlier attempt must go first.
            rm -f "$TEMP_STEM.f.multi_anchored.gtf" "$TEMP_STEM.f.single_anchored.gtf"

            # filterGenemark.pl only reads intron, start and stop features
            # (AUGUSTUS hint names, as in the hintsfile braker.pl gives it).
            # The EP hints are in GeneMark format (start_codon/stop_codon), so
            # without renaming, no single-exon gene is ever start/stop
            # anchored and single-exon training genes are picked at random.
            FILTER_HINTS="$TEMP_STEM.hints.gff"
            awk -F'\t' 'BEGIN{{OFS="\t"}}
                $3=="start_codon"{{$3="start"}}
                $3=="stop_codon"{{$3="stop"}}
                {{print}}' {input.hints} > "$FILTER_HINTS"

            # ET mode: single-exon CDSpart hint groups of hintsfile.gff
            # (compleasm single-exon BUSCO alignments) for --singleCDSfile,
            # as braker.pl does when the hints have no start/stop hints.
            # filterGenemark.pl then picks the single-exon training genes
            # that contain such a hint before it picks random ones.
            SINGLE_CDS_ARG=""
            SINGLE_CDS="$TEMP_STEM.singlecds.hints"
            rm -f "$SINGLE_CDS"
            if [ -n "{input.cds_hints_source}" ]; then
                N_SINGLE_CDS=$(python3 {script_dir}/single_cds_hints.py \
                    {input.cds_hints_source} "$SINGLE_CDS")
                echo "[INFO] Single-exon CDSpart hints for filterGenemark.pl: $N_SINGLE_CDS" | tee -a {log}
                if [ "$N_SINGLE_CDS" -gt 0 ]; then
                    SINGLE_CDS_ARG="--singleCDSfile=$SINGLE_CDS"
                fi
            fi

            # --randomSeed=1 makes the random tiebreaks deterministic across
            # runs (matches braker.pl).
            filterGenemark.pl \
                --genemark="$SORTED_GTF" \
                --hints="$FILTER_HINTS" \
                --output="$TEMP_STEM.gtf" \
                --randomSeed=1 \
                $SINGLE_CDS_ARG \
                2>&1 | tee -a {log}

            # Move the actually-filtered subsets into place
            mv "$TEMP_STEM.f.good.gtf" {output.good_gtf}
            mv "$TEMP_STEM.f.bad.gtf"  {output.bad_gtf}

            # Evidence-anchored genes, for the TSEBRA merge in ET/EP mode
            # (braker.pl forces exactly these two files plus AUGUSTUS). They are
            # taken before pad_training_genes.py pads the good set.
            cat "$TEMP_STEM.f.multi_anchored.gtf" "$TEMP_STEM.f.single_anchored.gtf" \
                > {output.anchored_gtf} 2>/dev/null || true
            touch {output.anchored_gtf}
            # grep finds nothing in an empty file; '|| true' keeps pipefail quiet
            N_MULTI=$( {{ grep -ohE 'gene_id "[^"]+"' "$TEMP_STEM.f.multi_anchored.gtf" 2>/dev/null || true; }} | sort -u | wc -l)
            N_SINGLE=$( {{ grep -ohE 'gene_id "[^"]+"' "$TEMP_STEM.f.single_anchored.gtf" 2>/dev/null || true; }} | sort -u | wc -l)
            echo "[INFO] Evidence-anchored GeneMark genes: $N_MULTI multi-exon, $N_SINGLE single-exon" | tee -a {log}

            # ET: RNA-Seq gives no start/stop hints, so no single-exon gene is
            # anchored. Merge the single-exon genes filterGenemark.pl chose
            # for training instead (BRAKER4 <= 1.0.0 did; on A. thaliana ET
            # locus Sn 70.8 instead of 69.2 %), before the padding below
            # adds genes that must never reach braker.gtf.
            if [ "{params.mode}" = "et" ]; then
                N_ET_SINGLE=$(python3 {script_dir}/add_single_exon_to_merge_set.py \
                    {output.good_gtf} {output.anchored_gtf})
                echo "[INFO] ET: $N_ET_SINGLE single-exon training genes of filterGenemark.pl added to the merge set" | tee -a {log}
            fi

            # Clean up the side outputs we don't consume
            rm -f "$TEMP_STEM.gtf" "$TEMP_STEM.f.multi_anchored.gtf" "$TEMP_STEM.f.single_anchored.gtf" "$SINGLE_CDS"

            # Top up the training set to 4000 genes, best supported genes
            # first (CDS ends supported by the filter hints) and, at equal
            # support, single-exon genes first. braker.pl calls
            # ensure_n_training_genes.py here, which with current GeneMark
            # output ranks nothing and never sees the single-exon genes
            # filterGenemark.pl leaves out of both files; see
            # scripts/pad_training_genes.py. Both files are edited IN PLACE.
            python3 {script_dir}/pad_training_genes.py \
                --genemark "$SORTED_GTF" \
                --hints "$FILTER_HINTS" \
                --goodGenes {output.good_gtf} \
                --badGenes  {output.bad_gtf} \
                --N 4000 \
                --seed 1 \
                2>&1 | tee -a {log}
            rm -f "$FILTER_HINTS"

            # filterGenemark.pl writes only the CDS line of single-exon genes;
            # put their start_codon/stop_codon rows back from the sorted
            # GeneMark GTF. TSEBRA keeps genemark.f.anchored.gtf unchanged, so
            # without this they reach braker.gtf with no start codon and a stop
            # codon that stringtie2utr labels as 3' UTR.
            python3 {script_dir}/restore_genemark_codons.py \
                --source "$SORTED_GTF" \
                {output.good_gtf} {output.bad_gtf} {output.anchored_gtf} \
                2>> {log} \
                || {{ echo "ERROR: restore_genemark_codons.py failed, see {log}" >&2; exit 1; }}
        fi

        # Clean up the temporary sorted file
        rm -f "$SORTED_GTF"

        # Calculate statistics from the (now correctly filtered) outputs.
        # filterGenemark.pl writes CDS/start_codon/stop_codon rows only (no
        # "gene" feature rows) for ET/EP mode; count unique gene_ids instead.
        n_good=$(grep -oE 'gene_id "[^"]+"' {output.good_gtf} | sort -u | wc -l)
        n_bad=$((n_total - n_good))

        echo "Total GeneMark genes: $n_total" >> {log}
        echo "Good genes for training: $n_good" >> {log}
        echo "Filtered out: $n_bad" >> {log}

        # Average gene length: computed from "gene" feature rows (present in ES
        # mode). ET/EP mode has CDS-only output, so length defaults to 0 (the
        # downstream pipeline does not use this value for any decision).
        total_length=0
        count=0
        while IFS=$'\t' read -r chr src feat start end score strand frame attrs; do
            if [ "$feat" = "gene" ]; then
                length=$((end - start + 1))
                total_length=$((total_length + length))
                count=$((count + 1))
            fi
        done < {output.good_gtf}

        if [ $count -gt 0 ]; then
            avg=$((total_length / count))
            echo "$avg" > {output.stats}
            echo "Average gene length: $avg bp" >> {log}
        elif [ "$n_good" -gt 0 ]; then
            # ET/EP mode: CDS-only output, skip length (no gene feature rows)
            echo "0" > {output.stats}
            echo "Average gene length: N/A (CDS-only output, ET/EP mode)" >> {log}
        else
            echo "0" > {output.stats}
            echo "WARNING: No good genes found in {output.good_gtf}!" >> {log}
        fi

        # Report
        REPORT_DIR=output/{wildcards.sample}
        source {script_dir}/report_citations.sh || true
        """

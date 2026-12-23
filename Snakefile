"""
BRAKER4 Snakemake Workflow

Dynamic workflow supporting all BRAKER modes (get_braker_mode in
rules/common.smk):
- ES: Genome only (ab initio self-training)
- ET: RNA-Seq only (Evidence from Transcripts)
- EP: Proteins only (Evidence from Proteins)
- ETP: RNA-Seq + Proteins
- IsoSeq: PacBio long-read + Proteins
- dual: short-read RNA-Seq + PacBio long-read + Proteins (one combined
  GeneMark-ETP run)

Authors: Henning Krall, Katharina J. Hoff
Version: 1.1.0
"""

__author__ = "Henning Krall,Katharina J. Hoff"
__version__ = "1.1.0"

import pandas as pd
import configparser
import os
import sys

# ============================================================================
# Configuration
# ============================================================================

# Read config.ini
# The path can be overridden via the BRAKER4_CONFIG environment variable so
# multiple test scenarios can share a single config.ini.
config_ini_path = os.environ.get('BRAKER4_CONFIG', 'config.ini')
# Allow trailing # / ; comments on value lines (ConfigParser default is None).
config_parser = configparser.ConfigParser(inline_comment_prefixes=('#', ';'))
if not os.path.isfile(config_ini_path):
    raise FileNotFoundError(
        f"config.ini not found at '{config_ini_path}'. "
        "Set BRAKER4_CONFIG to a valid path or create config.ini in the "
        "working directory. See the README for an example configuration."
    )
config_parser.read(config_ini_path)

# Overlay environment-variable overrides on top of the parsed config so that
# users can change individual PARAMS or SLURM_ARGS values without editing
# config.ini. Variables follow the pattern BRAKER4_<SECTION>_<KEY>, except
# for the well-known SLURM_ARGS keys which use the short BRAKER4_<KEY> form.
# Anything set in the environment wins over the file.
for section in ('paths', 'PARAMS', 'SLURM_ARGS', 'fantasia', 'OMARK', 'containers'):
    if not config_parser.has_section(section):
        config_parser.add_section(section)

_env_overrides = {
    # SLURM_ARGS
    'BRAKER4_CPUS_PER_TASK':                  ('SLURM_ARGS', 'cpus_per_task'),
    'BRAKER4_MEM_OF_NODE':                    ('SLURM_ARGS', 'mem_of_node'),
    'BRAKER4_MAX_RUNTIME':                    ('SLURM_ARGS', 'max_runtime'),
    # PARAMS
    'BRAKER4_FUNGUS':                         ('PARAMS', 'fungus'),
    'BRAKER4_MIN_CONTIG':                     ('PARAMS', 'min_contig'),
    'BRAKER4_SKIP_OPTIMIZE_AUGUSTUS':         ('PARAMS', 'skip_optimize_augustus'),
    'BRAKER4_USE_DEV_SHM':                    ('PARAMS', 'use_dev_shm'),
    'BRAKER4_TMP_DIR':                        ('paths', 'tmp_dir'),
    'BRAKER4_GM_MAX_INTERGENIC':              ('PARAMS', 'gm_max_intergenic'),
    'BRAKER4_USE_COMPLEASM_HINTS':            ('PARAMS', 'use_compleasm_hints'),
    'BRAKER4_SKIP_BUSCO':                     ('PARAMS', 'skip_busco'),
    'BRAKER4_RUN_OMARK':                      ('PARAMS', 'run_omark'),
    'BRAKER4_OMAMER_DB':                      ('OMARK', 'omamer_db'),
    'BRAKER4_NO_CLEANUP':                     ('PARAMS', 'no_cleanup'),
    'BRAKER4_ADDON':                          ('PARAMS', 'addon'),
    'BRAKER4_AUTO_MODE_FALLBACK':             ('PARAMS', 'auto_mode_fallback'),
    'BRAKER4_FALLBACK_MIN_INTRONS':           ('PARAMS', 'fallback_min_introns'),
    'BRAKER4_TRANSLATION_TABLE':              ('PARAMS', 'translation_table'),
    'BRAKER4_MIN_PROTEIN_LENGTH':             ('PARAMS', 'min_protein_length'),
    'BRAKER4_ENA_LOCUS_TAG_START':            ('PARAMS', 'ena_locus_tag_start'),
    'BRAKER4_ENA_LOCUS_TAG_STEP':             ('PARAMS', 'ena_locus_tag_step'),
    'BRAKER4_ENA_LOCUS_TAG_DIGITS':           ('PARAMS', 'ena_locus_tag_digits'),
    'BRAKER4_GC_DONOR':                       ('PARAMS', 'gc_donor'),
    'BRAKER4_ALLOW_HINTED_SPLICESITES':       ('PARAMS', 'allow_hinted_splicesites'),
    'BRAKER4_RUN_NCRNA':                      ('PARAMS', 'run_ncrna'),
    'BRAKER4_TRNASCAN_HIGH_CONFIDENCE_FILTER': ('PARAMS', 'trnascan_high_confidence_filter'),
    'BRAKER4_CMSCAN_CHUNK_SIZE':              ('PARAMS', 'cmscan_chunk_size'),
    'BRAKER4_CMSCAN_MAX_CHUNKS':              ('PARAMS', 'cmscan_max_chunks'),
    'BRAKER4_RUN_BEST_BY_COMPLEASM':          ('PARAMS', 'run_best_by_compleasm'),
    'BRAKER4_MASKING_TOOL':                   ('PARAMS', 'masking_tool'),
    'BRAKER4_RNASEQ_ALIGNER':                 ('PARAMS', 'rnaseq_aligner'),
    'BRAKER4_MIN_INTRON_LEN':                 ('PARAMS', 'min_intron_len'),
    'BRAKER4_MAX_INTRON_LEN':                 ('PARAMS', 'max_intron_len'),
    'BRAKER4_USE_MINISPLICE':                 ('PARAMS', 'use_minisplice'),
    'BRAKER4_USE_VARUS':                      ('PARAMS', 'use_varus'),
    'BRAKER4_VARUS_LOGAN':                    ('PARAMS', 'varus_logan'),
    'BRAKER4_VARUS_FASTQ':                    ('PARAMS', 'varus_fastq'),
    'BRAKER4_VARUS_MAX_BATCHES':              ('PARAMS', 'varus_max_batches'),
    'BRAKER4_SKIP_SINGLE_EXON_DOWNSAMPLING':              ('PARAMS', 'skip_single_exon_downsampling'),
    'BRAKER4_DOWNSAMPLING_LAMBDA':                        ('PARAMS', 'downsampling_lambda'),
    'BRAKER4_DOWNSAMPLING_SINGLE_EXON_SKIP_THRESHOLD':    ('PARAMS', 'downsampling_single_exon_skip_threshold'),
    'BRAKER4_FILTER_SINGLE_EXON_GENES':                   ('PARAMS', 'filter_single_exon_genes'),
    'BRAKER4_AUGUSTUS_CHUNKSIZE':             ('PARAMS', 'augustus_chunksize'),
    'BRAKER4_AUGUSTUS_OVERLAP':               ('PARAMS', 'augustus_overlap'),
    # SLURM_ARGS extras
    'BRAKER4_SKIP_MEM_REQUEST':               ('SLURM_ARGS', 'skip_mem_request'),
    # FANTASIA-Lite (optional functional annotation, GPU or CPU)
    'BRAKER4_RUN_FANTASIA':                   ('fantasia', 'enable'),
    'BRAKER4_FANTASIA_DEVICE':                ('fantasia', 'device'),
    'BRAKER4_FANTASIA_SIF':                   ('fantasia', 'sif'),
    'BRAKER4_FANTASIA_HF_CACHE':              ('fantasia', 'hf_cache_dir'),
    'BRAKER4_FANTASIA_LOOKUP_DIR':            ('fantasia', 'lookup_dir'),
    'BRAKER4_FANTASIA_PARTITION':             ('fantasia', 'partition'),
    'BRAKER4_FANTASIA_GPUS':                  ('fantasia', 'gpus'),
    'BRAKER4_FANTASIA_MEM_MB':                ('fantasia', 'mem_mb'),
    'BRAKER4_FANTASIA_CPUS':                  ('fantasia', 'cpus_per_task'),
    'BRAKER4_FANTASIA_MAX_RUNTIME':           ('fantasia', 'max_runtime'),
    'BRAKER4_FANTASIA_MIN_SCORE':             ('fantasia', 'min_score'),
    'BRAKER4_FANTASIA_ADDITIONAL_PARAMS':     ('fantasia', 'additional_params'),
    # containers: a local SIF before an image is on the registry (tests)
    'BRAKER4_RUSTAR_IMAGE':                   ('containers', 'rustar_image'),
}
for _env_name, (_section, _key) in _env_overrides.items():
    if _env_name in os.environ:
        config_parser.set(_section, _key, os.environ[_env_name])

augustus_config_path = os.path.abspath(config_parser['paths'].get('augustus_config_path', 'augustus_config'))

# Node-local scratch root ([paths] tmp_dir, used through scripts/tmp_dir.sh).
# Empty: each job's $TMPDIR, else /tmp.
config['tmp_dir'] = config_parser.get('paths', 'tmp_dir', fallback='').strip()
TMP_ROOT = config['tmp_dir']
# Singularity binds /tmp and $HOME by default; any other scratch root must be
# bound into the containers explicitly. A root that does not exist where
# Snakemake runs is not bound (Singularity refuses missing bind sources); the
# jobs then fall back to output/<sample>/ with a WARNING.
if (TMP_ROOT and os.path.isdir(TMP_ROOT)
        and not TMP_ROOT.startswith(('/tmp/', '/home/')) and TMP_ROOT not in ('/tmp', '/home')):
    for _var in ('SINGULARITY_BIND', 'APPTAINER_BIND'):
        _have = [b for b in os.environ.get(_var, '').split(',') if b]
        if TMP_ROOT not in _have:
            os.environ[_var] = ','.join(_have + [TMP_ROOT])

# Pass config to Snakemake config dict
config['samples_file'] = config_parser['paths'].get('samples_file', 'samples.csv')
config['fungus'] = config_parser.getboolean('PARAMS', 'fungus', fallback=False)
config['min_contig'] = config_parser.getint('PARAMS', 'min_contig', fallback=10000)
_container_defaults = {
    'braker3_image':   'docker://teambraker/braker3:v3.1.6',
    'minimap2_image':  'docker://katharinahoff/minimap-minisplice:v0.1',
    'minisplice_image':'docker://katharinahoff/minimap-minisplice:v0.1',
    'red_image':       'docker://quay.io/biocontainers/red:2018.09.10--h9948957_3',
    'gffcompare_image':'docker://quay.io/biocontainers/gffcompare:0.12.6--h9f5acd7_1',
    'agat_image':      'docker://quay.io/biocontainers/agat:1.4.1--pl5321hdfd78af_0',
    'pybarrnap_image': 'docker://quay.io/biocontainers/pybarrnap:0.5.1--pyhdfd78af_0',
    'busco_image':     'docker://ezlabgva/busco:v6.1.0_cv2',
    'omark_image':     'docker://quay.io/biocontainers/omark:0.4.1--pyh7e72e81_0',
    'tetools_image':   'docker://dfam/tetools:2.01',
    'varus_image':     'docker://gaiusaugustus/pyvarus:v2.3.0',
    'trnascan_image': 'docker://quay.io/biocontainers/trnascan-se:2.0.12--pl5321h031d066_0',
    'feelnc_image': 'docker://quay.io/biocontainers/feelnc:0.2--pl526_0',
    'infernal_image': 'docker://quay.io/biocontainers/infernal:1.1.5--pl5321h031d066_2',
    'rustar_image':   'docker://gaiusaugustus/rustar:0.2.0-32fbbc1',
}
for _img_key, _img_default in _container_defaults.items():
    config[_img_key] = config_parser.get('containers', _img_key, fallback=_img_default)

# When [SLURM_ARGS] cpus_per_task is missing from config.ini (typical for
# local runs), fall back to workflow.cores so that `snakemake --cores N`
# controls per-rule parallelism. Without this fallback, multithreaded rules
# like run_augustus_hints would run single-threaded regardless of --cores.
# See https://github.com/Gaius-Augustus/BRAKER4/issues/10.
#
# --cores is optional with --executor slurm, and workflow.cores raises when it
# is unset, so read it defensively. Snakemake caps every job's threads at
# --cores, SLURM jobs included: `--cores 1 --executor slurm` submits every
# rule with one CPU (two hyperthreads on brain) whatever cpus_per_task says.
try:
    _cli_cores = workflow.cores
except Exception:
    _cli_cores = None
_skip_mem = config_parser.getboolean('SLURM_ARGS', 'skip_mem_request', fallback=False)
config['slurm_args'] = {
    'cpus_per_task': config_parser.getint('SLURM_ARGS', 'cpus_per_task',
                                          fallback=_cli_cores or 1),
    'mem_of_node': 0 if _skip_mem else config_parser.getint('SLURM_ARGS', 'mem_of_node', fallback=16000),
    'max_runtime': config_parser.getint('SLURM_ARGS', 'max_runtime', fallback=60),
    'skip_mem': _skip_mem,
}

# Memory of single-threaded rules. The per-CPU share of the node is too small
# on nodes with many cores (206200 MB // 256 = 805 MB on brain): the cgroup
# also holds the Snakemake process that the job step starts and the
# Singularity runtime, and downsample_training_genes, convert_to_genbank and
# run_tsebra were OOM-killed before their shell ran. Use at least 8 GB (never
# more than the node has) and grow with each --restart-times attempt.
SINGLE_THREAD_MIN_MEM_MB = 8000
def mem_single_thread(wildcards, attempt):
    if config['slurm_args']['skip_mem']:
        return 0
    node = config['slurm_args']['mem_of_node']
    base = max(node // config['slurm_args']['cpus_per_task'], SINGLE_THREAD_MIN_MEM_MB)
    return min(base * attempt, node)

# Warn only in the main process; SLURM job steps re-parse this file with the
# job's own --cores.
try:
    _is_job_step = workflow.remote_exec
except Exception:
    _is_job_step = False
if (not _is_job_step and _cli_cores is not None
        and _cli_cores < config['slurm_args']['cpus_per_task']):
    print(f"WARNING: --cores {_cli_cores} caps every rule at {_cli_cores} "
          f"thread(s), SLURM jobs included, although cpus_per_task = "
          f"{config['slurm_args']['cpus_per_task']}. With --executor slurm, "
          f"omit --cores or set it to cpus_per_task.", file=sys.stderr)

config['skip_optimize_augustus'] =config_parser.getboolean(
    'PARAMS',
    'skip_optimize_augustus',
    fallback=False
)

# pyVARUS Logan pre-screen is off by default: the benchmark BAMs were sampled
# before Logan existed, so default runs stay comparable to them.
config['varus_logan'] = config_parser.getboolean(
    'PARAMS',
    'varus_logan',
    fallback=False
)

# varus_fastq = 1: the local FASTQ libraries of a sample (fastq_r1, fastq_r2)
# are not aligned in full with HISAT2; pyVARUS samples batches of reads from
# them (varus run --fastq), together with SRA runs when varus_genus and
# varus_species are filled in. varus_max_batches is the upper bound on the
# number of batches (50,000 read pairs each) of one pyVARUS run.
config['varus_fastq'] = config_parser.getboolean(
    'PARAMS',
    'varus_fastq',
    fallback=False
)
config['varus_max_batches'] = config_parser.getint(
    'PARAMS',
    'varus_max_batches',
    fallback=1000
)
if config['varus_max_batches'] < 1:
    raise ValueError("[PARAMS] varus_max_batches must be at least 1")

config['skip_single_exon_downsampling'] = config_parser.getboolean(
    'PARAMS',
    'skip_single_exon_downsampling',
    fallback=False
)

config['downsampling_lambda'] = config_parser.getint(
    'PARAMS',
    'downsampling_lambda',
    fallback=2
)

config['downsampling_single_exon_skip_threshold'] = config_parser.getint(
    'PARAMS',
    'downsampling_single_exon_skip_threshold',
    fallback=95
)

# TSEBRA --filter_single_exon_genes drops single-exon predictions without
# hint support. "auto" applies it to genomes > 300 Mbp only; 1/0 force it
# on/off (issues #83, #87).
_filter_se = config_parser.get('PARAMS', 'filter_single_exon_genes',
                               fallback='auto').strip().lower()
_filter_se = {'true': '1', 'yes': '1', 'on': '1',
              'false': '0', 'no': '0', 'off': '0'}.get(_filter_se, _filter_se)
if _filter_se not in ('auto', '0', '1'):
    raise ValueError(f"[PARAMS] filter_single_exon_genes must be auto, 0 or 1, not '{_filter_se}'")
config['filter_single_exon_genes'] = _filter_se

config['use_dev_shm'] = config_parser.getboolean(
    'PARAMS',
    'use_dev_shm',
    fallback=False
)

config['gm_max_intergenic'] = config_parser.getint(
    'PARAMS',
    'gm_max_intergenic',
    fallback=None
)

# Compleasm always runs in BRAKER4. There is intentionally no kill-switch
# for it because best_by_compleasm needs compleasm in protein mode to do
# BUSCO-rescue during the TSEBRA merge step. The compleasm rule also
# produces the genome-completeness QC summary used in the report.
#
# What IS configurable is whether the compleasm-derived CDSpart hints
# (from run_compleasm in genome mode) are fed into the AUGUSTUS hintsfile.
# When True (default), they are. When False, the same compleasm run still
# happens but its hints stay out of the AUGUSTUS hintsfile.
#
# Why this matters: BUSCO-derived c2h CDSpart hints can shift TSEBRA's
# per-transcript scoring on borderline AUGUSTUS predictions, occasionally
# costing a few percentage points of locus-level sensitivity. Disabling
# them produces a configuration closer to native braker.pl, which never
# uses BUSCO hints in the AUGUSTUS run.
config['use_compleasm_hints'] = config_parser.getboolean(
    'PARAMS', 'use_compleasm_hints', fallback=True
)

config['skip_busco'] = config_parser.getboolean(
    'PARAMS', 'skip_busco', fallback=False
)

config['run_omark'] = config_parser.getboolean(
    'PARAMS', 'run_omark', fallback=False
)

config['omamer_db'] = config_parser.get(
    'OMARK', 'omamer_db', fallback=None
)

config['no_cleanup'] = config_parser.getboolean(
    'PARAMS', 'no_cleanup', fallback=False
)

# Add-on mode for finished runs: ncRNA annotation, FANTASIA-Lite, the ENA
# export and the report run on the gene set in output/<sample>/results/;
# no other step runs (rules/postprocessing/addon.smk, README "Add-on mode").
config['addon'] = config_parser.getboolean(
    'PARAMS', 'addon', fallback=False
)

# Automatic mode fallback (default on): a sample whose evidence is too thin
# for the planned GeneMark mode continues in the next simpler mode instead
# of failing: ETP -> EP -> ES and ET -> ES. The decisions are made at run
# time by the checkpoints in rules/genemark/check_evidence.smk and read by
# get_effective_mode() in rules/common.smk. fallback_min_introns = 0
# (default): only a GeneMark run that really failed changes the mode. With a
# value > 0 the intron hints are also checked before GeneMark (multiplicity
# RNA-Seq >= 10, proteins >= 4); braker.pl warns below 150 such introns that
# GeneMark-ET/EP may crash.
config['auto_mode_fallback'] = config_parser.getboolean(
    'PARAMS', 'auto_mode_fallback', fallback=True
)
config['fallback_min_introns'] = config_parser.getint(
    'PARAMS', 'fallback_min_introns', fallback=0
)

config['translation_table'] = config_parser.getint(
    'PARAMS', 'translation_table', fallback=1
)

# Shortest protein (amino acids) kept in braker.gtf (scripts/normalize_gtf.py,
# rule normalize_cds); 0 keeps all. GeneMark.hmm3 writes degenerate models
# (a 1 bp CDS, or a start codon exon plus a 6 bp exon) that TSEBRA passes on.
config['min_protein_length'] = config_parser.getint(
    'PARAMS', 'min_protein_length', fallback=10
)
if config['min_protein_length'] < 0:
    raise ValueError(
        f"min_protein_length must be >= 0, got {config['min_protein_length']}"
    )

# Numbering of the locus tags in the ENA GFF3 export (samples with
# ena_locus_tag_prefix): PREFIX_<number>, numbers from start in steps of step,
# zero-padded to digits (0 = as many as needed, at least 6).
config['ena_locus_tag_start'] = config_parser.getint('PARAMS', 'ena_locus_tag_start', fallback=10)
config['ena_locus_tag_step'] = config_parser.getint('PARAMS', 'ena_locus_tag_step', fallback=10)
config['ena_locus_tag_digits'] = config_parser.getint('PARAMS', 'ena_locus_tag_digits', fallback=0)
if (config['ena_locus_tag_start'] < 0 or config['ena_locus_tag_step'] < 1
        or config['ena_locus_tag_digits'] < 0):
    raise ValueError(
        f"Invalid ENA locus tag numbering: ena_locus_tag_start = "
        f"{config['ena_locus_tag_start']} (must be >= 0), ena_locus_tag_step = "
        f"{config['ena_locus_tag_step']} (>= 1), ena_locus_tag_digits = "
        f"{config['ena_locus_tag_digits']} (>= 0, 0 = automatic)")
# GeneMark-ES (gmes_petap.pl) inside the teambraker/braker3 container
# hard-rejects any genetic code except 1, 6, and 29. Verified at gmes_petap.pl
# sub CheckGcode — it exits with "error, input genetic code X is not supported"
# for anything else. Reject other codes at config-parse time so the failure
# is immediate with a clear explanation, instead of wasting compute on
# upstream rules that would eventually crash at GeneMark.
#
# Note: braker.pl itself nominally accepts tables 6, 10, 12, 25, 26, 27, 28,
# 29, 30, 31 at its top-level check, but the downstream gmes_petap.pl
# invocation would crash for any of 10/12/25/26/27/28/30/31 — so braker.pl's
# broader acceptance list is effectively a braker.pl bug we deliberately do
# not replicate here. See BRAKER_PARITY_AUDIT.md finding #15.
#
# Table 29 (Mesodinium) is accepted by gmes_petap.pl but not implemented in
# AUGUSTUS: NUM_TRANSTABS is 24 and GeneticCode::chooseTranslationTable falls
# back to table 1 without an error for any higher number, so TAA and TAG
# would be stop codons in etraining and prediction. It is therefore rejected.
_SUPPORTED_GCODES = {1, 6}
if config['translation_table'] not in _SUPPORTED_GCODES:
    raise ValueError(
        f"Invalid translation_table={config['translation_table']}. "
        f"BRAKER4 only supports {sorted(_SUPPORTED_GCODES)} because "
        "GeneMark-ES (gmes_petap.pl) inside the teambraker/braker3 "
        "container accepts only 1, 6 and 29, and AUGUSTUS does not "
        "implement table 29 (it falls back to table 1). "
        "Table 1 is the standard code; table 6 is the ciliate nuclear "
        "code where TAA and TAG code for Gln and TGA is the only stop "
        "codon. "
        "See https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi"
    )

config['gc_donor'] = config_parser.getfloat(
    'PARAMS', 'gc_donor', fallback=0.001
)

config['allow_hinted_splicesites'] = config_parser.get(
    'PARAMS', 'allow_hinted_splicesites', fallback='gcag,atac'
)

# AUGUSTUS chunking for parallel hint-based prediction. createAugustusJoblist.pl
# splits the genome into chunks of `augustus_chunksize` bp with `augustus_overlap`
# bp shared between adjacent chunks for de-duplication by join_aug_pred.pl. If a
# gene is longer than the overlap, the two halves on adjacent chunks cannot be
# reconciled — so the overlap must exceed the longest expected gene.
#
# Defaults:
#   augustus_chunksize = 3000000  (BRAKER4 deviation; braker.pl uses 2500000)
#   augustus_overlap   = 500000   (matches braker.pl for hint-based predictions)
config['augustus_chunksize'] = config_parser.getint(
    'PARAMS', 'augustus_chunksize', fallback=3000000
)
config['augustus_overlap'] = config_parser.getint(
    'PARAMS', 'augustus_overlap', fallback=500000
)

config['run_ncrna'] = config_parser.getboolean(
    'PARAMS', 'run_ncrna', fallback=False
)

# Keep only tRNAs that pass tRNAscan-SE's EukHighConfidenceFilter (removes
# pseudogenes and tRNA-derived SINEs; issue #49). Only used when run_ncrna = 1.
config['trnascan_high_confidence_filter'] = config_parser.getboolean(
    'PARAMS', 'trnascan_high_confidence_filter', fallback=False
)

# Infernal cmscan runs in chunks of whole sequences, one SLURM job per chunk
# (rules/ncrna/run_infernal.smk). Number of chunks: genome file size divided
# by cmscan_chunk_size, rounded up, at most cmscan_max_chunks. A genome up to
# cmscan_chunk_size bp is searched in one job. Only used when run_ncrna = 1.
config['cmscan_chunk_size'] = config_parser.getint(
    'PARAMS', 'cmscan_chunk_size', fallback=250000000
)
config['cmscan_max_chunks'] = config_parser.getint(
    'PARAMS', 'cmscan_max_chunks', fallback=50
)
for _key in ('cmscan_chunk_size', 'cmscan_max_chunks'):
    if config[_key] < 1:
        raise ValueError(f"{_key} must be a positive integer, got {config[_key]}")

config['run_best_by_compleasm'] = config_parser.getboolean(
    'PARAMS', 'run_best_by_compleasm', fallback=True
)

config['masking_tool'] = config_parser.get(
    'PARAMS', 'masking_tool', fallback='repeatmasker'
).strip().lower()
if config['masking_tool'] not in ('repeatmasker', 'red'):
    raise ValueError(
        f"masking_tool must be 'repeatmasker' or 'red', got '{config['masking_tool']}'"
    )

# Aligner for FASTQ and SRA short reads (#115). hisat2 (default) or rustar
# (Rust reimplementation of STAR, always two-pass). pyVARUS (>= 2.2.0)
# aligns its batches with the same aligner.
config['rnaseq_aligner'] = config_parser.get(
    'PARAMS', 'rnaseq_aligner', fallback='hisat2'
).strip().lower() or 'hisat2'
if config['rnaseq_aligner'] not in ('hisat2', 'rustar'):
    raise ValueError(
        f"rnaseq_aligner must be 'hisat2' or 'rustar', got '{config['rnaseq_aligner']}'"
    )

# Shortest intron, for species with introns shorter than 39 bp (ciliates).
# Empty (default): the minimum of each tool as before (bam2hints 32,
# AUGUSTUS 39 for hints and 42 in its intron model, aligners 20 or 21).
# Set to N: intron hints from N bp (bam2hints, also inside GeneMark-ETP),
# AUGUSTUS min_intron_len N and splice-site windows that admit N bp introns
# (scripts/short_intron_params.py), rustar and pyVARUS align gaps from N bp
# as introns. 15 to 38; below 20 only with rnaseq_aligner = rustar when
# BRAKER4 aligns short reads (checked once the data types are known).
_min_intron_len = config_parser.get('PARAMS', 'min_intron_len', fallback='').strip()
if _min_intron_len == '':
    config['min_intron_len'] = None
else:
    try:
        config['min_intron_len'] = int(_min_intron_len)
    except ValueError:
        raise ValueError(
            f"min_intron_len must be an integer from 15 to 38 or empty, got '{_min_intron_len}'"
        )
    if not 15 <= config['min_intron_len'] <= 38:
        raise ValueError(
            f"min_intron_len must be from 15 to 38 (or empty: introns from 39 bp, the "
            f"default), got {config['min_intron_len']}"
        )

# Longest intron, for every tool that aligns RNA-Seq reads or turns the
# alignments into intron hints: rustar (--alignIntronMax and
# --alignMatesGapMax), HISAT2 (--max-intronlen), bam2hints (--maxintronlen,
# also inside GeneMark-ETP) and, when set, pyVARUS (varus run
# --max-intron-len, pyVARUS >= 2.3.0). Empty: 500,000, HISAT2's own limit.
# At least 20 and greater than min_intron_len. max_intron_len_set tells a
# value from the config (or BRAKER4_MAX_INTRON_LEN) from the default.
MAX_INTRON_LEN_DEFAULT = 500000
_max_intron_len = config_parser.get('PARAMS', 'max_intron_len', fallback='').strip()
config['max_intron_len_set'] = _max_intron_len != ''
if _max_intron_len == '':
    config['max_intron_len'] = MAX_INTRON_LEN_DEFAULT
else:
    try:
        config['max_intron_len'] = int(_max_intron_len)
    except ValueError:
        raise ValueError(
            f"max_intron_len must be an integer of at least 20 or empty (default "
            f"{MAX_INTRON_LEN_DEFAULT}), got '{_max_intron_len}'"
        )
    if config['max_intron_len'] < 20:
        raise ValueError(
            f"max_intron_len must be at least 20 (or empty: {MAX_INTRON_LEN_DEFAULT}, the "
            f"default), got {config['max_intron_len']}"
        )
if config['min_intron_len'] is not None and config['max_intron_len'] <= config['min_intron_len']:
    raise ValueError(
        f"max_intron_len ({config['max_intron_len']}) must be greater than "
        f"min_intron_len ({config['min_intron_len']})"
    )

config['use_minisplice'] = config_parser.getboolean(
    'PARAMS', 'use_minisplice', fallback=False
)

# FANTASIA-Lite functional annotation (optional).
# Off by default. device = gpu (default) has been validated on an A100 in the
# Hoff lab; device = cpu runs ProtT5 on CPU cores (much slower, no GPU queue).
# See README "run_fantasia" section.
config['run_fantasia'] = config_parser.getboolean(
    'fantasia', 'enable', fallback=False
)
config['fantasia'] = {
    'device':           config_parser.get('fantasia', 'device', fallback='gpu').strip().lower() or 'gpu',
    'sif':              config_parser.get('fantasia', 'sif', fallback=''),
    'hf_cache_dir':     config_parser.get('fantasia', 'hf_cache_dir', fallback=''),
    'lookup_dir':       config_parser.get('fantasia', 'lookup_dir', fallback=''),
    'additional_params': config_parser.get('fantasia', 'additional_params', fallback=''),
    'min_score':        config_parser.get('fantasia', 'min_score', fallback='0.5'),
    'partition':        config_parser.get('fantasia', 'partition', fallback=''),
    'gpus':             config_parser.get('fantasia', 'gpus', fallback='1'),
    'mem_mb':           config_parser.get('fantasia', 'mem_mb',
                                          fallback=str(config['slurm_args']['mem_of_node'])),
    'cpus_per_task':    config_parser.get('fantasia', 'cpus_per_task',
                                          fallback=str(config['slurm_args']['cpus_per_task'])),
    'max_runtime':      config_parser.get('fantasia', 'max_runtime',
                                          fallback=str(config['slurm_args']['max_runtime'])),
}
# FANTASIA-Lite image: the Apptainer SIF that CBBIO/FANTASIA-Lite publishes on
# GHCR, pinned to the commit tag of FANTASIA-Lite main a36aed3 (2026-11-26;
# 1.2.0 plus the FAISS lookup backend and neighbor_rank in raw results).
# Not pulled by Snakemake: [fantasia] sif is the path of a pre-pulled copy.
FANTASIA_IMAGE = "oras://ghcr.io/cbbio/fantasia-lite:sha-a36aed33328658c50a037e947c0c6bcb377996c8"
FANTASIA_LOOKUP_URL = "https://zenodo.org/records/21485626/files/fantasia_lite_data_folder.tgz"
if config['fantasia']['device'] not in ('gpu', 'cpu'):
    raise ValueError(
        f"fantasia.device must be 'gpu' or 'cpu', got {config['fantasia']['device']!r}"
    )
if config['run_fantasia']:
    if not config['fantasia']['sif']:
        raise ValueError(
            "fantasia.enable=1 but fantasia.sif is empty. Set the path to the "
            "FANTASIA-Lite Singularity image (pre-pulled from "
            f"{FANTASIA_IMAGE}) in config.ini "
            "[fantasia] sif=, or via BRAKER4_FANTASIA_SIF. You can stage both "
            "the SIF and the ProtT5 cache by running:\n"
            "    BRAKER4_DOWNLOAD_FANTASIA=1 bash test_data/download_test_data.sh"
        )
    if not os.path.isfile(config['fantasia']['sif']):
        raise FileNotFoundError(
            f"fantasia.enable=1 but the configured SIF does not exist on disk: "
            f"{config['fantasia']['sif']}\n"
            "BRAKER4 will not start a run that would only fail later inside the "
            "FANTASIA rule. Either pre-pull the image yourself with "
            f"`singularity pull <path> {FANTASIA_IMAGE}`, "
            "or run:\n"
            "    BRAKER4_DOWNLOAD_FANTASIA=1 bash test_data/download_test_data.sh"
        )
    if not config['fantasia']['hf_cache_dir']:
        raise ValueError(
            "fantasia.enable=1 but fantasia.hf_cache_dir is empty. Pre-cache "
            "the Rostlab/prot_t5_xl_uniref50 HuggingFace model and set "
            "fantasia.hf_cache_dir to the cache directory in config.ini, or via "
            "BRAKER4_FANTASIA_HF_CACHE. The same downloader script "
            "(BRAKER4_DOWNLOAD_FANTASIA=1 bash test_data/download_test_data.sh) "
            "stages the cache for you."
        )
    if not os.path.isdir(config['fantasia']['hf_cache_dir']):
        raise FileNotFoundError(
            f"fantasia.enable=1 but the configured HuggingFace cache directory "
            f"does not exist: {config['fantasia']['hf_cache_dir']}\n"
            "FANTASIA-Lite runs in HF_HUB_OFFLINE mode, so the ProtT5 weights "
            "must already be on disk before the rule is invoked. Run:\n"
            "    BRAKER4_DOWNLOAD_FANTASIA=1 bash test_data/download_test_data.sh"
        )
    if not config['fantasia']['lookup_dir']:
        raise ValueError(
            "fantasia.enable=1 but fantasia.lookup_dir is empty. Download the "
            "FANTASIA-Lite V1 lookup bundle from Zenodo (DOI "
            "10.5281/zenodo.19742925) and set "
            "fantasia.lookup_dir to the extracted directory in config.ini, or "
            "via BRAKER4_FANTASIA_LOOKUP_DIR."
        )
    if not os.path.isdir(config['fantasia']['lookup_dir']):
        raise FileNotFoundError(
            f"fantasia.enable=1 but the configured lookup_dir does not exist: "
            f"{config['fantasia']['lookup_dir']}\n"
            "Download the FANTASIA V1 lookup bundle from "
            f"{FANTASIA_LOOKUP_URL} "
            "and extract it to that path."
        )

config['username'] = os.environ.get("USER", "unknown")
script_dir = os.path.join(os.path.dirname(workflow.main_snakefile), "scripts")

# Shared data paths (avoid re-downloading per scenario)
_shared_data = os.path.join(os.path.dirname(workflow.main_snakefile), 'shared_data')
config['busco_download_path'] = os.path.abspath(
    config_parser.get('paths', 'busco_download_path',
                      fallback=os.path.join(_shared_data, 'busco_downloads'))
)
# compleasm uses a flat layout ({path}/{lineage}/) while BUSCO uses
# {busco_download_path}/lineages/{lineage}/. By defaulting
# compleasm_download_path to the BUSCO "lineages" subdirectory, a single
# extracted lineage tarball serves both tools and we avoid downloading the
# same data twice. Users can still override this in [paths] if they want
# the caches kept apart.
config['compleasm_download_path'] = os.path.abspath(
    config_parser.get('paths', 'compleasm_download_path',
                      fallback=os.path.join(config['busco_download_path'], 'lineages'))
)
_rfam_default_dir = os.path.abspath(
    config_parser.get('paths', 'rfam_path',
                      fallback=os.path.join(_shared_data, 'rfam'))
)
config['rfam_path'] = _rfam_default_dir
config['rfam_cm'] = os.path.abspath(
    config_parser.get('paths', 'rfam_cm',
                      fallback=os.path.join(_rfam_default_dir, 'Rfam.cm'))
)
config['rfam_clanin'] = os.path.abspath(
    config_parser.get('paths', 'rfam_clanin',
                      fallback=os.path.join(_rfam_default_dir, 'Rfam.clanin'))
)
if config['run_ncrna']:
    missing_rfam_files = [
        path for path in (config['rfam_cm'], config['rfam_clanin'])
        if not os.path.isfile(path)
    ]
    if missing_rfam_files:
        raise FileNotFoundError(
            "run_ncrna=1 requires accessible Rfam database files. "
            "Set [paths] rfam_cm and rfam_clanin in config.ini (or the legacy "
            "rfam_path containing both files). Missing: "
            + ", ".join(missing_rfam_files)
        )

def _find_ete_taxa_path():
    """Return the directory with taxa.sqlite or taxdump.tar.gz for ete3, or ''."""
    explicit = config_parser.get('OMARK', 'ete_taxa_path', fallback='')
    if explicit:
        return os.path.abspath(explicit)
    candidate = os.path.join(_shared_data, 'ete_taxa')
    if os.path.isdir(candidate):
        return candidate
    return ''

config['ete_taxa_path'] = _find_ete_taxa_path()

config['pipeline_version'] = __version__

# ============================================================================
# Include Common Functions and Sample Parsing
# ============================================================================

include: "rules/common.smk"

# ============================================================================
# Conditional Rule Inclusion Based on Data Types
# ============================================================================

# Detect which data types are present across all samples
GLOBAL_DATA_TYPES = {
    'needs_bam_sorting': False,
    'has_bam': False,
    'has_fastq': False,
    'has_sra': False,
    'has_varus': False,
    'has_isoseq': False,
    'has_isoseq_bam': False,
    'has_isoseq_fastq': False,
    'has_proteins': False,
    'needs_masking': False,
    'has_reference_gtf': False
}

for sample in SAMPLES:
    types = detect_data_types(sample)
    if types['has_bam']:
        GLOBAL_DATA_TYPES['needs_bam_sorting'] = True
        GLOBAL_DATA_TYPES['has_bam'] = True
    if types['has_fastq']:
        GLOBAL_DATA_TYPES['has_fastq'] = True
    if types['has_sra']:
        GLOBAL_DATA_TYPES['has_sra'] = True
    if types['has_varus']:
        GLOBAL_DATA_TYPES['has_varus'] = True
    if types['has_isoseq']:
        GLOBAL_DATA_TYPES['has_isoseq'] = True
        if types.get('has_isoseq_fastq'):
            GLOBAL_DATA_TYPES['has_isoseq_fastq'] = True
        else:
            GLOBAL_DATA_TYPES['has_isoseq_bam'] = True
    if types['has_proteins']:
        GLOBAL_DATA_TYPES['has_proteins'] = True
    if types['needs_masking']:
        GLOBAL_DATA_TYPES['needs_masking'] = True
    if types.get('has_reference_gtf'):
        GLOBAL_DATA_TYPES['has_reference_gtf'] = True

# rustar with the default max_intron_len: it searches every read in a window
# of 500,000 bp. On compact genomes such long introns are spurious, and with
# 20,000 rustar aligned 10 to 24 times faster on two chromosome-level ciliate
# genomes (README, max_intron_len). Main process only, not in add-on mode.
if (config['rnaseq_aligner'] == 'rustar' and not config['max_intron_len_set']
        and not _is_job_step and not config['addon']
        and (GLOBAL_DATA_TYPES['has_sra'] or GLOBAL_DATA_TYPES['has_fastq']
             or GLOBAL_DATA_TYPES['has_varus'])):
    print(f"WARNING: rnaseq_aligner = rustar with max_intron_len at its default of "
          f"{MAX_INTRON_LEN_DEFAULT:,} bp. For a compact genome (fungi, green algae, "
          "diatoms, ciliates), set max_intron_len to the longest intron you expect, "
          "for example 20000: on chromosome-level genomes rustar aligned 10 to 24 times "
          "faster with 20,000 than with its own limit of 589,824 bp, and found the same "
          "short introns.", file=sys.stderr)

# min_intron_len below 20: HISAT2 cannot align such introns (it refuses
# --min-intronlen below 20), so the reads BRAKER4 or pyVARUS align must go
# through rustar. Pre-aligned BAM files are taken as they are.
if config['min_intron_len'] is not None and config['min_intron_len'] < 20:
    if config['rnaseq_aligner'] != 'rustar' and (
            GLOBAL_DATA_TYPES['has_sra'] or GLOBAL_DATA_TYPES['has_fastq']
            or GLOBAL_DATA_TYPES['has_varus']):
        raise ValueError(
            f"min_intron_len = {config['min_intron_len']} needs rnaseq_aligner = rustar: "
            "HISAT2 does not align introns shorter than 20 bp. Set rnaseq_aligner = rustar, "
            "or min_intron_len to 20 or more, or give pre-aligned BAM files."
        )
    print(f"NOTE: min_intron_len = {config['min_intron_len']}: GeneMark (ES, ET, EP, ETP) "
          "does not predict introns shorter than 20 bp. Shorter introns reach AUGUSTUS "
          "through the RNA-Seq hints only, and its training genes come from GeneMark.")

# Add-on mode ([PARAMS] addon = 1, see rules/postprocessing/addon.smk): the
# gene set of a finished run is taken from output/<sample>/results/ and only
# ncRNA annotation, FANTASIA-Lite, the ENA export and the report run. None of
# the rule files of alignment, repeat masking, GeneMark, AUGUSTUS training
# and prediction, TSEBRA, UTRs or QC is included in this mode, so no change
# of a rule, a container image or a parameter can start one of these steps.
ADDON = config['addon']

if ADDON:
    HAS_TRANSCRIPTS = any(get_braker_mode(s) in ('et', 'etp', 'isoseq', 'dual') for s in SAMPLES)
    RUN_NCRNA = config.get('run_ncrna', False)
    print("\nAdd-on mode (addon = 1): the gene sets in output/<sample>/results/ are kept.")
    print("  Alignment, repeat masking, GeneMark, AUGUSTUS, TSEBRA, UTRs and QC do not run.")
    # header-cleaned genome (and the pre-masked genome of samples.csv)
    include: "rules/preprocessing/prepare_genome.smk"
    if RUN_NCRNA:
        print("  ✓ ncRNA annotation (rRNA, tRNA, Rfam families, lncRNA where a StringTie assembly is left)")
        include: "rules/ncrna/run_barrnap.smk"
        include: "rules/ncrna/run_trnascan.smk"
        include: "rules/ncrna/run_infernal.smk"
        if HAS_TRANSCRIPTS:
            include: "rules/ncrna/run_feelnc.smk"
    if config.get('run_fantasia', False):
        print("  ✓ FANTASIA-Lite functional annotation (GPU or CPU)")
        include: "rules/postprocessing/run_fantasia.smk"
    if any(get_ena_settings(s)["locus_tag_prefix"] for s in SAMPLES):
        print("  ✓ GFF3 for ENA submission")
    include: "rules/postprocessing/export_ena_gff3.smk"
    print("  ✓ Report")
    include: "rules/postprocessing/addon.smk"
else:
    # Print what will be included
    # Compute per-sample modes for accurate reporting
    _MODES = {get_braker_mode(s) for s in SAMPLES}

    print("\nIncluding rules based on detected data types:")
    if GLOBAL_DATA_TYPES['has_sra']:
        print("  ✓ SRA download (prefetch + fastq-dump)")
    if GLOBAL_DATA_TYPES['has_sra'] or GLOBAL_DATA_TYPES['has_fastq']:
        if config['rnaseq_aligner'] == 'rustar':
            print("  ✓ rustar alignment (two-pass)")
        else:
            print("  ✓ HISAT2 alignment")
    if GLOBAL_DATA_TYPES['needs_bam_sorting']:
        print("  ✓ BAM sorting and validation")
    if config['min_intron_len'] is not None:
        print(f"  ✓ short introns from {config['min_intron_len']} bp (min_intron_len)")
    if config['max_intron_len_set']:
        print(f"  ✓ introns up to {config['max_intron_len']:,} bp (max_intron_len)")
    if 'et' in _MODES:
        print("  ✓ RNA-Seq hints generation (bam2hints)")
        print("  ✓ GeneMark-ET training")
    if _MODES & {'etp', 'isoseq', 'dual'}:
        print("  ✓ GeneMark-ETP (combined transcript + protein training)")
    if 'dual' in _MODES:
        print("  ✓ Dual-ETP mode (combined short-read + IsoSeq GeneMark-ETP run)")
    if 'ep' in _MODES:
        print("  ✓ Protein hints generation (ProtHint)")
        print("  ✓ GeneMark-ES (ab initio seeds)")
        print("  ✓ GeneMark-EP (protein evidence training)")
    if 'es' in _MODES:
        print("  ✓ GeneMark-ES (ab initio, no evidence)")
    if GLOBAL_DATA_TYPES['has_varus']:
        print("  ✓ VARUS sampling and alignment (SRA runs and/or local FASTQ)")
    if GLOBAL_DATA_TYPES['has_isoseq_fastq']:
        print("  ✓ minimap2 IsoSeq FASTQ/FASTA alignment")
    if GLOBAL_DATA_TYPES['needs_masking']:
        if config['masking_tool'] == 'red':
            print("  ✓ Red repeat masking (fast, no repeat library)")
        else:
            print("  ✓ RepeatModeler2 + RepeatMasker (genome masking)")
    if GLOBAL_DATA_TYPES['has_reference_gtf']:
        print("  ✓ gffcompare evaluation against reference annotation")
    if config['auto_mode_fallback'] and _MODES & {'etp', 'et', 'ep'}:
        print("  ✓ Automatic mode fallback when the evidence is too thin "
              "(ETP -> EP -> ES, ET -> ES; auto_mode_fallback = 0 turns it off)")
    print()

    # Include SRA download rules
    if GLOBAL_DATA_TYPES['has_sra']:
        include: "rules/preprocessing/download_sra.smk"

    # Include the alignment rules for SRA downloads and user-provided FASTQs:
    # HISAT2 (default) or rustar ([PARAMS] rnaseq_aligner)
    if GLOBAL_DATA_TYPES['has_sra'] or GLOBAL_DATA_TYPES['has_fastq']:
        if config['rnaseq_aligner'] == 'rustar':
            include: "rules/preprocessing/rustar_align.smk"
        else:
            include: "rules/preprocessing/hisat2_align.smk"

    # Include minimap2 alignment rules (for unaligned IsoSeq FASTA/FASTQ)
    if GLOBAL_DATA_TYPES['has_isoseq_fastq']:
        include: "rules/preprocessing/minimap2_isoseq_align.smk"
        # Optional minisplice splice-site scoring (improves minimap2 junction detection)
        if config.get('use_minisplice', False):
            print("  ✓ minisplice splice-site scoring for IsoSeq alignment")
            include: "rules/preprocessing/run_minisplice.smk"

    # Include VARUS auto-download rules
    if GLOBAL_DATA_TYPES['has_varus']:
        include: "rules/preprocessing/run_varus.smk"

    # Include BAM sorting rules (only for pre-existing BAM files)
    if GLOBAL_DATA_TYPES['has_bam']:
        include: "rules/genemark/check_bam_sorted.smk"

    # Include IsoSeq BAM sorting/merging rules (for pre-aligned BAM or minimap2 output)
    if GLOBAL_DATA_TYPES['has_isoseq_bam'] or GLOBAL_DATA_TYPES['has_isoseq_fastq']:
        include: "rules/preprocessing/check_isoseq_bam.smk"

    # Include RNA-Seq hints and GeneMark-ET rules (for short-read RNA-Seq evidence)
    if GLOBAL_DATA_TYPES['has_bam'] or GLOBAL_DATA_TYPES['has_varus'] or GLOBAL_DATA_TYPES['has_sra'] or GLOBAL_DATA_TYPES['has_fastq']:
        include: "rules/genemark/bam2hints.smk"
        include: "rules/genemark/join_hints.smk"
        include: "rules/genemark/filter_introns.smk"
        include: "rules/genemark/run_genemark_et.smk"

    # Automatic mode fallback (ETP -> EP -> ES, ET -> ES): samples whose mode is
    # decided at run time need the rules of the modes they can fall back to.
    AUTO_MODE_FALLBACK = config['auto_mode_fallback'] and bool(_MODES & {'etp', 'et', 'ep'})

    # Include GeneMark-ES (needed for EP mode seeding, ES mode, and as the last
    # fallback of ET and EP samples)
    HAS_ES = any(get_braker_mode(s) == 'es' for s in SAMPLES)
    if GLOBAL_DATA_TYPES['has_proteins'] or HAS_ES or (AUTO_MODE_FALLBACK and 'et' in _MODES):
        include: "rules/genemark/run_genemark_es.smk"

    # Include EP mode rules (protein-only evidence)
    if GLOBAL_DATA_TYPES['has_proteins']:
        include: "rules/genemark/run_prothint.smk"
        include: "rules/genemark/prepare_genemark_hints_ep.smk"
        include: "rules/genemark/run_genemark_ep.smk"
        include: "rules/genemark/run_prothint_iter2.smk"

    # Include ETP mode rules (RNA-Seq + proteins combined, also used for IsoSeq and dual mode)
    HAS_ETP = any(get_braker_mode(s) in ('etp', 'isoseq', 'dual') for s in SAMPLES)
    if HAS_ETP:
        include: "rules/genemark/run_genemark_etp.smk"

    # Dual mode (IsoSeq + short-read RNA-Seq + proteins): one combined GeneMark-ETP run
    HAS_DUAL = any(get_braker_mode(s) == 'dual' for s in SAMPLES)
    if HAS_DUAL:
        include: "rules/genemark/run_genemark_etp_isoseq.smk"

    # Evidence checks of the automatic mode fallback (checkpoints)
    if AUTO_MODE_FALLBACK:
        include: "rules/genemark/check_evidence.smk"
        # decision files of an earlier call are only valid for the evidence they
        # were made from (reset_stale_mode_decisions in rules/common.smk)
        for _fallback_sample in SAMPLES:
            reset_stale_mode_decisions(_fallback_sample)

    # GeneMark filtering (always needed, uses mode-dependent input functions)
    include: "rules/genemark/filter_genemark.smk"

    # Include AUGUSTUS training rules (always needed)
    include: "rules/augustus_training/copy_augustus_config.smk"
    include: "rules/augustus_training/create_new_species.smk"
    include: "rules/augustus_training/convert_to_genbank.smk"
    include: "rules/augustus_training/split_training_set.smk"
    include: "rules/augustus_training/train_augustus.smk"
    include: "rules/augustus_training/optimize_augustus.smk"

    include: "rules/postprocessing/redundancy_removal.smk"
    include: "rules/augustus_training/filter_genes_etraining.smk"
    include: "rules/augustus_training/downsample_training_genes.smk"
    include: "rules/augustus_training/compute_flanking_region.smk"

    # Include AUGUSTUS prediction rules
    include: "rules/postprocessing/merge_hints.smk"
    include: "rules/augustus_predict/run_augustus_hints.smk"
    include: "rules/postprocessing/fix_in_frame_stop_codons.smk"

    # Include AUGUSTUS iteration 2 for EP mode (ProtHint refinement); ETP samples
    # can fall back to EP mode
    HAS_EP = any(get_braker_mode(s) == 'ep' for s in SAMPLES)
    if HAS_EP or (AUTO_MODE_FALLBACK and 'etp' in _MODES):
        include: "rules/augustus_predict/run_augustus_hints_iter2.smk"

    # TSEBRA merging (always included, mode-aware per sample)
    include: "rules/postprocessing/run_tsebra.smk"

    # best_by_compleasm: BUSCO-driven gene rescue step (enabled by default).
    # Always included so the DAG can flow braker.tsebra.raw.gtf -> braker.tsebra.gtf;
    # when run_best_by_compleasm = 0 the rule just copies the file through.
    include: "rules/postprocessing/best_by_compleasm.smk"

    # HC gene extraction (for ETP and IsoSeq mode samples)
    if HAS_ETP:
        include: "rules/postprocessing/extract_hc_training_genes.smk"

    # Rescue multi-exon genes where both AUGUSTUS and GeneMark agree on the CDS
    # intron chain but TSEBRA dropped them (all introns must be hint-supported).
    include: "rules/postprocessing/both_agree_rescue.smk"

    include: "rules/postprocessing/filter_stop_codons.smk"
    include: "rules/postprocessing/normalize_cds.smk"
    include: "rules/postprocessing/postprocess_augustus.smk"

    # Include UTR decoration rules (for any mode with transcript evidence)
    HAS_TRANSCRIPTS = GLOBAL_DATA_TYPES['has_bam'] or GLOBAL_DATA_TYPES['has_fastq'] or GLOBAL_DATA_TYPES['has_sra'] or GLOBAL_DATA_TYPES['has_varus'] or GLOBAL_DATA_TYPES['has_isoseq']
    if HAS_TRANSCRIPTS:
        include: "rules/postprocessing/add_utr.smk"

    # Include GFF3 conversion
    include: "rules/postprocessing/convert_to_gff3.smk"
    # GFF3 for ENA submission (only samples with ena_locus_tag_prefix)
    include: "rules/postprocessing/export_ena_gff3.smk"

    # Include QC rules
    include: "rules/quality_control/run_compleasm.smk"
    include: "rules/quality_control/gene_support.smk"
    include: "rules/quality_control/eval_test_set_accuracy.smk"

    # BUSCO is the slow QC step (full pipeline including HMMER searches against the
    # lineage dataset). Skip it via skip_busco = 1 in config.ini for fast iteration.
    if not config.get('skip_busco', False):
        include: "rules/quality_control/run_busco.smk"

    # Include OMArk rules (optional, requires LUCA.h5 database)
    RUN_OMARK = config_parser.getboolean('PARAMS', 'run_omark', fallback=False)
    if RUN_OMARK:
        include: "rules/quality_control/run_omark.smk"

    # Include evaluation rules (optional, requires reference annotation)
    if GLOBAL_DATA_TYPES['has_reference_gtf']:
        include: "rules/quality_control/run_gffcompare.smk"

    # Include preprocessing rules
    include: "rules/preprocessing/prepare_genome.smk"

    # Include protein merge rule (for multiple protein files)
    if GLOBAL_DATA_TYPES['has_proteins']:
        include: "rules/preprocessing/merge_proteins.smk"

    # Include masking rules (conditional)
    if GLOBAL_DATA_TYPES['needs_masking']:
        if config['masking_tool'] == 'red':
            include: "rules/preprocessing/run_red_masking.smk"
        else:
            include: "rules/preprocessing/run_masking.smk"

    # Include ncRNA rules (optional). When run_ncrna=1 the pipeline annotates:
    #   - rRNA via pybarrnap (always part of run_ncrna)
    #   - tRNA via tRNAscan-SE
    #   - snoRNA, snRNA, miRNA, ribozymes etc. via Infernal/cmscan against Rfam
    #   - lncRNA via FEELnc (only when transcript evidence is available)
    # All ncRNA predictions are merged into braker_with_ncRNA.gff3.
    RUN_NCRNA = config.get('run_ncrna', False)

    if RUN_NCRNA:
        include: "rules/ncrna/run_barrnap.smk"
        include: "rules/ncrna/run_trnascan.smk"
        include: "rules/ncrna/run_infernal.smk"
        if HAS_TRANSCRIPTS:
            include: "rules/ncrna/run_feelnc.smk"

    # Include FANTASIA-Lite functional annotation rules (optional, GPU or CPU).
    # This is the most fragile component of BRAKER4. [fantasia] device = gpu
    # (default) needs an NVIDIA GPU (validated on A100); device = cpu runs without
    # one. See README "run_fantasia" section.
    if config.get('run_fantasia', False):
        print("  ✓ FANTASIA-Lite functional annotation (GPU or CPU)")
        include: "rules/postprocessing/run_fantasia.smk"

    # Include results collection rule
    include: "rules/postprocessing/collect_results.smk"

# ============================================================================
# Target Rule
# ============================================================================

def get_final_outputs():
    """
    Determine final outputs based on sample configurations.

    The collect_results rule gathers all important output files into
    output/{sample}/results/ and removes intermediate files. Its inputs
    are determined dynamically by _get_collect_inputs() in collect_results.smk.
    """
    outputs = []
    for sample in SAMPLES:
        if ADDON:
            # add-on mode: results/.done of the finished run is an input
            outputs.append(f"output/{sample}/results/.addon_done")
        else:
            outputs.append(f"output/{sample}/results/.done")
    return outputs

rule all:
    input:
        get_final_outputs()
    default_target: True

# ============================================================================
# Wildcard Constraints
# ============================================================================

wildcard_constraints:
    sample="|".join(SAMPLES)

# ============================================================================
# Workflow Summary
# ============================================================================

print("\nTarget outputs:")
for output in get_final_outputs():
    print(f"  → {output}")
print(f"\n{'='*70}\n")

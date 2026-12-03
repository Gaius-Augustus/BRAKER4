#!/bin/bash
# Per-scenario overrides for scenario_22_etp_sra_rustar: scenario_11_etp_sra
# with rustar instead of HISAT2 (#115). Covers the SRA branch of rustar_align
# and the XS tag path into GeneMark-ETP. Compare its intron hints and gene
# counts with scenario 11. Started by hand, not part of run_all_tests.sh.

export BRAKER4_RNASEQ_ALIGNER=rustar

# Image before it is on the registry: export BRAKER4_RUSTAR_IMAGE=/abs/path/rustar.sif
# (a path the compute nodes can read) before calling run_test.sh.

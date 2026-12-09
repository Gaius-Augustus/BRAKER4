"""
FEELnc and genomes with IUPAC codes (rules/ncrna/run_feelnc.smk).

fasta_ushuffle, which FEELnc_codpot.pl --mode=shuffle runs on the BRAKER
mRNAs, accepts A, C, G, T and N only and stops on IUPAC codes (the
A. thaliana TAIR10 assembly has a few). run_feelnc gives FEELnc_codpot.pl a
copy of the genome with every other letter as N when the genome has any.
These tests run the shell lines of the rule (Snakemake's doubled braces
undone) with the host awk.
"""

import os
import re
import subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RULE = os.path.join(ROOT, "rules", "ncrna", "run_feelnc.smk")


def _genome_block():
    text = open(RULE).read()
    start = text.index("CODPOT_GENOME=$GENOME_ABS")
    end = text.index("FEELnc_codpot.pl \\", start)
    return text[start:end].replace("{{", "{").replace("}}", "}")


def _run(tmp_path, fasta):
    genome = tmp_path / "genome.fa"
    genome.write_bytes(fasta.encode())
    log = tmp_path / "feelnc.log"
    script = ("set -euo pipefail\n"
              f'GENOME_ABS="{genome}"\nLOG_ABS="{log}"\n'
              + _genome_block()
              + 'echo "$CODPOT_GENOME"\n')
    res = subprocess.run(["bash", "-c", script], cwd=tmp_path,
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    log_text = log.read_text() if log.exists() else ""
    return res.stdout.strip(), log_text


def test_clean_genome_is_used_as_it_is(tmp_path):
    used, log = _run(tmp_path, ">chr1 desc\nACGTNacgtn\nACGT\n>chr2\nnnnnACGT\n")
    assert used == str(tmp_path / "genome.fa")
    assert not (tmp_path / "genome_acgtn.fa").exists()
    assert log == ""


def test_iupac_codes_become_n_in_a_copy(tmp_path):
    fasta = ">chr1 desc\nACGTRYacgtry\nKMSWBDHV\n>chr2\nacgtu-*N\n"
    used, log = _run(tmp_path, fasta)
    copy = tmp_path / "genome_acgtn.fa"
    assert used == str(copy)
    assert copy.read_text() == ">chr1 desc\nACGTNNacgtNN\nNNNNNNNN\n>chr2\nacgtNNNN\n"
    # the genome itself is not changed
    assert (tmp_path / "genome.fa").read_text() == fasta
    assert "Genome has 15 letter(s) other than A, C, G, T, N" in log


def test_copy_keeps_line_lengths_and_drops_carriage_returns(tmp_path):
    used, log = _run(tmp_path, ">chr1\r\nACGTR\r\nacgt\r\n")
    copy = tmp_path / "genome_acgtn.fa"
    assert used == str(copy)
    assert copy.read_bytes() == b">chr1\r\nACGTN\nacgt\n"
    assert "Genome has 1 letter(s)" in log


def test_genome_with_only_carriage_returns_is_not_copied(tmp_path):
    used, _ = _run(tmp_path, ">chr1\r\nACGT\r\n")
    assert used == str(tmp_path / "genome.fa")


def test_codpot_reads_the_copy_and_the_copy_is_removed():
    text = open(RULE).read()
    call = text[text.index("FEELnc_codpot.pl \\"):]
    call = call[:call.index('>> "$LOG_ABS" 2>&1')]
    assert "-g $CODPOT_GENOME" in call
    assert "rm -f genome_acgtn.fa genome_acgtn.fa.index" in text
    # scratch space for the copy: 10 GB plus the size of the genome
    assert re.search(r'scratch_dir outDir "feelnc_\{wildcards.sample\}" '
                     r'"\{params.tmp_root\}" \{params.need_gb\}', text)
    assert "need_gb=_feelnc_scratch_gb" in text

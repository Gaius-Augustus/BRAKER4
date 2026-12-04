"""
Tests for rustar as the short-read aligner ([PARAMS] rnaseq_aligner =
rustar, #115): index parameters (scripts/rustar_index_params.sh), config
parsing in the Snakefile, the mode fingerprint, the version line recorded
by rule rustar_align, the methods text of the report, and the command
options the rule must pass.

The Snakefile and .smk files cannot be imported; the pieces under test are
cut out as text and exec'd or run with bash. Synthetic data only.
"""

import configparser
import os
import re
import subprocess
import sys

import pandas as pd
import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
PARAMS_SH = os.path.join(ROOT, "scripts", "rustar_index_params.sh")
SNAKEFILE = os.path.join(ROOT, "Snakefile")
COMMON = os.path.join(ROOT, "rules", "common.smk")
RULES = os.path.join(ROOT, "rules", "preprocessing", "rustar_align.smk")

sys.path.insert(0, os.path.join(ROOT, "scripts"))
import generate_report as gr  # noqa: E402


# ------------------------------------------------------------ index parameters

def index_params(tmp_path, lengths):
    fa = tmp_path / "g.fa"
    with open(fa, "w") as fh:
        for i, n in enumerate(lengths):
            fh.write(f">seq{i} description\n")
            for start in range(0, n, 80):
                fh.write("A" * min(80, n - start) + "\n")
    out = subprocess.run(["bash", PARAMS_SH, str(fa)], capture_output=True, text=True, check=True)
    return [int(x) for x in out.stdout.split()]


def test_index_params_test_genome_size(tmp_path):
    # 1 Mb in 8 sequences, as test_data/genome.fa: SAindexNbases 8
    glen, nseq, sa, cb, ram = index_params(tmp_path, [125_000] * 8)
    assert (glen, nseq, sa) == (1_000_000, 8, 8)
    assert cb == 16  # log2(125000) = 16.9
    assert ram == 1_000_000 * 10 // 1048576 + 1024


def test_index_params_ostreococcus_size(tmp_path):
    # 13 Mb in 22 sequences, as O. tauri: SAindexNbases 10, ChrBinNbits capped at 18
    glen, nseq, sa, cb, _ = index_params(tmp_path, [592_398] * 22)
    assert nseq == 22 and sa == 10 and cb == 18


def test_index_params_larger_genome_and_cap(tmp_path):
    # 20 Mb on one long line: log2(2e7)/2 - 1 = 11.1 -> 11
    fa = tmp_path / "big.fa"
    fa.write_text(">chr1\n" + "A" * 20_000_000 + "\n")
    out = subprocess.run(["bash", PARAMS_SH, str(fa)], capture_output=True, text=True, check=True)
    glen, _, sa, cb, _ = (int(x) for x in out.stdout.split())
    assert (glen, sa, cb) == (20_000_000, 11, 18)
    # genomes above 2^30 bases (14) are too large for a unit test: the caps
    text = open(PARAMS_SH).read()
    assert "if (sa > 14) sa = 14" in text and "if (cb > 18) cb = 18" in text


def test_index_params_many_small_scaffolds(tmp_path):
    # mean scaffold length below 100: ChrBinNbits from 100 (log2 = 6)
    _, nseq, _, cb, _ = index_params(tmp_path, [50] * 40)
    assert nseq == 40 and cb == 6


def test_index_params_empty_genome_fails(tmp_path):
    fa = tmp_path / "empty.fa"
    fa.write_text("")
    r = subprocess.run(["bash", PARAMS_SH, str(fa)], capture_output=True, text=True)
    assert r.returncode != 0 and "no sequences" in r.stderr


# ------------------------------------------------------------ config parsing

def _parse_block():
    text = open(SNAKEFILE).read()
    start = text.index("config['rnaseq_aligner'] = config_parser.get(")
    end = text.index("config['use_minisplice']", start)
    return text[start:end]


def parse_aligner(value):
    cp = configparser.ConfigParser()
    cp.add_section("PARAMS")
    if value is not None:
        cp.set("PARAMS", "rnaseq_aligner", value)
    ns = {"config_parser": cp, "config": {}}
    exec(_parse_block(), ns)
    return ns["config"]["rnaseq_aligner"]


@pytest.mark.parametrize("value,expected", [
    (None, "hisat2"), ("", "hisat2"), ("hisat2", "hisat2"),
    ("rustar", "rustar"), (" RuSTAR ", "rustar")])
def test_config_values(value, expected):
    assert parse_aligner(value) == expected


@pytest.mark.parametrize("value", ["star", "rustar-aligner", "bwa"])
def test_config_refuses_unknown_aligner(value):
    with pytest.raises(ValueError, match="rnaseq_aligner"):
        parse_aligner(value)


def test_env_override_and_container_default():
    text = open(SNAKEFILE).read()
    assert re.search(r"'BRAKER4_RNASEQ_ALIGNER':\s*\('PARAMS', 'rnaseq_aligner'\)", text)
    snakefile_default = re.search(r"'rustar_image':\s*'([^']+)'", text).group(1)
    common_default = re.search(r'RUSTAR_CONTAINER = config.get\("rustar_image", "([^"]+)"\)',
                               open(COMMON).read()).group(1)
    assert snakefile_default == common_default
    # a fixed tag, never a moving one
    assert not snakefile_default.endswith((":latest", ":dev")) and ":" in snakefile_default


# ------------------------------------------------------------ fingerprint

def _fingerprint_ns(config):
    text = open(COMMON).read()
    consts = text[text.index("_MODE_FINGERPRINT_KEYS = ("):text.index("_MODE_MARKER_FILES")]
    start = text.index("def mode_evidence_fingerprint(")
    end = text.index("\ndef ", start + 1)
    ns = {"pd": pd, "os": os, "config": config,
          "samples_df": pd.DataFrame([{"sample_name": "s", "genome": "g.fa",
                                       "sra_ids": "SRR1"}])}
    exec(consts + "\n" + text[start:end], ns)
    return ns["mode_evidence_fingerprint"]("s")


def test_fingerprint_unchanged_at_default():
    assert _fingerprint_ns({}) == _fingerprint_ns({"rnaseq_aligner": "hisat2"})
    assert "rnaseq_aligner" not in _fingerprint_ns({"rnaseq_aligner": "hisat2"})


def test_fingerprint_changes_with_rustar():
    fp = _fingerprint_ns({"rnaseq_aligner": "rustar"})
    assert fp != _fingerprint_ns({})
    assert "config\trnaseq_aligner\trustar" in fp


# ------------------------------------------------------------ version line

def _version_awk():
    text = open(RULES).read()
    m = re.search(r"RUSTAR_VER=\$\(rustar-aligner --version 2>&1 \| awk '(.+?)'\)", text)
    # Snakemake shell template: doubled braces become single ones
    return m.group(1).replace("{{", "{").replace("}}", "}")


@pytest.mark.parametrize("version_output,expected", [
    ("rustar-aligner 0.2.0\n32fbbc1 - linux/x86-64 (baseline) - built 2026-10-29T07:08:14Z\n",
     "0.2.0 (32fbbc1)"),
    ("rustar-aligner 0.3.1\n", "0.3.1"),
    ("", "unknown"),
])
def test_recorded_version(version_output, expected):
    out = subprocess.run(["awk", _version_awk()], input=version_output,
                         capture_output=True, text=True, check=True)
    assert out.stdout.strip() == expected


# ------------------------------------------------------------ rule command

def _rule(name):
    text = open(RULES).read()
    start = text.index(f"rule {name}:")
    nxt = re.search(r"^rule \w+:", text[start + 1:], re.M)
    return text[start:start + 1 + nxt.start()] if nxt else text[start:]


def test_align_options():
    rule = _rule("rustar_align")
    for opt in ("--twopassMode Basic", "--outSAMtype BAM SortedByCoordinate",
                "--outSAMstrandField intronMotif", "--limitBAMsortRAM",
                '--outFileNamePrefix "$RUSTAR_TMP/"', "samtools index -c",
                "cite rustar", "cite star", "cite samtools", "RUSTAR_CONTAINER"):
        assert opt in rule, opt
    # options that rustar-aligner does not have make it exit at startup
    for bad in ("--outTmpDir", "--limitGenomeGenerateRAM", "--genomeLoad",
                "--sjdbFileChrStartEnd", "--readFilesCommand"):
        assert bad not in open(RULES).read(), bad


def test_sort_ram():
    text = open(RULES).read()
    start = text.index("def _rustar_sort_ram(")
    end = text.index("\nrule ", start)
    ns = {}
    exec(text[start:end], ns)
    from types import SimpleNamespace as R
    assert ns["_rustar_sort_ram"](None, R(mem_mb=0)) == 4 * 1024 ** 3
    assert ns["_rustar_sort_ram"](None, R(mem_mb=2000)) == 1024 ** 3
    assert ns["_rustar_sort_ram"](None, R(mem_mb=120000)) == 120000 * 1024 ** 2 // 4


def test_snakefile_includes_one_aligner():
    text = open(SNAKEFILE).read()
    # the includes sit in the else branch of the add-on switch (if ADDON: ... else:)
    block = text[text.index("if config['rnaseq_aligner'] == 'rustar':\n            include:"):]
    block = block[:block.index("\n\n")]
    assert 'include: "rules/preprocessing/rustar_align.smk"' in block
    assert 'include: "rules/preprocessing/hisat2_align.smk"' in block


# ------------------------------------------------------------ report text

def test_report_rustar_from_versions(tmp_path):
    (tmp_path / "software_versions.tsv").write_text(
        "rustar-aligner\t0.2.0 (32fbbc1)\nSAMtools\t1.21\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "rustar-aligner 0.2.0 (32fbbc1)" in t
    assert "Dobin et al., 2013" in t and "two-pass" in t and "intronMotif" in t
    assert "HISAT2 (Kim et al., 2019)" not in t


def test_report_rustar_from_dir_only(tmp_path):
    (tmp_path / "rustar_aligned").mkdir()
    (tmp_path / "bam_sorted").mkdir()
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "aligned to the genome using rustar-aligner (" in t
    # the pre-aligned BAM sentence is only for runs without an aligner
    assert "Pre-aligned RNA-Seq BAM files" not in t


def test_report_hisat2_unchanged(tmp_path):
    (tmp_path / "software_versions.tsv").write_text("HISAT2\t2.2.1\nSAMtools\t1.21\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "HISAT2 (Kim et al., 2019)" in t and "rustar" not in t


# ------------------------------------------------------------ citations

@pytest.mark.parametrize("key,needle", [
    ("star", "doi:10.1093/bioinformatics/bts635"),
    ("rustar", "https://github.com/scverse/rustar-aligner")])
def test_citations(tmp_path, key, needle):
    sh = os.path.join(ROOT, "scripts", "report_citations.sh")
    subprocess.run(["bash", "-c", f'source "{sh}"; cite {key} "{tmp_path}"'], check=True)
    assert needle in (tmp_path / "report_citations.txt").read_text()
    assert f"{{{key}," in (tmp_path / "report_citations.bib").read_text()

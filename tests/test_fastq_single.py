"""
Tests for single-end FASTQ libraries (samples.csv column fastq_single, #72)
and the soft-masked genome note (#101) in rules/common.smk: data types, IDs,
BAM paths (HISAT2 and rustar), mode, validation, mode fingerprint, genome_lowercase_fraction and
warn_if_genome_looks_masked.

.smk files cannot be imported. The functions are cut out as text (a top-level
`def name` up to the next top-level statement) and exec'd with a fake
`config` and `samples_df`, as in test_varus_fastq_helpers.py. Synthetic data
only.
"""

import gzip
import os
import re
import types

import pandas as pd
import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
COMMON = os.path.join(ROOT, "rules", "common.smk")

FUNCS = ["detect_data_types", "get_braker_mode", "get_ena_settings",
         "validate_samples", "get_bam_files", "get_bam_ids", "get_sra_ids",
         "get_fastq_pairs", "get_fastq_ids", "get_fastq_r1", "get_fastq_r2",
         "get_fastq_single_files", "get_fastq_single_ids", "get_fastq_single",
         "aligned_bam", "get_varus_fastq_pairs", "get_varus_ids",
         "get_all_rnaseq_ids", "get_rnaseq_bam", "mode_evidence_fingerprint",
         "genome_lowercase_fraction", "warn_if_genome_looks_masked"]


def _cut(path, names):
    lines = open(path).read().split("\n")
    out = []
    i = 0
    while i < len(lines):
        m = re.match(r"def (\w+)\(", lines[i])
        if m and m.group(1) in names:
            out.append(lines[i])
            i += 1
            while i < len(lines) and (lines[i] == "" or lines[i][0] in " \t)"
                                      or lines[i].startswith("#")):
                out.append(lines[i])
                i += 1
            continue
        i += 1
    return "\n".join(out)


def _constants():
    text = open(COMMON).read()
    return text[text.index("_MODE_FINGERPRINT_KEYS = ("):text.index("_MODE_MARKER_FILES")]


def load(rows, config=None, main=True):
    from pathlib import Path
    ns = {"pd": pd, "os": os, "re": re, "Path": Path,
          "samples_df": pd.DataFrame(rows),
          "config": {} if config is None else config,
          "workflow": types.SimpleNamespace(is_main_process=main)}
    exec(compile(_constants() + "\n" + _cut(COMMON, FUNCS), COMMON, "exec"), ns)
    return ns


def row(**kw):
    base = {"sample_name": "s", "genome": "g.fa", "busco_lineage": "x_odb12"}
    base.update(kw)
    return base


PE = {"fastq_r1": "pe_R1.fq.gz", "fastq_r2": "pe_R2.fq.gz"}
PROT = {"protein_fasta": "p.fa"}


# ------------------------------------------------------------ data types, mode

def test_single_only_is_et():
    ns = load([row(fastq_single="se1.fastq.gz:dir/se2.fq")])
    t = ns["detect_data_types"]("s")
    assert t["has_fastq"] and t["has_fastq_single"]
    assert ns["get_braker_mode"]("s") == "et"
    assert ns["get_fastq_ids"]("s") == ["se1", "se2"]
    assert ns["get_all_rnaseq_ids"]("s") == ["se1", "se2"]
    assert ns["get_fastq_single"]("s", "se2") == "dir/se2.fq"


def test_single_with_proteins_is_etp():
    ns = load([row(fastq_single="se.fq.gz", **PROT)])
    assert ns["get_braker_mode"]("s") == "etp"


def test_mixed_pe_and_se():
    ns = load([row(fastq_single="se.fq.gz", **PE, **PROT)])
    assert ns["get_fastq_ids"]("s") == ["pe", "se"]
    assert ns["get_fastq_pairs"]("s") == [("pe_R1.fq.gz", "pe_R2.fq.gz")]
    assert ns["get_fastq_r1"]("s", "pe") == "pe_R1.fq.gz"


def test_no_column_unchanged():
    ns = load([row(**PE)])
    t = ns["detect_data_types"]("s")
    assert t["has_fastq"] and not t["has_fastq_single"]
    assert ns["get_fastq_ids"]("s") == ["pe"]
    assert ns["get_fastq_single_ids"]("s") == []


def test_empty_cell_is_no_single():
    ns = load([row(fastq_single=None, **PE)])
    assert not ns["detect_data_types"]("s")["has_fastq_single"]


# ------------------------------------------------------------ BAM paths

def test_bam_paths():
    ns = load([row(fastq_single="se.fq.gz", sra_ids="SRR1", **PE)])
    assert ns["aligned_bam"]("s", "se") == "output/s/hisat2_aligned_se/se.sorted.bam"
    assert ns["aligned_bam"]("s", "pe") == "output/s/hisat2_aligned/pe.sorted.bam"
    assert ns["aligned_bam"]("s", "SRR1") == "output/s/hisat2_aligned/SRR1.sorted.bam"
    w = types.SimpleNamespace(sample="s", bam_id="se")
    assert ns["get_rnaseq_bam"](w) == {
        "bam": "output/s/hisat2_aligned_se/se.sorted.bam",
        "csi": "output/s/hisat2_aligned_se/se.sorted.bam.csi"}
    w = types.SimpleNamespace(sample="s", bam_id="pe")
    assert ns["get_rnaseq_bam"](w)["csi"] == "output/s/hisat2_aligned/pe.sorted.bam.csi"


def test_bam_paths_rustar():
    # rnaseq_aligner = rustar (#115): one directory for all libraries
    ns = load([row(fastq_single="se.fq.gz", sra_ids="SRR1", **PE)],
              {"rnaseq_aligner": "rustar"})
    for lib in ("se", "pe", "SRR1"):
        assert ns["aligned_bam"]("s", lib) == f"output/s/rustar_aligned/{lib}.sorted.bam"
    w = types.SimpleNamespace(sample="s", bam_id="se")
    assert ns["get_rnaseq_bam"](w) == {
        "bam": "output/s/rustar_aligned/se.sorted.bam",
        "csi": "output/s/rustar_aligned/se.sorted.bam.csi"}


def test_bam_paths_hisat2_explicit_same_as_default():
    rows = [row(fastq_single="se.fq.gz", sra_ids="SRR1", **PE)]
    default = load(rows)
    explicit = load(rows, {"rnaseq_aligner": "hisat2"})
    for lib in ("se", "pe", "SRR1"):
        assert default["aligned_bam"]("s", lib) == explicit["aligned_bam"]("s", lib)


# ------------------------------------------------------------ duplicate IDs

def test_duplicate_single_ids_error():
    ns = load([row(fastq_single="a/lib.fq.gz:b/lib.fastq")])
    with pytest.raises(ValueError, match="lib"):
        ns["get_fastq_ids"]("s")


def test_single_id_equal_to_pair_id_error():
    ns = load([row(fastq_single="pe.fq.gz", **PE)])
    with pytest.raises(ValueError, match="pe"):
        ns["get_fastq_ids"]("s")


def test_duplicate_pair_ids_error():
    ns = load([row(fastq_r1="x/lib_R1.fq.gz:y/lib_R1.fq.gz",
                   fastq_r2="x/lib_R2.fq.gz:y/lib_R2.fq.gz")])
    with pytest.raises(ValueError, match="lib"):
        ns["get_fastq_ids"]("s")


# ------------------------------------------------------------ varus_fastq

def test_varus_fastq_with_single_refused():
    ns = load([row(fastq_single="se.fq.gz", **PE)], {"varus_fastq": True})
    with pytest.raises(ValueError, match="fastq_single"):
        ns["validate_samples"]()


def test_varus_off_with_single_ok():
    load([row(fastq_single="se.fq", **PE)], {"varus_fastq": False})["validate_samples"]()


def test_single_counts_as_evidence(capsys):
    load([row(fastq_single="se.fq")])["validate_samples"]()
    assert "ES mode" not in capsys.readouterr().out


# ------------------------------------------------------------ fingerprint

def test_fingerprint_ignores_empty_new_column():
    old = load([row(**PE)])["mode_evidence_fingerprint"]("s")
    with_empty = load([row(fastq_single=None, **PE)])["mode_evidence_fingerprint"]("s")
    assert with_empty == old
    filled = load([row(fastq_single="se.fq", **PE)])["mode_evidence_fingerprint"]("s")
    assert filled != old and "fastq_single\tse.fq" in filled


# ------------------------------------------------------------ soft-masked genome

def write_fasta(path, seq, gz=False):
    text = ">chr1 some description\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)


def test_lowercase_fraction(tmp_path):
    ns = load([row()])
    f = tmp_path / "g.fa"
    write_fasta(f, "ACGT" * 30 + "acgt" * 10 + "NNNNnnnn")
    assert ns["genome_lowercase_fraction"](str(f)) == pytest.approx(0.25)
    gz = tmp_path / "g.fa.gz"
    write_fasta(gz, "acgt" * 10, gz=True)
    assert ns["genome_lowercase_fraction"](str(gz)) == 1.0
    assert ns["genome_lowercase_fraction"](str(tmp_path / "missing.fa")) is None
    write_fasta(f, "NNNN")
    assert ns["genome_lowercase_fraction"](str(f)) is None


def test_lowercase_fraction_stops_early(tmp_path):
    ns = load([row()])
    f = tmp_path / "g.fa"
    write_fasta(f, "A" * 600 + "a" * 600)
    assert ns["genome_lowercase_fraction"](str(f), max_bases=600) == 0.0


def test_note_for_masked_genome_without_genome_masked(tmp_path, capsys):
    f = tmp_path / "g.fa"
    write_fasta(f, "ACGT" * 50 + "acgt" * 50)
    load([row(genome=str(f))])["warn_if_genome_looks_masked"]()
    err = capsys.readouterr().err
    assert "NOTE: s: 50%" in err and "genome_masked" in err


def test_no_note_when_unmasked_or_masked_column_set(tmp_path, capsys):
    plain = tmp_path / "plain.fa"
    write_fasta(plain, "ACGT" * 100)
    masked = tmp_path / "masked.fa"
    write_fasta(masked, "acgt" * 100)
    load([row(sample_name="a", genome=str(plain)),
          row(sample_name="b", genome=str(masked), genome_masked=str(masked))]
         )["warn_if_genome_looks_masked"]()
    assert "NOTE" not in capsys.readouterr().err


def test_no_note_in_job_process(tmp_path, capsys):
    f = tmp_path / "g.fa"
    write_fasta(f, "acgt" * 100)
    load([row(genome=str(f))], main=False)["warn_if_genome_looks_masked"]()
    assert capsys.readouterr().err == ""

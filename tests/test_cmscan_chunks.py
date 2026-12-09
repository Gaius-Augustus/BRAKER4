"""
Tests for the chunked Infernal cmscan search (scripts/cmscan_chunks.py and
rules/ncrna/run_infernal.smk).

cmscan runs as one job per chunk of whole sequences; the chunk tables are
merged into output/<sample>/ncrna/infernal.tblout. The number of chunks comes
from the size of the genome file (cmscan_chunk_size, cmscan_max_chunks).
"""

import os
import re
import subprocess
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPT = os.path.join(ROOT, "scripts", "cmscan_chunks.py")
RULES = os.path.join(ROOT, "rules", "ncrna", "run_infernal.smk")
SNAKEFILE = os.path.join(ROOT, "Snakefile")

sys.path.insert(0, os.path.join(ROOT, "scripts"))
import cmscan_chunks as cc  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from test_addon_mode import _finished_run, _snakemake  # noqa: E402


# ------------------------------------------------------------------ plan

def test_assign_chunks_balances_longest_first():
    lengths = [("a", 100), ("b", 60), ("c", 50), ("d", 40), ("e", 10)]
    got = cc.assign_chunks(lengths, 2)
    assert got == {"a": 0, "b": 1, "c": 1, "d": 0, "e": 1}
    sizes = [sum(l for n, l in lengths if got[n] == k) for k in range(2)]
    assert sizes == [140, 120]


def test_assign_chunks_one_chunk_and_more_chunks_than_sequences():
    lengths = [("a", 5), ("b", 7)]
    assert cc.assign_chunks(lengths, 1) == {"a": 0, "b": 0}
    # longest first: b to chunk 0, a to chunk 1, chunks 2 and 3 stay empty
    assert cc.assign_chunks(lengths, 4) == {"b": 0, "a": 1}
    with pytest.raises(ValueError):
        cc.assign_chunks(lengths, 0)


def test_read_lengths_takes_the_name_up_to_whitespace(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1 some description\nACGT\nAC\n>chr2\tx\n\nAAAAAAAA\n>chr3\n")
    assert cc.read_lengths(str(fa)) == [("chr1", 6), ("chr2", 8), ("chr3", 0)]


def _plan(tmp_path, fasta, chunks, chunk_size=0):
    fa = tmp_path / "g.fa"
    fa.write_text(fasta)
    out = tmp_path / "chunks.tsv"
    res = subprocess.run([sys.executable, SCRIPT, "plan", "--genome", str(fa),
                          "--chunks", str(chunks), "--chunk-size", str(chunk_size),
                          "-o", str(out)], capture_output=True, text=True)
    return res, out


def test_plan_lists_every_sequence_once_in_genome_order(tmp_path):
    fasta = "".join(f">s{i}\n{'A' * (10 * i)}\n" for i in range(1, 8))
    res, out = _plan(tmp_path, fasta, 3)
    assert res.returncode == 0, res.stderr
    rows = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    assert [r[0] for r in rows] == [f"s{i}" for i in range(1, 8)]
    assert {int(r[2]) for r in rows} == {0, 1, 2}
    # chunk 0 always holds the longest sequence (the version line is written there)
    assert dict((r[0], int(r[2])) for r in rows)["s7"] == 0
    assert "3 chunk(s)" in res.stderr


def test_plan_warns_about_a_sequence_longer_than_four_chunks(tmp_path):
    res, _ = _plan(tmp_path, ">big\n" + "A" * 50 + "\n>small\nAC\n", 2, chunk_size=10)
    assert res.returncode == 0
    assert "[WARNING] big alone has 50 bp" in res.stderr
    res, _ = _plan(tmp_path, ">big\n" + "A" * 40 + "\n", 1, chunk_size=10)
    assert "[WARNING]" not in res.stderr


def test_plan_refuses_duplicate_names(tmp_path):
    res, _ = _plan(tmp_path, ">a\nAC\n>a desc\nGT\n", 2)
    assert res.returncode != 0
    assert "duplicate sequence names" in res.stderr


def test_plan_reports_empty_chunks(tmp_path):
    res, out = _plan(tmp_path, ">a\nAC\n>b\nGT\n", 5)
    assert res.returncode == 0
    assert "3 chunk(s) without sequences" in res.stderr


# ------------------------------------------------------------------ merge

HEAD = ("#idx target name          accession query name ...\n"
        "#--- -------------------- --------- ---------- ...\n")


def _tail(query_file):
    return ("#\n# Program:         cmscan\n"
            f"# Query file:      {query_file}\n# [ok]\n")


def _hit(idx, family, seq):
    # the 27 fields of --fmt 2 (Infernal 1.1.3), query name in field 4
    return (f"{idx}    {family:<20} RF00005   {seq:<20} -         CL00001    cm        1"
            f"       71   100   171      +    no    1 0.60   0.0   48.7   4.5e-07  !   *"
            f"       -      -      -      -      -      - {family}\n")


def test_merge_orders_hits_by_genome_order(tmp_path):
    plan = tmp_path / "chunks.tsv"
    plan.write_text("#sequence\tlength\tchunk\nX1\t10\t1\nX2\t10\t0\nX3\t10\t1\nX4\t10\t2\n")
    t0 = tmp_path / "chunk_0.tblout"
    t0.write_text(HEAD + _hit(1, "tRNA", "X2") + _hit(2, "U2", "X2") + _tail("chunk_0.fa"))
    t1 = tmp_path / "chunk_1.tblout"
    t1.write_text(HEAD + _hit(1, "snoR8a", "X3") + _hit(1, "tRNA", "X1") + _tail("chunk_1.fa"))
    t2 = tmp_path / "chunk_2.tblout"
    t2.write_text(HEAD + _tail("chunk_2.fa"))          # a chunk without hits
    t3 = tmp_path / "chunk_3.tblout"
    t3.write_text("# no sequences in chunk 3\n")       # a chunk without sequences
    out = tmp_path / "infernal.tblout"
    res = subprocess.run([sys.executable, SCRIPT, "merge", "--plan", str(plan),
                          "--genome", "genome.fa", "-o", str(out),
                          str(t3), str(t2), str(t1), str(t0)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    text = out.read_text()
    hits = [l for l in text.splitlines() if not l.startswith("#")]
    assert [(h.split()[3], h.split()[1]) for h in hits] == [
        ("X1", "tRNA"), ("X2", "tRNA"), ("X2", "U2"), ("X3", "snoR8a")]
    assert text.startswith(HEAD)
    assert text.count("# Program:") == 1
    assert "# Query file:      genome.fa  (searched in 4 chunk(s))" in text
    assert text.rstrip().endswith("# [ok]")
    assert "merged 4 hits of 4 chunk table(s)" in res.stderr


def test_merge_refuses_hits_on_unknown_sequences(tmp_path):
    plan = tmp_path / "chunks.tsv"
    plan.write_text("#sequence\tlength\tchunk\nX1\t10\t0\n")
    t0 = tmp_path / "chunk_0.tblout"
    t0.write_text(HEAD + _hit(1, "tRNA", "Y9") + _tail("c.fa"))
    res = subprocess.run([sys.executable, SCRIPT, "merge", "--plan", str(plan),
                          "--genome", "g.fa", "-o", str(tmp_path / "o"), str(t0)],
                         capture_output=True, text=True)
    assert res.returncode != 0
    assert "Y9" in res.stderr


# ------------------------------------------------------------- rule file

def test_rule_keeps_the_cmscan_options_and_one_version_line():
    text = open(RULES).read()
    for option in ("--cut_ga", "--rfam", "--nohmmonly", "--clanin", "--oclan", "--fmt 2"):
        assert option in text
    assert 'if [ "{wildcards.chunk}" = "0" ]; then' in text
    assert text.count('printf "Infernal') == 1


def test_snakefile_settings():
    text = open(SNAKEFILE).read()
    assert "'BRAKER4_CMSCAN_CHUNK_SIZE':              ('PARAMS', 'cmscan_chunk_size')" in text
    assert "'BRAKER4_CMSCAN_MAX_CHUNKS':              ('PARAMS', 'cmscan_max_chunks')" in text
    assert re.search(r"'cmscan_chunk_size', fallback=250000000", text)
    assert re.search(r"'cmscan_max_chunks', fallback=50", text)


# ------------------------------------------------------------- dry runs

def _job_counts(stdout):
    block = stdout[stdout.index("Job stats:"):]
    return {name: int(n) for name, n in re.findall(r"^([a-z_0-9]+)\s+(\d+)$", block, re.M)}


def _dry_run(tmp_path, **env):
    _finished_run(tmp_path)          # genome.fa: 200 bp, one sequence
    return _snakemake(tmp_path, "-n", BRAKER4_ADDON="1", BRAKER4_RUN_NCRNA="1", **env)


def test_small_genome_is_one_chunk(tmp_path):
    out = _dry_run(tmp_path)
    assert out.returncode == 0, (out.stdout + out.stderr)[-3000:]
    jobs = _job_counts(out.stdout)
    assert jobs["plan_cmscan_chunks"] == 1
    assert jobs["run_cmscan"] == 1
    assert jobs["merge_cmscan_chunks"] == 1
    assert "output/s1/ncrna/cmscan/chunk_0.tblout" in out.stdout


def test_chunk_count_from_genome_size(tmp_path):
    # genome.fa of _finished_run: 11 + 200 + 1 = 212 bytes -> ceil(212 / 50) = 5
    out = _dry_run(tmp_path, BRAKER4_CMSCAN_CHUNK_SIZE="50")
    assert out.returncode == 0, (out.stdout + out.stderr)[-3000:]
    assert _job_counts(out.stdout)["run_cmscan"] == 5
    for chunk in range(5):
        assert f"output/s1/ncrna/cmscan/chunk_{chunk}.tblout" in out.stdout


def test_chunk_count_is_capped(tmp_path):
    out = _dry_run(tmp_path, BRAKER4_CMSCAN_CHUNK_SIZE="10", BRAKER4_CMSCAN_MAX_CHUNKS="3")
    assert out.returncode == 0, (out.stdout + out.stderr)[-3000:]
    assert _job_counts(out.stdout)["run_cmscan"] == 3


def test_invalid_chunk_size_stops(tmp_path):
    out = _dry_run(tmp_path, BRAKER4_CMSCAN_CHUNK_SIZE="0")
    assert out.returncode != 0
    assert "cmscan_chunk_size must be a positive integer" in out.stdout + out.stderr

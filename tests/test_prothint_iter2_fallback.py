"""
Tests for the iteration-1 Spaln fallback of rule run_prothint_iter2.

ProtHint accepts --prevGeneSeeds only together with --prevSpalnGff (and
--geneSeeds). The rule deletes the iteration-1 ProtHint work files, Spaln GFF
included, at the end of a successful run, so any later run of the rule (e.g.
--forcerun of an upstream rule) found no Spaln GFF, still passed
--prevGeneSeeds, and ProtHint stopped with "--prevSpalnGff and --geneSeeds
must be given when using --prevGeneSeeds".

The shell block of the rule is cut out of the .smk file, formatted the way
Snakemake formats it and run with bash. prothint.py is a fake that applies
ProtHint 2.6.0's argument checks; scripts/tmp_dir.sh,
make_prothint_shadow.sh and report_citations.sh are the real ones (the shadow
tree cannot be built outside the container, so the rule falls back to
prothint.py on PATH). All data is synthetic.
"""

import os
import re
import stat
import subprocess
import types

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS = os.path.join(ROOT, "scripts")
SMK = os.path.join(ROOT, "rules", "genemark", "run_prothint_iter2.smk")

# Argument checks copied from ProtHint 2.6.0 prothint.py (checkArguments)
_FAKE_PROTHINT = r'''#!/usr/bin/env python3
import os, sys
a = sys.argv[1:]
def opt(name):
    return a[a.index(name) + 1] if name in a else ""
gene_seeds, prev_seeds, prev_spaln = opt("--geneSeeds"), opt("--prevGeneSeeds"), opt("--prevSpalnGff")
open(os.environ["FAKE_PROTHINT_ARGS"], "a").write(" ".join(a) + "\n")
if prev_seeds and (not prev_spaln or not gene_seeds):
    sys.exit("error: --prevSpalnGff and --geneSeeds must be given when\nusing --prevGeneSeeds")
if prev_spaln and (not gene_seeds or not prev_seeds):
    sys.exit("error: --geneSeeds and --prevGeneSeeds options must\nbe given when using --prevSpalnGff option")
for f in (gene_seeds, prev_seeds, prev_spaln):
    if f and not os.path.exists(f):
        sys.exit(f"error: file {f} does not exist")
with open("prothint_augustus.gff", "w") as fh:
    fh.write("chr1\tProtHint\tintron\t101\t200\t.\t+\t.\tsrc=P;mult=2;\n")
'''


def _shell_block():
    text = open(SMK).read()
    m = re.compile(r'shell:\s*\n\s*r"""(.*?)"""', re.S).search(text, text.index("rule run_prothint_iter2:"))
    return m.group(1)


@pytest.fixture
def env(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    bindir = tmp_path / "bin"
    bindir.mkdir()
    exe = bindir / "prothint.py"
    exe.write_text(_FAKE_PROTHINT)
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)

    s = "output/s"
    os.makedirs(f"{s}/GeneMark-ES")
    os.makedirs(f"{s}/prothint/Spaln")
    open(f"{s}/genome.fa", "w").write(">chr1\n" + "ACGT" * 100 + "\n")
    open(f"{s}/proteins.fa", "w").write(">p1\nMAAAA\n")
    open(f"{s}/augustus.hints.gtf", "w").write('chr1\tAUGUSTUS\tCDS\t1\t99\t.\t+\t0\ttranscript_id "g1.t1"; gene_id "g1";\n')
    open(f"{s}/GeneMark-ES/genemark.gtf", "w").write('chr1\tGeneMark.hmm3\tCDS\t1\t99\t.\t+\t0\ttranscript_id "1_t"; gene_id "1_g";\n')
    open(f"{s}/prothint/prothint.gff", "w").write("chr1\tProtHint\tintron\t101\t200\t.\t+\t.\tsrc=M;\n")
    open(f"{s}/hintsfile.gff", "w").write(
        "chr1\tProtHint\tintron\t101\t200\t.\t+\t.\tsrc=P;mult=1;\n"
        "chr1\tc2h\tCDSpart\t1\t99\t.\t+\t0\tsrc=C;\n")

    ns = dict(
        input=types.SimpleNamespace(
            genome=f"{s}/genome.fa", proteins=f"{s}/proteins.fa",
            augustus_gtf=f"{s}/augustus.hints.gtf", genemark_es=f"{s}/GeneMark-ES/genemark.gtf",
            prothint_evidence=f"{s}/prothint/prothint.gff", hintsfile=f"{s}/hintsfile.gff"),
        output=types.SimpleNamespace(hints=f"{s}/prothint_hints_iter2.gff",
                                     hintsfile=f"{s}/hintsfile_iter2.gff"),
        log="logs/s/prothint_iter2/prothint_iter2.log",
        params=types.SimpleNamespace(outdir=f"{s}/prothint_iter2", tmp_root=str(tmp_path / "scratch")),
        threads=1, script_dir=SCRIPTS, wildcards=types.SimpleNamespace(sample="s"),
        sample="s")  # Snakemake also exposes wildcards by bare name
    os.makedirs(ns["params"].tmp_root)
    args_file = tmp_path / "prothint_args.txt"

    def run():
        e = dict(os.environ)
        e["PATH"] = str(bindir) + os.pathsep + e["PATH"]
        e["FAKE_PROTHINT_ARGS"] = str(args_file)
        proc = subprocess.run(["bash", "-c", "set -euo pipefail; " + _shell_block().format(**ns)],
                              capture_output=True, text=True, env=e)
        log = open(ns["log"]).read() if os.path.exists(ns["log"]) else ""
        calls = args_file.read_text().splitlines() if args_file.exists() else []
        return proc, log, calls

    return types.SimpleNamespace(run=run, s=s)


def test_fast_path_passes_both_previous_iteration_options(env):
    open(f"{env.s}/prothint/Spaln/spaln.gff", "w").write("chr1\tSpaln\tintron\t101\t200\t.\t+\t.\tprot=p1;\n")
    proc, log, calls = env.run()
    assert proc.returncode == 0, proc.stderr + log
    assert "--prevGeneSeeds" in calls[-1] and "--prevSpalnGff" in calls[-1]
    assert "[INFO] Using previous Spaln GFF" in log
    hints = open(f"{env.s}/hintsfile_iter2.gff").read()
    assert "src=P;mult=2;" in hints and "src=P;mult=1;" not in hints and "src=C" in hints


def test_iteration1_protHint_hints_are_replaced_not_duplicated(env):
    """braker.pl drops every \\tProtHint\\t line of the iteration-1 hintsfile
    before appending the iteration-2 hints. The former grep -v $'\\\\tProtHint\\\\t'
    matched nothing, so both iterations ended up in hintsfile_iter2.gff."""
    with open(f"{env.s}/hintsfile.gff", "a") as fh:
        fh.write("chr1\tProtHint\tstart\t1\t3\t.\t+\t0\tsrc=P;mult=4;\n"
                 "chr1\tProtHint\tCDSpart\t1\t99\t.\t+\t0\tsrc=M;\n"
                 "chr1\tmanual\tintron\t300\t400\t.\t+\t.\tnote=ProtHint;src=M;\n")
    proc, log, _ = env.run()
    assert proc.returncode == 0, proc.stderr + log
    rows = [l.split("\t") for l in open(f"{env.s}/hintsfile_iter2.gff")]
    prothint = [r for r in rows if r[1] == "ProtHint"]
    new = [r for r in (l.split("\t") for l in open(f"{env.s}/prothint_hints_iter2.gff"))]
    assert prothint == new                   # only the iteration-2 ProtHint hints
    assert sorted(r[1] for r in rows if r[1] != "ProtHint") == ["c2h", "manual"]
    assert "Replaced 4 iteration-1 ProtHint hints by 1 iteration-2 hints" in log


def test_without_spaln_gff_runs_without_previous_iteration_options(env):
    proc, log, calls = env.run()
    assert proc.returncode == 0, proc.stderr + log
    assert "--prevGeneSeeds" not in calls[-1] and "--prevSpalnGff" not in calls[-1]
    assert "--geneSeeds" in calls[-1]
    assert "[WARNING] iteration-1 Spaln output not found" in log
    assert os.path.getsize(f"{env.s}/prothint_hints_iter2.gff") > 0


def test_second_run_after_success_does_not_fail(env):
    """The reported failure: a successful run deletes the iteration-1 Spaln
    GFF, so the next run of the rule (here: right after) must still work."""
    open(f"{env.s}/prothint/Spaln/spaln.gff", "w").write("chr1\tSpaln\tintron\t101\t200\t.\t+\t.\tprot=p1;\n")
    proc, log, _ = env.run()
    assert proc.returncode == 0, proc.stderr + log
    assert not os.path.exists(f"{env.s}/prothint/Spaln/spaln.gff")
    assert os.path.exists(f"{env.s}/prothint/prothint.gff")
    proc, log, calls = env.run()
    assert proc.returncode == 0, proc.stderr + log
    assert len(calls) == 2 and "--prevGeneSeeds" not in calls[1]

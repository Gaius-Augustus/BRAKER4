"""
Tests for stopCodonExcludedFromCDS in rule filter_genes_etraining (#129).

The species parameter file may hold the value of an earlier run
(train_augustus changes it, create_new_species keeps an existing species).
With the wrong value etraining rejects almost all genes, so the rule has to
choose the value itself.

The shell block is cut out of the .smk file, formatted the way Snakemake
formats it, and run with bash. etraining and filterGenes.pl are fakes on
PATH. All data is synthetic.
"""

import os
import re
import stat
import subprocess
import types

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SMK = os.path.join(ROOT, "rules", "augustus_training", "filter_genes_etraining.smk")

# Rejects a gene when stopCodonExcludedFromCDS does not match the gene set
# (FAKE_CDS_HAS_STOP), and always rejects genes named bad*.
_FAKE_ETRAINING = r'''#!/usr/bin/env python3
import os, re, sys
cfg = open(os.environ["AUGUSTUS_CONFIG_PATH"] + "/species/s/s_parameters.cfg").read()
excluded = re.search(r"(?m)^stopCodonExcludedFromCDS\s+(\S+)", cfg).group(1) == "true"
wrong = excluded == (os.environ["FAKE_CDS_HAS_STOP"] == "1")
for line in open(sys.argv[-1]):
    if line.startswith("LOCUS"):
        g = line.split()[1]
        if g.startswith("bad"):
            print(f"gene {g} transcr. 1 in sequence {g}: in-frame stop codon", file=sys.stderr)
        elif wrong:
            print(f"gene {g} transcr. 1 in sequence {g}: Terminal exon doesn't end in stop codon. "
                  "Variable stopCodonExcludedFromCDS set right?", file=sys.stderr)
'''

_FAKE_FILTERGENES = r'''#!/usr/bin/env python3
import sys
bad = set(open(sys.argv[1]).read().split())
sys.stdout.writelines(l for l in open(sys.argv[2]) if l.split()[1] not in bad)
'''


@pytest.fixture
def run_filter(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name, text in (("etraining", _FAKE_ETRAINING), ("filterGenes.pl", _FAKE_FILTERGENES)):
        exe = bindir / name
        exe.write_text(text)
        exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    cfg = tmp_path / "config" / "species" / "s" / "s_parameters.cfg"
    cfg.parent.mkdir(parents=True)

    def run(start, cds_has_stop, genes):
        cfg.write_text(f"stopCodonExcludedFromCDS {start} # comment\ntranslation_table 6\n")
        (tmp_path / "in.gb").write_text("".join(f"LOCUS {g}\n" for g in genes))
        text = open(SMK).read()
        block = re.search(r'shell:\s*\n\s*r"""(.*?)"""', text, re.S).group(1)
        block = block.format(
            input=types.SimpleNamespace(gb="in.gb"),
            output=types.SimpleNamespace(
                gb_clean="clean.gb", bad_genes_lst="bad.lst", etraining_stdout="e.out",
                etraining_stderr="e.err", gene_count="count.txt"),
            params=types.SimpleNamespace(
                species_name="s", aug_config=str(tmp_path / "config"), species_params=str(cfg)))
        env = dict(os.environ, FAKE_CDS_HAS_STOP="1" if cds_has_stop else "0")
        env["PATH"] = str(bindir) + os.pathsep + env["PATH"]
        proc = subprocess.run(["bash", "-c", block], capture_output=True, text=True, env=env)
        kept = [l.split()[1] for l in open("clean.gb")]
        return proc, kept, cfg.read_text(), open("count.txt").read()

    return run


@pytest.mark.parametrize("start", ["true", "false"])
@pytest.mark.parametrize("cds_has_stop", [True, False])
def test_value_follows_gene_set_not_parameter_file(run_filter, start, cds_has_stop):
    proc, kept, cfg, count = run_filter(start, cds_has_stop, ["g1", "g2", "g3", "bad1"])
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert kept == ["g1", "g2", "g3"]
    value = "false" if cds_has_stop else "true"
    assert cfg == f"stopCodonExcludedFromCDS {value} # comment\ntranslation_table 6\n"
    assert count == "4 -> 3 (removed: 1, retained: 3)\n"


def test_no_surviving_gene_is_an_error(run_filter):
    proc, kept, _, count = run_filter("false", True, ["bad1", "bad2"])
    assert proc.returncode == 1
    assert kept == []
    assert "All genes were filtered out" in proc.stdout
    assert count == "2 -> 0 (removed: 2, retained: 0)\n"

"""
run_genemark_etp_isoseq: the hint for a StringTie crash in --mix mode (#131).
gmetp.pl does not check the exit status of StringTie; the rule recognises the
crash by the missing rnaseq/stringtie/transcripts_<set>.gff.

The block is cut out of the rule and run with bash. Synthetic data only.
"""

import os
import subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RULE = os.path.join(ROOT, "rules", "genemark", "run_genemark_etp_isoseq.smk")


def _block():
    text = open(RULE).read()
    start = text.index("ST_CRASH=0")
    end = text.index('            GMS_LOG=$(find', start)
    return text[start:end]


def _run(tmp_path, sets, assembled, stringtie_dir=True):
    out = tmp_path / "work"
    (out / "etp_sr_data").mkdir(parents=True)
    for s in sets:
        (out / "etp_sr_data" / f"{s}.bam").write_text("")
    if stringtie_dir:
        (out / "rnaseq" / "stringtie").mkdir(parents=True)
        # gffread leaves an empty FASTA when transcripts_merged.gff is missing
        (out / "rnaseq" / "stringtie" / "transcripts_merged.fasta").write_text("")
        for s in assembled:
            (out / "rnaseq" / "stringtie" / f"transcripts_{s}.gff").write_text("")
    log = tmp_path / "log"
    log.write_text("")
    bindir = tmp_path / "bin"
    bindir.mkdir()
    exe = bindir / "stringtie"
    exe.write_text("#!/bin/sh\necho 2.2.1\n")
    exe.chmod(0o755)
    script = _block().replace("{log}", str(log)).replace("$WORKDIR/", "")
    script = script.replace("{threads}", "1")
    script = script.replace("{{", "{").replace("}}", "}")
    env = dict(os.environ, outDir=str(out), ETP_EXIT="2", PATH=f"{bindir}:{os.environ['PATH']}")
    r = subprocess.run(["bash", "-c", script], env=env, capture_output=True, text=True)
    assert r.returncode == 0 and r.stderr == "", r.stderr
    return log.read_text()


def test_missing_assembly_names_set_version_and_issue(tmp_path):
    log = _run(tmp_path, ["libA", "libB"], ["libA"])
    assert "transcripts_libB.gff" in log and "transcripts_libA.gff" not in log
    assert "version 2.2.1" in log
    assert "issues/131" in log and "braker3_image" in log
    # the empty FASTA is a consequence of the crash, not of a poor BAM
    assert "Check alignment quality" not in log


def test_no_hint_when_every_set_was_assembled(tmp_path):
    log = _run(tmp_path, ["libA", "libB"], ["libA", "libB"])
    assert "issues/131" not in log
    assert "Check alignment quality" in log


def test_no_hint_when_run_failed_before_stringtie(tmp_path):
    assert "issues/131" not in _run(tmp_path, ["libA"], [], stringtie_dir=False)

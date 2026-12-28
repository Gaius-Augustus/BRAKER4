"""
Tests for scripts/get_etp_hints.py (hints of a GeneMark-ETP run for AUGUSTUS).

Issue #133: the script in the braker3 container wrote
rnaseq/hints/hintsfile_merged.gff twice, which doubled the multiplicity of
every RNA-Seq intron hint after join_mult_hints.pl.

All data is synthetic and written into tmp_path. format_back.pl is replaced
by a stand-in that adds 1000 to both coordinates.
"""

import importlib.util
import os
import stat
import subprocess
import sys
from collections import Counter

import pytest

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "get_etp_hints.py")
_spec = importlib.util.spec_from_file_location("get_etp_hints", SCRIPT)
geh = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(geh)

RNASEQ = [
    "chr1\tb2h\tintron\t100\t200\t12\t+\t.\tmult=12;pri=4;src=E\n",
    "chr1\tb2h\tintron\t300\t400\t1\t-\t.\tpri=4;src=E\n",
]
HC = [
    "chr1\tProtHint\tintron\t100\t200\t3\t+\t.\tsrc=C;grp=g1;pri=4;\n",
    "chr1\tProtHint\tstart\t50\t52\t1\t+\t0\tsrc=C;grp=g1;pri=4;\n",
]
NONHC = ["nonhc_1\tProtHint\tintron\t10\t20\t2\t+\t.\tsrc=P;mult=2;pri=4\n"]
NONHC_BACK = ["nonhc_1\tProtHint\tintron\t1010\t1020\t2\t+\t.\tsrc=P;mult=2;pri=4\n"]

FORMAT_BACK = """#!/usr/bin/env python3
import sys
gff, trace = sys.argv[1], sys.argv[2]
open(trace).close()
for line in open(gff):
    f = line.split("\\t")
    f[3], f[4] = str(int(f[3]) + 1000), str(int(f[4]) + 1000)
    sys.stdout.write("\\t".join(f))
"""


def write(path, lines):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as handle:
        handle.writelines(lines)


def make_run(tmp_path, sub_dir="proteins.fa", proteins_file=True):
    """A GeneMark-ETP work dir with the three hint sources, and a scripts dir
    with the format_back.pl stand-in."""
    wdir = tmp_path / "GeneMark-ETP"
    for d in ("hc", "model", "nonhc", "penalty"):
        os.makedirs(wdir / sub_dir / d)
    if proteins_file and sub_dir != "proteins.fa":
        (wdir / "proteins.fa").write_text(">p\nM\n")
    write(str(wdir / sub_dir / "nonhc" / "prothint" / "prothint_augustus.gff"), NONHC)
    write(str(wdir / sub_dir / "nonhc" / "nonhc.trace"), ["nonhc_1\tchr1\t1001\t2000\n"])
    write(str(wdir / "rnaseq" / "hints" / "hintsfile_merged.gff"), RNASEQ)
    write(str(wdir / "rnaseq" / "hints" / sub_dir / "prothint" / "prothint_augustus.gff"), HC)
    scripts = tmp_path / "bin"
    scripts.mkdir()
    fb = scripts / "format_back.pl"
    fb.write_text(FORMAT_BACK)
    fb.chmod(fb.stat().st_mode | stat.S_IXUSR)
    return str(wdir), str(scripts)


def read(path):
    with open(path) as handle:
        return handle.readlines()


def test_each_hint_source_is_written_once(tmp_path):
    wdir, scripts = make_run(tmp_path)
    out = str(tmp_path / "etp_hints.gff")
    assert geh.write_hints(scripts, wdir, out) == 0
    lines = read(out)
    assert Counter(lines) == Counter(NONHC_BACK + RNASEQ + HC)
    # issue #133: no line of the RNA-Seq hints twice
    for line in RNASEQ:
        assert lines.count(line) == 1


def test_nonhc_hints_go_through_format_back(tmp_path):
    wdir, scripts = make_run(tmp_path)
    out = str(tmp_path / "etp_hints.gff")
    geh.write_hints(scripts, wdir, out)
    lines = read(out)
    assert NONHC_BACK[0] in lines
    assert NONHC[0] not in lines


def test_existing_output_is_replaced(tmp_path):
    wdir, scripts = make_run(tmp_path)
    out = tmp_path / "etp_hints.gff"
    out.write_text("left over from an earlier attempt\n")
    geh.write_hints(scripts, wdir, str(out))
    assert "left over from an earlier attempt\n" not in read(str(out))


def test_sub_dir_is_found_without_proteins_fa(tmp_path):
    wdir, scripts = make_run(tmp_path, sub_dir="my_proteins.faa", proteins_file=False)
    assert geh.find_etp_sub_dir(wdir) == "my_proteins.faa"
    out = str(tmp_path / "etp_hints.gff")
    assert geh.write_hints(scripts, wdir, out) == 0
    assert Counter(read(out)) == Counter(NONHC_BACK + RNASEQ + HC)


def test_not_an_etp_dir(tmp_path):
    (tmp_path / "empty").mkdir()
    with pytest.raises(geh.GeneMarkDirNotFound):
        geh.find_etp_sub_dir(str(tmp_path / "empty"))


def test_missing_format_back(tmp_path):
    wdir, scripts = make_run(tmp_path)
    os.remove(os.path.join(scripts, "format_back.pl"))
    with pytest.raises(geh.ScriptNotFound):
        geh.write_hints(scripts, wdir, str(tmp_path / "etp_hints.gff"))


def test_missing_input_is_skipped_and_counted(tmp_path):
    wdir, scripts = make_run(tmp_path)
    os.remove(os.path.join(wdir, "rnaseq", "hints", "proteins.fa", "prothint",
                           "prothint_augustus.gff"))
    out = str(tmp_path / "etp_hints.gff")
    assert geh.write_hints(scripts, wdir, out) == 1
    assert Counter(read(out)) == Counter(NONHC_BACK + RNASEQ)


def test_command_line(tmp_path):
    wdir, scripts = make_run(tmp_path)
    out = str(tmp_path / "etp_hints.gff")
    result = subprocess.run(
        [sys.executable, SCRIPT, "--genemark_scripts", scripts,
         "--etp_wdir", wdir, "--out", out])
    assert result.returncode == 0
    assert Counter(read(out)) == Counter(NONHC_BACK + RNASEQ + HC)

    os.remove(os.path.join(wdir, "rnaseq", "hints", "hintsfile_merged.gff"))
    result = subprocess.run(
        [sys.executable, SCRIPT, "--genemark_scripts", scripts,
         "--etp_wdir", wdir, "--out", out], stderr=subprocess.PIPE)
    assert result.returncode == 1
    assert b"hintsfile_merged.gff does not exist" in result.stderr

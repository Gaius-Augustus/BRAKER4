"""
Tests for [PARAMS] min_intron_len (species with introns shorter than 39 bp):
config parsing and the HISAT2 check in the Snakefile, the mode fingerprint,
the options the rules pass (bam2hints, rustar, GeneMark-ETP shadow tree,
pyVARUS), the AUGUSTUS parameter edit (scripts/short_intron_params.py) and
the methods text of the report.

The Snakefile and .smk files cannot be imported; the pieces under test are
cut out as text and exec'd, or run with bash. Synthetic data only.
"""

import configparser
import os
import re
import subprocess
import sys

import pandas as pd
import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SNAKEFILE = os.path.join(ROOT, "Snakefile")
COMMON = os.path.join(ROOT, "rules", "common.smk")
SCRIPTS = os.path.join(ROOT, "scripts")
SHADOW = os.path.join(SCRIPTS, "make_prothint_shadow.sh")
PARAMS_PY = os.path.join(SCRIPTS, "short_intron_params.py")

sys.path.insert(0, SCRIPTS)
import generate_report as gr  # noqa: E402
import short_intron_params as sip  # noqa: E402


def rule_file(*parts):
    return open(os.path.join(ROOT, "rules", *parts)).read()


# ------------------------------------------------------------ config parsing

def _parse_block():
    text = open(SNAKEFILE).read()
    start = text.index("_min_intron_len = config_parser.get(")
    end = text.index("config['use_minisplice']", start)
    return text[start:end]


def parse(value):
    cp = configparser.ConfigParser()
    cp.add_section("PARAMS")
    if value is not None:
        cp.set("PARAMS", "min_intron_len", value)
    ns = {"config_parser": cp, "config": {}}
    exec(_parse_block(), ns)
    return ns["config"]["min_intron_len"]


@pytest.mark.parametrize("value,expected", [
    (None, None), ("", None), ("  ", None), ("15", 15), ("20", 20), (" 25 ", 25), ("38", 38)])
def test_config_values(value, expected):
    assert parse(value) == expected


@pytest.mark.parametrize("value", ["14", "39", "0", "-20", "twenty", "20.5"])
def test_config_refused(value):
    with pytest.raises(ValueError, match="min_intron_len"):
        parse(value)


def test_env_override():
    assert re.search(r"'BRAKER4_MIN_INTRON_LEN':\s*\('PARAMS', 'min_intron_len'\)",
                     open(SNAKEFILE).read())


def _hisat2_check(n, aligner, **types):
    text = open(SNAKEFILE).read()
    start = text.index("if config['min_intron_len'] is not None and config['min_intron_len'] < 20:")
    # the check ends where the add-on switch of the rule includes begins
    end = text.index("# Add-on mode ([PARAMS] addon = 1", start)
    g = {"has_sra": False, "has_fastq": False, "has_varus": False}
    g.update(types)
    ns = {"config": {"min_intron_len": n, "rnaseq_aligner": aligner}, "GLOBAL_DATA_TYPES": g}
    exec(text[start:end], ns)


@pytest.mark.parametrize("dtype", ["has_sra", "has_fastq", "has_varus"])
def test_below_20_refused_with_hisat2_alignment(dtype):
    with pytest.raises(ValueError, match="rnaseq_aligner = rustar"):
        _hisat2_check(15, "hisat2", **{dtype: True})


def test_below_20_allowed(capsys):
    _hisat2_check(15, "rustar", has_fastq=True, has_varus=True)
    _hisat2_check(19, "hisat2")  # pre-aligned BAM files only
    assert "GeneMark" in capsys.readouterr().out
    _hisat2_check(20, "hisat2", has_fastq=True)
    _hisat2_check(None, "hisat2", has_fastq=True)


# ------------------------------------------------------------ fingerprint

def _fingerprint(config):
    text = open(COMMON).read()
    consts = text[text.index("_MODE_FINGERPRINT_KEYS = ("):text.index("_MODE_MARKER_FILES")]
    start = text.index("def mode_evidence_fingerprint(")
    end = text.index("\ndef ", start + 1)
    ns = {"pd": pd, "os": os, "config": config,
          "samples_df": pd.DataFrame([{"sample_name": "s", "genome": "g.fa", "bam_files": "a.bam"}])}
    exec(consts + "\n" + text[start:end], ns)
    return ns["mode_evidence_fingerprint"]("s")


def test_fingerprint_unchanged_when_empty():
    assert _fingerprint({}) == _fingerprint({"min_intron_len": None})
    assert "min_intron_len" not in _fingerprint({"min_intron_len": None})


def test_fingerprint_changes_when_set():
    fp = _fingerprint({"min_intron_len": 20})
    assert fp != _fingerprint({}) and "config\tmin_intron_len\t20" in fp


def test_container_defaults_agree():
    snake = re.search(r"'varus_image':\s*'([^']+)'", open(SNAKEFILE).read()).group(1)
    common = re.search(r'VARUS_CONTAINER = config.get\("varus_image", "([^"]+)"\)',
                       open(COMMON).read()).group(1)
    assert snake == common == "docker://gaiusaugustus/pyvarus:v2.3.0"
    for path in ("README.md", "config.ini.example",
                 os.path.join("rules", "preprocessing", "run_varus.smk")):
        text = open(os.path.join(ROOT, path)).read()
        assert "pyvarus:v2.1" not in text and "pyvarus:v2.2" not in text, path
        assert "pyvarus:v2.3.0" in text, path


# ------------------------------------------------------------ rule options

def _param_expr(text, name):
    """The expression of a params entry 'name=...' (balanced parentheses)."""
    m = re.search(rf"^\s+{name}=", text, re.M)
    assert m, name
    i, depth = m.end(), 0
    for j in range(i, len(text)):
        c = text[j]
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 0:
                return "(" + text[i:j + 1] + ")"
    raise AssertionError(name)


@pytest.mark.parametrize("n,expected", [(None, ""), (20, "--minintronlen=20"), (15, "--minintronlen=15")])
def test_bam2hints_option(n, expected):
    text = rule_file("genemark", "bam2hints.smk")
    f = eval(_param_expr(text, "min_intron"), {"config": {"min_intron_len": n}})
    assert f(None) == expected
    assert "--intronsonly {params.min_intron} \\" in text


@pytest.mark.parametrize("n,expected", [(None, ""), (15, "--alignIntronMin 15"),
                                        (20, "--alignIntronMin 20"), (21, ""), (30, "")])
def test_rustar_option(n, expected):
    text = rule_file("preprocessing", "rustar_align.smk")
    f = eval(_param_expr(text, "intron_min"), {"config": {"min_intron_len": n}})
    assert f(None) == expected
    assert "--outSAMstrandField intronMotif {params.intron_min} \\" in text


def test_hisat2_rules_unchanged():
    # HISAT2 aligns introns from 20 bp by default; values below 20 are refused
    text = rule_file("preprocessing", "hisat2_align.smk")
    assert "min_intron" not in text and "min-intronlen" not in text


@pytest.mark.parametrize("path", [("genemark", "run_genemark_etp.smk"),
                                  ("genemark", "run_genemark_etp_isoseq.smk")])
def test_etp_rules_pass_shadow_option(path):
    text = rule_file(*path)
    expr = _param_expr(text, "shadow_opts")
    # max_intron_len always has a value (default 500000, test_max_intron_len.py)
    assert eval(expr, {"config": {"min_intron_len": 18, "max_intron_len": 500000}}) == \
        "--bam2hints-minintronlen 18 --bam2hints-maxintronlen 500000"
    assert eval(expr, {"config": {"max_intron_len": 500000}}) == "--bam2hints-maxintronlen 500000"
    assert "make_prothint_shadow.sh {params.shadow_opts} $SHADOW_DIR" in text
    assert "introns shorter than 32 bp" in text


def test_varus_rule_passes_aligner_and_intron_length():
    text = rule_file("preprocessing", "run_varus.smk")
    assert "aligner=config.get('rnaseq_aligner', 'hisat2')" in text
    assert "min_intron_len=config.get('min_intron_len') or \"\"" in text
    assert re.search(r'\{params.max_batches\} \\\n\s+"\{params.aligner\}" \\\n\s+'
                     r'"\{params.min_intron_len\}" \\\n\s+"\{params.max_intron_len\}" \\\n\s+'
                     r'\{params.fastq_libs\}', text)
    assert "cite rustar" in text and "cite star" in text


def test_create_new_species_calls_script():
    text = rule_file("augustus_training", "create_new_species.smk")
    assert 'min_intron_len = config.get("min_intron_len") or ""' in text
    assert "short_intron_params.py" in text and "--check-only" in text
    assert '--record "$SHORT_RECORD"' in text


def _species_block(tmp_path, n, existed):
    """Run the short-intron part of create_new_species with bash."""
    text = rule_file("augustus_training", "create_new_species.smk")
    block = text[text.index('SPECIES_DIR="$AUGUSTUS_CONFIG_PATH'):text.index("# Create marker file")]
    for key, value in {"{params.species_name}": "sp", "{params.min_intron_len}": n,
                       "{wildcards.sample}": "s", "{script_dir}": os.path.abspath(SCRIPTS)}.items():
        block = block.replace(key, value)
    env = dict(os.environ, AUGUSTUS_CONFIG_PATH=str(tmp_path / "cfg"),
               SPECIES_EXISTED="1" if existed else "0")
    r = subprocess.run(["bash", "-euc", block], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    copy = tmp_path / "output" / "s" / "short_introns.tsv"
    return copy.read_text() if copy.exists() else None


def test_species_record_follows_the_species(tmp_path):
    species = tmp_path / "cfg" / "species" / "sp"
    species.mkdir(parents=True)
    params = species / "sp_parameters.cfg"
    params.write_text(GENERIC)
    first = _species_block(tmp_path, "20", existed=False)
    assert "min_intron_len\t39\t20" in first
    # cleanup removes output/<sample>/, the species stays: setting changed or removed
    for n in ("25", ""):
        (tmp_path / "output" / "s" / "short_introns.tsv").unlink()
        assert _species_block(tmp_path, n, existed=True) == first
    # a species created anew without the setting has no record
    params.write_text(GENERIC)
    assert _species_block(tmp_path, "", existed=False) is None


def test_collect_results_passes_setting():
    text = rule_file("postprocessing", "collect_results.smk")
    assert 'min_intron_len=config.get("min_intron_len") or ""' in text
    assert '--min-intron-len "{params.min_intron_len}"' in text


# ------------------------------------------------------------ shadow tree

@pytest.fixture
def etp_tree(tmp_path):
    src = tmp_path / "etp"
    (src / "gmes" / "ProtHint" / "bin").mkdir(parents=True)
    (src / "gmetp.pl").write_text("#!/bin/sh\n")
    (src / "gmes" / "ProtHint" / "bin" / "run_spliced_alignment.pl").write_text("")
    b = src / "bam2hints"
    b.write_text('#!/bin/bash\necho "real $*"\n')
    for f in (b, src / "gmetp.pl"):
        f.chmod(0o755)
    return tmp_path, src


def test_shadow_without_option_links_bam2hints(etp_tree):
    tmp, src = etp_tree
    r = subprocess.run(["bash", SHADOW, str(tmp / "sh"), str(src)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert os.path.islink(tmp / "sh" / "bam2hints")


def test_shadow_bam2hints_wrapper(etp_tree):
    tmp, src = etp_tree
    r = subprocess.run(["bash", SHADOW, "--bam2hints-minintronlen", "20", str(tmp / "sh"), str(src)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    wrapper = tmp / "sh" / "bam2hints"
    assert not os.path.islink(wrapper) and os.access(wrapper, os.X_OK)
    out = subprocess.run([str(wrapper), "--intronsonly", "--in=a.bam", "--out=b.gff"],
                         capture_output=True, text=True)
    assert out.stdout.strip() == "real --intronsonly --in=a.bam --out=b.gff --minintronlen=20"
    assert "[BRAKER4 bam2hints wrapper]" in out.stderr
    # the rest of the tree is unchanged: gmetp.pl still a link
    assert os.path.islink(tmp / "sh" / "gmetp.pl")


@pytest.mark.parametrize("value", ["", "x1"])
def test_shadow_option_needs_number(etp_tree, value):
    tmp, src = etp_tree
    r = subprocess.run(["bash", SHADOW, "--bam2hints-minintronlen", value, str(tmp / "sh"), str(src)],
                       capture_output=True, text=True)
    assert r.returncode == 1 and "needs a number" in r.stderr


# ------------------------------------------------------------ AUGUSTUS parameters

GENERIC = """#
# Parameters for AUGUSTUS gene prediction (shortened)
#
stopCodonExcludedFromCDS false
/Constant/trans_init_window     20
/Constant/ass_upwindow_size           30
/Constant/ass_start                   3
/Constant/ass_end                     2
/Constant/dss_start                   3
/Constant/dss_end                     4
/IntronModel/d                  100  # constraint: this must be larger than 4 + /Constant/dss_end + /Constant/ass_upwindow_size + /Constant/ass_start
/IntronModel/ass_motif_memory   3
"""

METAPARS = """# comment
/Constant/dss_end\t\t"1"-"4"
/Constant/dss_start\t\t"1"-"3"
/Constant/ass_start\t\t"1"-"3"
/Constant/ass_end\t\t"0"-"4"
/Constant/ass_upwindow_size\t"1"-"50"
/IntronModel/d                  "100"-"950"
"""


def test_generic_model_minimum():
    # measured in the BRAKER3 3.1.5 image: generic windows need 42 bp
    assert sip.model_minimum(4, 30, 3) == 42
    assert sip.model_minimum(1, 13, 1) == 20  # Paramecium_tetraurelia


@pytest.mark.parametrize("n,expected", [
    (38, (4, 26, 3)), (25, (4, 13, 3)), (20, (4, 8, 3)), (19, (4, 8, 2)),
    (17, (3, 8, 1)), (16, (2, 8, 1)), (15, (1, 8, 1))])
def test_new_windows(n, expected):
    assert sip.new_windows(n, 4, 30, 3) == expected


@pytest.mark.parametrize("n", range(15, 39))
def test_new_windows_fit_and_never_grow(n):
    d, u, a = sip.new_windows(n, 4, 30, 3)
    assert sip.model_minimum(d, u, a) <= n
    assert d <= 4 and u <= 30 and a <= 3 and min(d, u, a) >= 1
    # already small windows are left as they are
    assert sip.new_windows(n, 1, 5, 1) == (1, 5, 1)


def test_edit_parameters_files(tmp_path):
    params = tmp_path / "sp_parameters.cfg"
    meta = tmp_path / "sp_metapars.cfg"
    rec = tmp_path / "short_introns.tsv"
    params.write_text(GENERIC)
    meta.write_text(METAPARS)
    r = subprocess.run([sys.executable, PARAMS_PY, "--min-intron-len", "25", "--parameters", str(params),
                        "--metapars", str(meta), "--record", str(rec)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    text = params.read_text()
    assert re.search(r"^/Constant/ass_upwindow_size\s+13$", text, re.M)
    assert re.search(r"^/Constant/ass_start\s+3$", text, re.M)
    assert re.search(r"^/Constant/dss_end\s+4$", text, re.M)
    assert re.search(r"^min_intron_len 25$", text, re.M)
    # the comment of /IntronModel/d and other lines are kept
    assert "/IntronModel/d                  100  # constraint" in text
    assert "/Constant/trans_init_window     20" in text
    m = meta.read_text()
    assert '/Constant/ass_upwindow_size\t"1"-"13"' in m
    assert '/Constant/dss_end\t\t"1"-"4"' in m and '/Constant/ass_start\t\t"1"-"3"' in m
    assert '/Constant/ass_end\t\t"0"-"4"' in m and '"100"-"950"' in m
    assert rec.read_text().splitlines() == [
        "parameter\told\tnew", "min_intron_len\t39\t25", "/Constant/dss_end\t4\t4",
        "/Constant/ass_upwindow_size\t30\t13", "/Constant/ass_start\t3\t3"]
    assert "Shortest intron of the AUGUSTUS intron model: 25 bp" in r.stdout


def test_edit_replaces_existing_min_intron_len_and_caps_low_ranges():
    params = GENERIC + "min_intron_len      30    # comment\n"
    meta = METAPARS.replace('"1"-"4"\n/Constant/dss_start', '"3"-"4"\n/Constant/dss_start')
    new, new_meta, changes = sip.edit_parameters(params, 15, meta)
    assert new.count("min_intron_len") == 1
    assert re.search(r"^min_intron_len      15    # comment$", new, re.M)
    assert ("min_intron_len", 30, 15) in changes
    # dss_end 1: a range "3"-"4" becomes "1"-"1"
    assert '/Constant/dss_end\t\t"1"-"1"' in new_meta


def test_edit_without_metapars_file(tmp_path):
    params = tmp_path / "sp_parameters.cfg"
    params.write_text(GENERIC)
    r = subprocess.run([sys.executable, PARAMS_PY, "--min-intron-len", "20", "--parameters", str(params),
                        "--metapars", str(tmp_path / "missing.cfg")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "no ranges to cap" in r.stdout


def test_check_only(tmp_path):
    params = tmp_path / "sp_parameters.cfg"
    params.write_text(GENERIC)
    r = subprocess.run([sys.executable, PARAMS_PY, "--min-intron-len", "20", "--parameters", str(params),
                        "--check-only"], capture_output=True, text=True)
    assert r.returncode == 0 and "WARNING" in r.stdout and "42 bp" in r.stdout
    assert params.read_text() == GENERIC
    params.write_text(sip.edit_parameters(GENERIC, 20)[0])
    r = subprocess.run([sys.executable, PARAMS_PY, "--min-intron-len", "22", "--parameters", str(params),
                        "--check-only"], capture_output=True, text=True)
    assert "WARNING" not in r.stdout and "from 20 bp" in r.stdout


def test_intron_model_d_constraint():
    with pytest.raises(ValueError, match="IntronModel/d"):
        sip.edit_parameters(GENERIC.replace("/IntronModel/d                  100",
                                            "/IntronModel/d                  20"), 25)


# ------------------------------------------------------------ report

def test_report_short_introns(tmp_path):
    (tmp_path / "short_introns.tsv").write_text(
        "parameter\told\tnew\nmin_intron_len\t39\t15\n/Constant/dss_end\t4\t1\n"
        "/Constant/ass_upwindow_size\t30\t8\n/Constant/ass_start\t3\t1\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1", min_intron_len="15")
    assert "introns from 15 bp" in t and "--minintronlen=15" in t
    assert "min_intron_len set to 15" in t
    assert "dss_end 4 to 1, ass_upwindow_size 30 to 8, ass_start 3 to 1" in t


def test_report_setting_changed_or_removed(tmp_path):
    (tmp_path / "short_introns.tsv").write_text("parameter\told\tnew\nmin_intron_len\t39\t20\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1", min_intron_len="25")
    assert "--minintronlen=25" in t and "--minintronlen=20" not in t
    assert "min_intron_len set to 20" in t
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "minintronlen" not in t and "min_intron_len set to 20" in t


@pytest.mark.parametrize("mode,hints", [
    ("ET/BRAKER1 (RNA-Seq only)", True), ("ETP/BRAKER3 (RNA-Seq + proteins)", True),
    ("Dual/BRAKER3 (short-read + IsoSeq + proteins)", True),
    ("IsoSeq/BRAKER3 (long-read + proteins)", False),
    ("EP/BRAKER2 (proteins only)", False), ("ES (ab initio)", False)])
def test_report_hint_sentence_by_mode(tmp_path, mode, hints):
    t = gr.generate_methods_text(str(tmp_path), mode, min_intron_len="20")
    assert ("--minintronlen=20" in t) is hints


def test_report_without_short_introns(tmp_path):
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "minintronlen" not in t and "min_intron_len" not in t


def test_report_cli_accepts_setting(tmp_path):
    for value in ("25", ""):
        r = subprocess.run([sys.executable, os.path.join(SCRIPTS, "generate_report.py"),
                            "-d", str(tmp_path), "-o", str(tmp_path / "out"), "-s", "s",
                            "--mode", "et", "--min-intron-len", value],
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        html = (tmp_path / "out" / "braker_report.html").read_text()
        assert ("--minintronlen=25" in html) is (value == "25")


def _varus_dir(tmp_path, stats):
    (tmp_path / "varus").mkdir()
    (tmp_path / "varus" / "varus_stats.txt").write_text(stats)


def test_report_varus_hisat2_unchanged(tmp_path):
    _varus_dir(tmp_path, "Local FASTQ libraries: 1\nAligner: HISAT2\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "(Stanke et al., 2019) and aligned with HISAT2." in t and "rustar" not in t


def test_report_varus_rustar(tmp_path):
    _varus_dir(tmp_path, "Local FASTQ libraries: 1\nAligner: rustar-aligner 0.2.0 (32fbbc1)\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "aligned with rustar-aligner 0.2.0 (32fbbc1)" in t and "Dobin et al., 2013" in t


def test_report_varus_sra_rustar(tmp_path):
    _varus_dir(tmp_path, "Species: Stentor coeruleus\nSRA runs in runlist: 3\n"
                         "Aligner: rustar-aligner 0.2.0 (32fbbc1)\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "VARUS aligned the sampled reads with rustar-aligner 0.2.0 (32fbbc1)" in t

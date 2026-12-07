"""
Tests for [PARAMS] max_intron_len (longest intron, default 500,000): config
parsing and the rustar warning in the Snakefile, the mode fingerprint, the
options the rules pass (rustar, HISAT2, bam2hints, GeneMark-ETP shadow tree,
pyVARUS), the bam2hints wrapper of the shadow tree, the methods text of the
report, and a dry run of Snakemake that prints the commands.

The Snakefile and .smk files cannot be imported; the pieces under test are
cut out as text and exec'd, or run with bash. Synthetic data only.
"""

import configparser
import gzip
import os
import re
import subprocess
import sys

import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SNAKEFILE = os.path.join(ROOT, "Snakefile")
COMMON = os.path.join(ROOT, "rules", "common.smk")
SCRIPTS = os.path.join(ROOT, "scripts")
SHADOW = os.path.join(SCRIPTS, "make_prothint_shadow.sh")

sys.path.insert(0, SCRIPTS)
import generate_report as gr  # noqa: E402


def rule_file(*parts):
    return open(os.path.join(ROOT, "rules", *parts)).read()


# ------------------------------------------------------------ config parsing

def _parse_block():
    """min_intron_len and max_intron_len parsing of the Snakefile."""
    text = open(SNAKEFILE).read()
    start = text.index("_min_intron_len = config_parser.get(")
    end = text.index("config['use_minisplice']", start)
    return text[start:end]


def parse(value, min_value=None):
    cp = configparser.ConfigParser()
    cp.add_section("PARAMS")
    if value is not None:
        cp.set("PARAMS", "max_intron_len", value)
    if min_value is not None:
        cp.set("PARAMS", "min_intron_len", min_value)
    ns = {"config_parser": cp, "config": {}}
    exec(_parse_block(), ns)
    return ns["config"]["max_intron_len"], ns["config"]["max_intron_len_set"]


@pytest.mark.parametrize("value,expected", [
    (None, (500000, False)), ("", (500000, False)), ("  ", (500000, False)),
    ("20", (20, True)), ("20000", (20000, True)), (" 20000 ", (20000, True)),
    ("500000", (500000, True)), ("1000000", (1000000, True))])
def test_config_values(value, expected):
    assert parse(value) == expected


@pytest.mark.parametrize("value", ["19", "0", "-20000", "twenty", "2e4", "20000.5"])
def test_config_refused(value):
    with pytest.raises(ValueError, match="max_intron_len"):
        parse(value)


@pytest.mark.parametrize("max_value,min_value", [("25", "25"), ("20", "25"), ("30", "38")])
def test_not_above_min_intron_len_refused(max_value, min_value):
    with pytest.raises(ValueError, match="greater than min_intron_len"):
        parse(max_value, min_value)


def test_above_min_intron_len_accepted():
    assert parse("26", "25") == (26, True)
    assert parse(None, "38") == (500000, False)


def test_env_override():
    assert re.search(r"'BRAKER4_MAX_INTRON_LEN':\s*\('PARAMS', 'max_intron_len'\)",
                     open(SNAKEFILE).read())


# ------------------------------------------------------------ rustar warning

def _rustar_warning(capsys, aligner, max_set=False, addon=False, job_step=False, **types):
    text = open(SNAKEFILE).read()
    start = text.index("if (config['rnaseq_aligner'] == 'rustar' and not config['max_intron_len_set']")
    end = text.index("# min_intron_len below 20: HISAT2 cannot align", start)
    g = {"has_sra": False, "has_fastq": False, "has_varus": False}
    g.update(types)
    ns = {"config": {"rnaseq_aligner": aligner, "max_intron_len_set": max_set, "addon": addon},
          "GLOBAL_DATA_TYPES": g, "MAX_INTRON_LEN_DEFAULT": 500000,
          "_is_job_step": job_step, "sys": sys}
    exec(text[start:end], ns)
    return capsys.readouterr().err


@pytest.mark.parametrize("dtype", ["has_sra", "has_fastq", "has_varus"])
def test_rustar_warning_at_default(capsys, dtype):
    err = _rustar_warning(capsys, "rustar", **{dtype: True})
    assert "WARNING: rnaseq_aligner = rustar with max_intron_len at its default of 500,000 bp" in err
    assert "20000" in err and "10 to 24 times faster" in err


@pytest.mark.parametrize("kwargs", [
    {"aligner": "rustar", "max_set": True, "has_fastq": True},
    {"aligner": "hisat2", "has_fastq": True},
    {"aligner": "rustar"},  # pre-aligned BAM files only
    {"aligner": "rustar", "addon": True, "has_fastq": True},
    {"aligner": "rustar", "job_step": True, "has_fastq": True}])
def test_no_rustar_warning(capsys, kwargs):
    assert _rustar_warning(capsys, **kwargs) == ""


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


def test_fingerprint_unchanged_at_default():
    assert _fingerprint({}) == _fingerprint({"max_intron_len": 500000})
    assert "max_intron_len" not in _fingerprint({"max_intron_len": 500000})


def test_fingerprint_changes_when_set():
    fp = _fingerprint({"max_intron_len": 20000})
    assert fp != _fingerprint({}) and "config\tmax_intron_len\t20000" in fp


def test_fingerprint_default_matches_snakefile():
    m = re.search(r"^MAX_INTRON_LEN_DEFAULT = (\d+)$", open(SNAKEFILE).read(), re.M)
    assert m and int(m.group(1)) == 500000
    assert '"max_intron_len": 500000' in open(COMMON).read()


# ------------------------------------------------------------ rule options

def _param_expr(text, name):
    """The expression of a params entry 'name=...' up to the end of the
    entry (balanced parentheses, then a comma or the end of the line)."""
    m = re.search(rf"^\s+{name}=", text, re.M)
    assert m, name
    i, depth = m.end(), 0
    for j in range(i, len(text)):
        c = text[j]
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        elif depth == 0 and c in ",\n":
            return text[i:j]
    raise AssertionError(name)


def test_rustar_option():
    text = rule_file("preprocessing", "rustar_align.smk")
    assert eval(_param_expr(text, "intron_max"), {"config": {"max_intron_len": 20000}}) == 20000
    assert "--alignIntronMax {params.intron_max} --alignMatesGapMax {params.intron_max} \\" in text


def test_hisat2_option():
    text = rule_file("preprocessing", "hisat2_align.smk")
    assert eval(_param_expr(text, "max_intron"), {"config": {"max_intron_len": 20000}}) == 20000
    # both rules (paired and single-end), every hisat2 call
    assert text.count('max_intron=config["max_intron_len"]') == 2
    calls = re.findall(r"^\s+hisat2 -x .*?(?=\| \\)", text, re.M | re.S)
    assert len(calls) == 4
    assert all("--dta --max-intronlen {params.max_intron} -p" in c for c in calls)


def test_bam2hints_option():
    text = rule_file("genemark", "bam2hints.smk")
    assert eval(_param_expr(text, "max_intron"), {"config": {"max_intron_len": 20000}}) == 20000
    assert "--maxintronlen={params.max_intron} \\" in text


def test_bam2hints_is_the_only_bam2hints_call():
    """Every bam2hints call of BRAKER4 gets the limit: the bam2hints rule and,
    inside GeneMark-ETP, the wrapper of the shadow tree."""
    calls = []
    for folder, _, files in os.walk(os.path.join(ROOT, "rules")):
        for name in files:
            text = open(os.path.join(folder, name)).read()
            if re.search(r"^\s+bam2hints \\$", text, re.M):
                calls.append(name)
    assert calls == ["bam2hints.smk"]


@pytest.mark.parametrize("path", [("genemark", "run_genemark_etp.smk"),
                                  ("genemark", "run_genemark_etp_isoseq.smk")])
def test_etp_rules(path):
    text = rule_file(*path)
    expr = _param_expr(text, "shadow_opts")
    assert eval(expr, {"config": {"max_intron_len": 20000}}) == "--bam2hints-maxintronlen 20000"
    assert eval(expr, {"config": {"min_intron_len": 15, "max_intron_len": 20000}}) == \
        "--bam2hints-minintronlen 15 --bam2hints-maxintronlen 20000"
    assert eval(_param_expr(text, "max_intron_len"), {"config": {"max_intron_len": 20000}}) == 20000
    assert "make_prothint_shadow.sh {params.shadow_opts} $SHADOW_DIR" in text
    # warnings when the shadow tree cannot be made
    assert 'if [ -n "{params.min_intron_len}" ]; then' in text
    assert "if [ {params.max_intron_len} -ne 350000 ]; then" in text
    assert "introns up to 350,000 bp, not {params.max_intron_len}" in text


def _etp_fallback_block(path, min_intron_len, max_intron_len):
    """The else branch of the shadow-tree step, run with bash."""
    text = rule_file(*path)
    start = text.index('            GMETP=gmetp.pl\n')
    end = text.index("\n        fi\n", text.index("-ne 350000", start))
    block = text[start:end]
    for key, value in {"{params.min_intron_len}": min_intron_len,
                       "{params.max_intron_len}": str(max_intron_len),
                       "{log}": "/dev/stdout"}.items():
        block = block.replace(key, value)
    r = subprocess.run(["bash", "-euc", block], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.mark.parametrize("path", [("genemark", "run_genemark_etp.smk"),
                                  ("genemark", "run_genemark_etp_isoseq.smk")])
def test_etp_warnings_without_shadow_tree(path):
    out = _etp_fallback_block(path, "", 500000)
    assert "max_intron_len: GeneMark-ETP runs its own bam2hints" in out
    assert "not 500000" in out and "min_intron_len" not in out
    out = _etp_fallback_block(path, "20", 350000)
    assert "min_intron_len: GeneMark-ETP" in out and "max_intron_len" not in out


def test_varus_rule_passes_setting_only_when_set():
    text = rule_file("preprocessing", "run_varus.smk")
    expr = _param_expr(text, "max_intron_len")
    assert eval(expr, {"config": {"max_intron_len": 500000, "max_intron_len_set": False}}) == ""
    assert eval(expr, {"config": {"max_intron_len": 20000, "max_intron_len_set": True}}) == 20000
    assert eval(expr, {"config": {"max_intron_len": 500000, "max_intron_len_set": True}}) == 500000
    assert '"{params.max_intron_len}" \\\n            {params.fastq_libs}' in text


@pytest.mark.parametrize("path", [("postprocessing", "collect_results.smk"),
                                  ("postprocessing", "addon.smk")])
def test_report_rules_pass_setting(path):
    text = rule_file(*path)
    assert 'max_intron_len=config["max_intron_len"]' in text
    assert '--max-intron-len "{params.max_intron_len}"' in text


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


def _wrapper_call(tmp, src, *opts):
    r = subprocess.run(["bash", SHADOW, *opts, str(tmp / "sh"), str(src)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    wrapper = tmp / "sh" / "bam2hints"
    assert not os.path.islink(wrapper) and os.access(wrapper, os.X_OK)
    out = subprocess.run([str(wrapper), "--intronsonly", "--in=a.bam", "--out=b.gff"],
                         capture_output=True, text=True)
    assert "[BRAKER4 bam2hints wrapper]" in out.stderr
    assert os.path.islink(tmp / "sh" / "gmetp.pl")
    return r.stdout, out.stdout.strip()


def test_shadow_max_only(etp_tree):
    tmp, src = etp_tree
    log, out = _wrapper_call(tmp, src, "--bam2hints-maxintronlen", "20000")
    assert out == "real --intronsonly --in=a.bam --out=b.gff --maxintronlen=20000"
    assert "[INFO] bam2hints in GeneMark-ETP: --maxintronlen=20000" in log


@pytest.mark.parametrize("opts", [
    ["--bam2hints-minintronlen", "20", "--bam2hints-maxintronlen", "20000"],
    ["--bam2hints-maxintronlen", "20000", "--bam2hints-minintronlen", "20"]])
def test_shadow_min_and_max(etp_tree, opts):
    tmp, src = etp_tree
    _, out = _wrapper_call(tmp, src, *opts)
    assert out == "real --intronsonly --in=a.bam --out=b.gff --minintronlen=20 --maxintronlen=20000"


@pytest.mark.parametrize("value", ["", "x1", "-5"])
def test_shadow_max_needs_number(etp_tree, value):
    tmp, src = etp_tree
    r = subprocess.run(["bash", SHADOW, "--bam2hints-maxintronlen", value, str(tmp / "sh"), str(src)],
                       capture_output=True, text=True)
    assert r.returncode == 1 and "--bam2hints-maxintronlen needs a number" in r.stderr


def test_shadow_without_bam2hints_warns(etp_tree):
    tmp, src = etp_tree
    (src / "bam2hints").unlink()
    r = subprocess.run(["bash", SHADOW, "--bam2hints-maxintronlen", "20000", str(tmp / "sh"), str(src)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "keeps the intron limits of bam2hints (32 to 350,000 bp)" in r.stderr


# ------------------------------------------------------------ report

def test_report_hisat2_limit(tmp_path):
    (tmp_path / "software_versions.tsv").write_text("HISAT2\t2.2.1\nSAMtools\t1.21\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1", max_intron_len="20000")
    assert ("with the --dta flag for downstream transcript assembly compatibility and introns "
            "up to 20,000 bp (--max-intronlen 20000). Alignments were sorted") in t


def test_report_rustar_limit(tmp_path):
    (tmp_path / "software_versions.tsv").write_text("rustar-aligner\t0.2.0 (32fbbc1)\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1", max_intron_len=500000)
    assert ("which adds the XS strand tag to spliced reads. Introns and the gap between mates "
            "were limited to 500,000 bp (--alignIntronMax 500000 --alignMatesGapMax 500000). "
            "rustar-aligner sorted") in t


def test_report_bam2hints_limit(tmp_path):
    (tmp_path / "bam2hints.gff").write_text("c\tb2h\tintron\t1\t100\t1\t+\t.\tmult=3\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1", max_intron_len="20000")
    assert ("using bam2hints from AUGUSTUS (Stanke et al., 2008), which discarded alignments "
            "with introns longer than 20,000 bp (--maxintronlen=20000). Strand") in t


def test_report_without_limit(tmp_path):
    (tmp_path / "software_versions.tsv").write_text(
        "HISAT2\t2.2.1\nrustar-aligner\t0.2.0 (32fbbc1)\n")
    (tmp_path / "bam2hints.gff").write_text("c\tb2h\tintron\t1\t100\t1\t+\t.\tmult=3\n")
    t = gr.generate_methods_text(str(tmp_path), "BRAKER1")
    assert "intronlen" not in t and "alignIntronMax" not in t
    assert "compatibility. Alignments were sorted" in t
    assert "spliced reads. rustar-aligner sorted" in t
    assert "(Stanke et al., 2008). Strand" in t


def test_report_cli_accepts_setting(tmp_path):
    (tmp_path / "software_versions.tsv").write_text("HISAT2\t2.2.1\n")
    for value in ("20000", ""):
        r = subprocess.run([sys.executable, os.path.join(SCRIPTS, "generate_report.py"),
                            "-d", str(tmp_path), "-o", str(tmp_path / "out"), "-s", "s",
                            "--mode", "et", "--max-intron-len", value],
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        html = (tmp_path / "out" / "braker_report.html").read_text()
        assert ("--max-intronlen 20000" in html) is (value == "20000")


# ------------------------------------------------------------ Snakemake dry run

def _sample(tmp_path, params):
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 50 + "\n")
    for name in ("r1.fq.gz", "r2.fq.gz"):
        with gzip.open(tmp_path / name, "wt") as fh:
            fh.write("@r\nACGT\n+\nIIII\n")
    pd.DataFrame([{"sample_name": "s1", "genome": str(genome), "genome_masked": str(genome),
                   "fastq_r1": str(tmp_path / "r1.fq.gz"), "fastq_r2": str(tmp_path / "r2.fq.gz"),
                   "busco_lineage": "eukaryota_odb12"}]).to_csv(tmp_path / "samples.csv", index=False)
    (tmp_path / "config.ini").write_text(
        "[paths]\nsamples_file = samples.csv\naugustus_config_path = augustus_config\n"
        "[PARAMS]\nskip_busco = 1\n" + params)


def _dry_run(tmp_path, **env):
    pytest.importorskip("snakemake")
    full_env = dict(os.environ, BRAKER4_CONFIG=str(tmp_path / "config.ini"),
                    BRAKER4_CPUS_PER_TASK="2", BRAKER4_MEM_OF_NODE="4000",
                    BRAKER4_MAX_RUNTIME="60", **env)
    return subprocess.run([sys.executable, "-m", "snakemake", "--snakefile", SNAKEFILE,
                           "--cores", "2", "--nolock", "-n", "-p"],
                          cwd=tmp_path, env=full_env, capture_output=True, text=True)


def test_dry_run_rustar_default(tmp_path):
    _sample(tmp_path, "rnaseq_aligner = rustar\n")
    r = _dry_run(tmp_path)
    assert r.returncode == 0, r.stderr[-2000:]
    assert "WARNING: rnaseq_aligner = rustar with max_intron_len at its default" in r.stderr
    assert "--alignIntronMax 500000 --alignMatesGapMax 500000 \\" in r.stdout
    assert "--maxintronlen=500000 \\" in r.stdout


def test_dry_run_hisat2_set(tmp_path):
    _sample(tmp_path, "")
    r = _dry_run(tmp_path, BRAKER4_MAX_INTRON_LEN="20000")
    assert r.returncode == 0, r.stderr[-2000:]
    assert "max_intron_len at its default" not in r.stderr
    assert "introns up to 20,000 bp (max_intron_len)" in r.stdout
    assert r.stdout.count("--dta --max-intronlen 20000 -p") == 3
    assert "--maxintronlen=20000 \\" in r.stdout


def test_dry_run_refuses_bad_value(tmp_path):
    _sample(tmp_path, "min_intron_len = 25\n")
    r = _dry_run(tmp_path, BRAKER4_MAX_INTRON_LEN="25")
    assert r.returncode != 0
    assert "max_intron_len (25) must be greater than min_intron_len (25)" in r.stdout + r.stderr

"""
Tests for the GeneMark gene set that TSEBRA merges with AUGUSTUS in ES, EP
and ET mode.

braker.pl (sub merge_transcript_sets) forces AUGUSTUS plus filterGenemark.pl's
f.multi_anchored.gtf and f.single_anchored.gtf in ET/EP mode. BRAKER4 used to
force genemark.f.good.gtf instead, the AUGUSTUS training set that
filterGenemark.pl and the padding step fill up to 4000 genes with
unsupported GeneMark genes; on an intron-poor yeast genome that put about
1400 unsupported GeneMark genes into braker.gtf.

The shell blocks of rules filter_genemark and run_tsebra are cut out of the
.smk files, formatted the way Snakemake formats them, and run with bash
(set -euo pipefail, as Snakemake does). filterGenemark.pl, sortGeneMark.py,
tsebra.py and rename_gtf.py are fakes on PATH; scripts/pad_training_genes.py,
scripts/single_cds_hints.py, scripts/restore_genemark_codons.py and
scripts/report_citations.sh are the real ones. All data is synthetic.
"""

import os
import re
import stat
import subprocess
import sys
import types

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS = os.path.join(ROOT, "scripts")
FILTER_SMK = os.path.join(ROOT, "rules", "genemark", "filter_genemark.smk")
TSEBRA_SMK = os.path.join(ROOT, "rules", "postprocessing", "run_tsebra.smk")


def _shell_block(path, rule):
    text = open(path).read()
    start = text.index(f"rule {rule}:")
    m = re.compile(r'shell:\s*\n\s*r"""(.*?)"""', re.S).search(text, start)
    return m.group(1)


def _write_exe(path, content):
    path.write_text(content)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


# filterGenemark.pl stand-in. The gene_id says which file a gene goes to:
#   *multi*   multi-exon, all introns supported -> good + multi_anchored
#   *single*  single-exon, start+stop supported -> good + single_anchored
#             (CDS row only, as the real add_single_cds writes it)
#   *pick*    single-exon gene chosen for training without start/stop
#             support (as add_single_cds does in ET mode) -> good only
#             (CDS row only)
#   *dropped*  complete single-exon gene that the real add_single_cds
#             writes to neither file when enough genes are anchored
#   anything else (unsupported)                  -> bad
# The anchored files are opened in append mode, as in the real script.
_FAKE_FILTER = r'''#!/usr/bin/env python3
import re, sys
args = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if "=" in a)
stem = args["output"][:-4] if args["output"].endswith(".gtf") else args["output"]
genes = {}
for line in open(args["genemark"]):
    m = re.search(r'gene_id "([^"]+)"', line)
    if m:
        genes.setdefault(m.group(1), []).append(line)
open(stem + ".gtf", "w").writelines(l for ls in genes.values() for l in ls)
import os
open(os.environ["FAKE_FILTER_ARGS"], "w").write("\n".join(sys.argv[1:]) + "\n")
if "singleCDSfile" in args:
    open(os.environ["FAKE_FILTER_ARGS"] + ".singlecds", "w").write(open(args["singleCDSfile"]).read())
with open(os.environ["FAKE_FILTER_FEATURES"], "w") as fh:
    fh.write("\n".join(sorted({l.split("\t")[2] for l in open(args["hints"]) if "\t" in l})) + "\n")
with open(stem + ".f.good.gtf", "w") as good, open(stem + ".f.bad.gtf", "w") as bad, \
     open(stem + ".f.multi_anchored.gtf", "a") as multi, \
     open(stem + ".f.single_anchored.gtf", "a") as single:
    for g, ls in genes.items():
        if "multi" in g:
            good.writelines(ls); multi.writelines(ls)
        elif "single" in g:
            cds = [l for l in ls if l.split("\t")[2] == "CDS"]
            good.writelines(cds); single.writelines(cds)
        elif "pick" in g:
            good.writelines(l for l in ls if l.split("\t")[2] == "CDS")
        elif "dropped" in g:
            pass
        else:
            bad.writelines(ls)
'''

# tsebra.py stand-in: records its arguments, writes the union of all inputs
_FAKE_TSEBRA = r'''#!/usr/bin/env python3
import os, sys
a = sys.argv[1:]
open(os.environ["FAKE_TSEBRA_ARGS"], "w").write("\n".join(a) + "\n")
files = []
for flag in ("--keep_gtf", "--gtf"):
    if flag in a:
        files += a[a.index(flag) + 1].split(",")
with open(a[a.index("--out") + 1], "w") as out:
    for f in files:
        out.write(open(f).read())
'''

_FAKE_RENAME = r'''#!/usr/bin/env python3
import shutil, sys
a = sys.argv[1:]
shutil.copy(a[a.index("--gtf") + 1], a[a.index("--out") + 1])
'''


def _gm_gene(gid, exons, strand="+", seq="chr1"):
    """GeneMark-style GTF rows (CDS + start/stop codon) of one gene."""
    tid = f"{gid}.t1"
    attr = f'gene_id "{gid}"; transcript_id "{tid}";'
    rows = []
    lo, hi = exons[0][0], exons[-1][1]
    start = (lo, lo + 2) if strand == "+" else (hi - 2, hi)
    stop = (hi - 2, hi) if strand == "+" else (lo, lo + 2)
    rows.append(f"{seq}\tGeneMark.hmm3\tstart_codon\t{start[0]}\t{start[1]}\t.\t{strand}\t0\t{attr}\n")
    for a, b in exons:
        rows.append(f"{seq}\tGeneMark.hmm3\tCDS\t{a}\t{b}\t.\t{strand}\t0\t{attr}\n")
    rows.append(f"{seq}\tGeneMark.hmm3\tstop_codon\t{stop[0]}\t{stop[1]}\t.\t{strand}\t0\t{attr}\n")
    return rows


GENEMARK = (
    _gm_gene("multi_1", [(100, 300), (400, 600)])
    + _gm_gene("single_1", [(1000, 1299)])
    + _gm_gene("pad_1", [(2000, 2100), (2200, 2300), (2400, 2500)])
    + _gm_gene("pad_2", [(3000, 3299)], strand="-")
)

AUGUSTUS = (
    'chr1\tAUGUSTUS\tgene\t5000\t5299\t.\t+\t.\tg1\n'
    'chr1\tAUGUSTUS\ttranscript\t5000\t5299\t.\t+\t.\tg1.t1\n'
    'chr1\tAUGUSTUS\tCDS\t5000\t5296\t.\t+\t0\ttranscript_id "g1.t1"; gene_id "g1";\n'
)


@pytest.fixture
def env(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    bindir = tmp_path / "bin"
    bindir.mkdir()
    _write_exe(bindir / "filterGenemark.pl", _FAKE_FILTER)
    _write_exe(bindir / "sortGeneMark.py", "#!/bin/sh\ncat \"$1\"\n")
    _write_exe(bindir / "tsebra.py", _FAKE_TSEBRA)
    _write_exe(bindir / "rename_gtf.py", _FAKE_RENAME)
    # run_tsebra calls rename_gtf.py by its container path
    tsebra_cfg = "/opt/TSEBRA/config/braker3.cfg"

    s = "output/s"
    os.makedirs(f"{s}/GeneMark-EP", exist_ok=True)
    os.makedirs(f"{s}/genemark", exist_ok=True)
    os.makedirs("logs", exist_ok=True)
    open(f"{s}/GeneMark-EP/genemark.gtf", "w").writelines(GENEMARK)
    # GeneMark-format EP hints, as prepare_genemark_hints_ep writes them
    open(f"{s}/hints.gff", "w").write(
        "chr1\tProtHint\tintron\t301\t399\t3\t+\t.\tsrc=P;mult=3;\n"
        "chr1\tProtHint\tstart_codon\t1000\t1002\t2\t+\t0\tsrc=P;mult=2;\n"
        "chr1\tProtHint\tstop_codon\t1297\t1299\t2\t+\t0\tsrc=P;mult=2;\n")
    open(f"{s}/augustus.hints.fixed.gtf", "w").write(AUGUSTUS)
    open(f"{s}/genome.fa.fai", "w").write("chr1\t10000\t6\t60\t61\n")

    def run(block, ns):
        text = block.format(**ns)
        # rename_gtf.py and the TSEBRA cfg sit at container paths
        text = text.replace("/opt/TSEBRA/bin/rename_gtf.py", "rename_gtf.py")
        text = text.replace(f"if [ ! -f \"$TSEBRA_CFG\" ]; then", "if false; then")
        e = dict(os.environ)
        e["PATH"] = str(bindir) + os.pathsep + e["PATH"]
        e["FAKE_TSEBRA_ARGS"] = str(tmp_path / "tsebra_args.txt")
        e["FAKE_FILTER_FEATURES"] = str(tmp_path / "filter_features.txt")
        e["FAKE_FILTER_ARGS"] = str(tmp_path / "filter_args.txt")
        return subprocess.run(["bash", "-c", "set -euo pipefail; " + text],
                              capture_output=True, text=True, env=e)

    def filter_genemark(mode, cds_hints_source=""):
        out = types.SimpleNamespace(
            good_gtf=f"{s}/genemark/genemark.f.good.gtf",
            bad_gtf=f"{s}/genemark/genemark.f.bad.gtf",
            anchored_gtf=f"{s}/genemark/genemark.f.anchored.gtf",
            stats=f"{s}/genemark/genemark.average_gene_length.out")
        ns = dict(
            input=types.SimpleNamespace(gtf=f"{s}/GeneMark-EP/genemark.gtf",
                                        hints=f"{s}/hints.gff",
                                        cds_hints_source=cds_hints_source),
            output=out, params=types.SimpleNamespace(mode=mode),
            log="logs/filter_genemark.log", script_dir=SCRIPTS,
            wildcards=types.SimpleNamespace(sample="s"))
        proc = run(_shell_block(FILTER_SMK, "filter_genemark"), ns)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        return out

    def run_tsebra(mode):
        aug = f"{s}/augustus.hints.fixed.gtf"
        inp = types.SimpleNamespace(
            augustus_gtf=aug, genemark_gtf=aug, training_gtf=aug,
            keep_genes=f"{s}/genemark/genemark.f.good.gtf",
            anchored_genes=f"{s}/genemark/genemark.f.anchored.gtf",
            hintsfile=f"{s}/hints.gff", genome_fai=f"{s}/genome.fa.fai")
        out = types.SimpleNamespace(braker_merged_gtf=f"{s}/braker.tsebra.raw.gtf",
                                    tsebra_log=f"{s}/tsebra.log")
        ns = dict(input=inp, output=out,
                  params=types.SimpleNamespace(mode=mode, filter_se="auto"),
                  script_dir=SCRIPTS, wildcards=types.SimpleNamespace(sample="s"))
        proc = run(_shell_block(TSEBRA_SMK, "run_tsebra"), ns)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        args = (tmp_path / "tsebra_args.txt").read_text().split("\n")
        keep = args[args.index("--keep_gtf") + 1].split(",")
        return keep, open(out.braker_merged_gtf).read()

    return types.SimpleNamespace(filter_genemark=filter_genemark, run_tsebra=run_tsebra,
                                 s=s, tmp=tmp_path)


def _genes(text):
    return set(re.findall(r'gene_id "([^"]+)"', text))


@pytest.mark.parametrize("mode", ["ep", "et"])
def test_ep_et_merge_only_anchored_genes(env, mode):
    out = env.filter_genemark(mode)
    # the training set is padded with the unsupported genes ...
    assert _genes(open(out.good_gtf).read()) == {"multi_1", "single_1", "pad_1", "pad_2"}
    # ... the anchored set is not
    assert _genes(open(out.anchored_gtf).read()) == {"multi_1", "single_1"}

    keep, merged = env.run_tsebra(mode)
    assert keep == [f"{env.s}/augustus.hints.fixed.gtf", out.anchored_gtf]
    assert _genes(merged) == {"g1", "multi_1", "single_1"}


def test_single_anchored_genes_get_codon_rows_back(env):
    out = env.filter_genemark("ep")
    rows = [l.split("\t") for l in open(out.anchored_gtf) if 'gene_id "single_1"' in l]
    assert sorted(r[2] for r in rows) == ["CDS", "start_codon", "stop_codon"]


def test_stale_anchored_files_are_not_appended_to(env):
    stem = f"{env.s}/genemark/_filtergenemark"
    # left over from an interrupted earlier attempt
    open(f"{stem}.f.multi_anchored.gtf", "w").writelines(_gm_gene("stale_multi", [(7000, 7100), (7200, 7300)]))
    open(f"{stem}.f.single_anchored.gtf", "w").writelines(_gm_gene("stale_single", [(8000, 8299)])[1:2])
    out = env.filter_genemark("ep")
    assert _genes(open(out.anchored_gtf).read()) == {"multi_1", "single_1"}
    for suffix in ("gtf", "f.multi_anchored.gtf", "f.single_anchored.gtf"):
        assert not os.path.exists(f"{stem}.{suffix}")
    # each anchored gene appears once
    cds = [l for l in open(out.anchored_gtf) if "\tCDS\t" in l]
    assert len(cds) == 3


def test_no_anchored_genes_merges_augustus_only(env):
    open(f"{env.s}/GeneMark-EP/genemark.gtf", "w").writelines(
        _gm_gene("pad_1", [(2000, 2100), (2200, 2300)]))
    out = env.filter_genemark("ep")
    assert os.path.getsize(out.anchored_gtf) == 0
    keep, merged = env.run_tsebra("ep")
    assert keep == [f"{env.s}/augustus.hints.fixed.gtf"]
    assert _genes(merged) == {"g1"}


def test_es_merges_all_genemark_genes(env):
    out = env.filter_genemark("es")
    assert os.path.getsize(out.anchored_gtf) == 0
    keep, merged = env.run_tsebra("es")
    assert keep == [f"{env.s}/augustus.hints.fixed.gtf", out.good_gtf]
    assert _genes(merged) == {"g1", "multi_1", "single_1", "pad_1", "pad_2"}


def test_filter_sees_start_stop_under_augustus_names(env):
    """filterGenemark.pl reads 'start'/'stop' only; the EP hints say
    'start_codon'/'stop_codon' and must be renamed for the filter. The
    hints file itself stays unchanged (GeneMark-EP+ reads it too)."""
    env.filter_genemark("ep")
    feats = (env.tmp / "filter_features.txt").read_text().split()
    assert feats == ["intron", "start", "stop"]
    assert "start_codon" in open(f"{env.s}/hints.gff").read()
    assert not os.path.exists(f"{env.s}/genemark/_filtergenemark.hints.gff")



def test_padding_recovers_genes_filter_left_out(env):
    """A complete single-exon gene that filterGenemark.pl writes to neither
    file is a padding candidate; it reaches the training set with its
    codon rows, never the anchored set."""
    open(f"{env.s}/GeneMark-EP/genemark.gtf", "a").writelines(
        _gm_gene("dropped_1", [(4000, 4299)]))
    out = env.filter_genemark("ep")
    good = open(out.good_gtf).read()
    assert "dropped_1" in _genes(good)
    rows = sorted(l.split("\t")[2] for l in good.splitlines() if '"dropped_1"' in l)
    assert rows == ["CDS", "start_codon", "stop_codon"]
    assert "dropped_1" not in _genes(open(out.anchored_gtf).read())
    assert "pad_training_genes: added" in open("logs/filter_genemark.log").read()


def test_et_merges_single_exon_training_genes_not_padding(env):
    """ET: the single-exon genes filterGenemark.pl chose for training are
    merged (no start/stop hints exist to anchor any); genes added by the
    padding (pad_2, single-exon) are not."""
    open(f"{env.s}/GeneMark-EP/genemark.gtf", "a").writelines(
        _gm_gene("pick_1", [(5000, 5299)]))
    out = env.filter_genemark("et")
    anchored = open(out.anchored_gtf).read()
    assert _genes(anchored) == {"multi_1", "single_1", "pick_1"}
    assert "pad_2" in _genes(open(out.good_gtf).read())
    rows = sorted(l.split("\t")[2] for l in anchored.splitlines() if '"pick_1"' in l)
    assert rows == ["CDS", "start_codon", "stop_codon"]
    assert "ET: 1 single-exon training genes" in open("logs/filter_genemark.log").read()
    keep, merged = env.run_tsebra("et")
    assert _genes(merged) == {"g1", "multi_1", "single_1", "pick_1"}


def test_ep_does_not_merge_unanchored_single_exon_genes(env):
    open(f"{env.s}/GeneMark-EP/genemark.gtf", "a").writelines(
        _gm_gene("pick_1", [(5000, 5299)]))
    out = env.filter_genemark("ep")
    assert _genes(open(out.anchored_gtf).read()) == {"multi_1", "single_1"}
    assert "pick_1" in _genes(open(out.good_gtf).read())


def test_add_single_exon_script(tmp_path):
    good = tmp_path / "good.gtf"
    merge = tmp_path / "merge.gtf"
    good.write_text("".join(
        _gm_gene("m", [(100, 200), (300, 400)])          # multi-exon: not added
        + [_gm_gene("a", [(1000, 1299)])[1]]               # already merged
        + [_gm_gene("s", [(2000, 2299)])[1]]))             # added (CDS row only)
    merge.write_text(_gm_gene("a", [(1000, 1299)])[1])
    proc = subprocess.run([sys.executable, os.path.join(SCRIPTS, "add_single_exon_to_merge_set.py"),
                           str(good), str(merge)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "1"
    text = merge.read_text()
    assert text.count('gene_id "a"') == 1
    assert _genes(text) == {"a", "s"}


def test_et_passes_single_cds_hints_to_filter(env):
    """ET: single-exon CDSpart groups of hintsfile.gff go to
    filterGenemark.pl --singleCDSfile as a tab-separated file."""
    hf = f"{env.s}/hintsfile.gff"
    open(hf, "w").write(
        "chr1\tb2h\tintron\t301\t399\t3\t+\t.\tsrc=E;mult=3;\n"
        "chr1\tc2h\tCDSpart\t1003\t1296\t1\t+\t0\tsrc=M;grp=B1;pri=4\n"
        "chr1\tc2h\tCDSpart\t103\t300\t1\t+\t0\tsrc=M;grp=B2;pri=4\n"
        "chr1\tc2h\tCDSpart\t400\t597\t1\t+\t0\tsrc=M;grp=B2;pri=4\n")
    env.filter_genemark("et", cds_hints_source=hf)
    args = (env.tmp / "filter_args.txt").read_text().split()
    arg = [a for a in args if a.startswith("--singleCDSfile=")]
    assert len(arg) == 1
    rows = (env.tmp / "filter_args.txt.singlecds").read_text().splitlines()
    assert [r.split("\t")[:7] for r in rows] == [
        ["chr1", "c2h", "CDSpart", "1003", "1296", ".", "+"]]
    # temporary file removed
    assert not os.path.exists(arg[0].split("=", 1)[1])
    assert "Single-exon CDSpart hints for filterGenemark.pl: 1" in open("logs/filter_genemark.log").read()


def test_ep_does_not_pass_single_cds_hints(env):
    env.filter_genemark("ep")
    args = (env.tmp / "filter_args.txt").read_text()
    assert "--singleCDSfile" not in args


# ------------------------------------------------------------ get_tsebra_inputs

def _tsebra_inputs(mode):
    text = open(TSEBRA_SMK).read()
    start = text.index("def get_tsebra_inputs")
    end = text.index("rule run_tsebra:")
    ns = {"get_effective_mode": lambda s: mode,
          "get_augustus_hintsfile": lambda s: f"output/{s}/hintsfile.gff",
          "with_mode_decisions": lambda w, d: d}
    exec(compile(text[start:end], TSEBRA_SMK, "exec"), ns)
    return ns["get_tsebra_inputs"](types.SimpleNamespace(sample="s"))


@pytest.mark.parametrize("mode", ["es", "ep", "et"])
def test_inputs_list_both_genemark_sets(mode):
    inp = _tsebra_inputs(mode)
    assert inp["keep_genes"] == "output/s/genemark/genemark.f.good.gtf"
    assert inp["anchored_genes"] == "output/s/genemark/genemark.f.anchored.gtf"


@pytest.mark.parametrize("mode", ["etp", "isoseq", "dual"])
def test_inputs_etp_modes_do_not_use_filter_genemark(mode):
    inp = _tsebra_inputs(mode)
    assert "genemark/genemark.f" not in inp["keep_genes"]
    assert "genemark/genemark.f" not in inp["anchored_genes"]

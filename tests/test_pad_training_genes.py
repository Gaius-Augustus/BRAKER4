"""
Tests for scripts/pad_training_genes.py and scripts/single_cds_hints.py,
the two steps of filter_genemark that build the AUGUSTUS training set in ET
and EP mode beyond filterGenemark.pl. All data is synthetic.
"""

import os
import subprocess
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS = os.path.join(ROOT, "scripts")
sys.path.insert(0, SCRIPTS)

import pad_training_genes as ptg  # noqa: E402
import single_cds_hints as sch  # noqa: E402


def _gene(gid, exons, strand="+", codons=True):
    """GeneMark-style rows of one gene (CDS include the stop codon)."""
    attr = f'gene_id "{gid}"; transcript_id "{gid}.t";'
    lo, hi = exons[0][0], exons[-1][1]
    rows = []
    if codons:
        st = (lo, lo + 2) if strand == "+" else (hi - 2, hi)
        rows.append(f"chr1\tGeneMark.hmm3\tstart_codon\t{st[0]}\t{st[1]}\t.\t{strand}\t0\t{attr}\n")
    for a, b in exons:
        rows.append(f"chr1\tGeneMark.hmm3\tCDS\t{a}\t{b}\t.\t{strand}\t0\t{attr}\n")
    if codons:
        sp = (hi - 2, hi) if strand == "+" else (lo, lo + 2)
        rows.append(f"chr1\tGeneMark.hmm3\tstop_codon\t{sp[0]}\t{sp[1]}\t.\t{strand}\t0\t{attr}\n")
    return rows


def _intron(a, b, strand="+"):
    return f"chr1\tProtHint\tintron\t{a}\t{b}\t1\t{strand}\t.\tsrc=P;mult=1;\n"


def _codon(kind, a, strand="+"):
    return f"chr1\tProtHint\t{kind}\t{a}\t{a + 2}\t1\t{strand}\t0\tsrc=P;mult=1;\n"


def _ids(path):
    return list(ptg.load(path).keys())


def _run_pad(tmp_path, good, bad, genemark, n, hints=(), seed=1):
    paths = {}
    for name, rows in (("good", good), ("bad", bad), ("gm", genemark), ("hints", hints)):
        paths[name] = tmp_path / f"{name}.gtf"
        paths[name].write_text("".join(rows))
    proc = subprocess.run(
        [sys.executable, os.path.join(SCRIPTS, "pad_training_genes.py"),
         "--genemark", str(paths["gm"]), "--hints", str(paths["hints"]),
         "--goodGenes", str(paths["good"]),
         "--badGenes", str(paths["bad"]), "--N", str(n), "--seed", str(seed)],
        capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return _ids(paths["good"]), _ids(paths["bad"]), proc.stderr


# --------------------------------------------------------- pad_training_genes

def test_support_ranks_first(tmp_path):
    good = _gene("a", [(1, 300)])
    weak = _gene("weak", [(1000, 1100), (1200, 1300)])
    strong = _gene("strong", [(2000, 2100), (2200, 2300)])
    hints = [_intron(2101, 2199), _intron(1101, 1150)]   # 2nd: not the gene's intron
    g, b, _ = _run_pad(tmp_path, good, weak + strong, good + weak + strong, n=2, hints=hints)
    assert g == ["a", "strong"]
    assert b == ["weak"]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_start_stop_hints_count_at_the_gene_ends(tmp_path, strand):
    """+ strand: start hint at the lowest, stop at the highest position;
    - strand the other way round (filterGenemark.pl's convention)."""
    plain = _gene("plain", [(1000, 1299)], strand=strand)
    hinted = _gene("hinted", [(2000, 2299)], strand=strand)
    start_pos = 2000 if strand == "+" else 2297
    g, _, _ = _run_pad(tmp_path, [], plain + hinted, plain + hinted, n=1,
                       hints=[_codon("start", start_pos, strand)])
    assert g == ["hinted"]
    # the same hint on the other strand supports nothing
    wrong_strand = "-" if strand == "+" else "+"
    (tmp_path / "wrong.gff").write_text(_codon("start", start_pos, wrong_strand)
                                        + _codon("stop", start_pos, wrong_strand))
    gene = ptg.load(str(tmp_path / "gm.gtf"))["hinted"]
    gene.score(ptg.Hints(str(tmp_path / "wrong.gff")))
    assert gene.support == 0


def test_single_exon_before_multi_exon_at_equal_support(tmp_path):
    """The bad file lists multi-exon genes first (as filterGenemark.pl
    writes it); at zero support the single-exon gene still goes first."""
    multi = _gene("multi", [(1000, 1100), (1200, 1300)])
    single = _gene("single", [(2000, 2299)], codons=False)
    g, b, _ = _run_pad(tmp_path, [], multi + single, multi + single, n=1)
    assert g == ["single"]
    assert b == ["multi"]


def test_support_beats_exon_class(tmp_path):
    multi = _gene("multi", [(1000, 1100), (1200, 1300)])
    single = _gene("single", [(2000, 2299)], codons=False)
    g, _, _ = _run_pad(tmp_path, [], single + multi, single + multi, n=1,
                       hints=[_intron(1101, 1199)])
    assert g == ["multi"]


def test_genes_in_neither_file_become_candidates(tmp_path):
    """filterGenemark.pl's add_single_cds leaves complete single-exon genes
    out of both files when enough are anchored; they are padding
    candidates, with their CDS rows only."""
    anchored = _gene("anch", [(1, 300)])
    multi_bad = _gene("multi", [(1000, 1100), (1200, 1300)])
    left_out = _gene("left_out", [(2000, 2299)])
    g, b, _ = _run_pad(tmp_path, anchored, multi_bad,
                       anchored + multi_bad + left_out, n=2)
    assert g == ["anch", "left_out"]
    assert b == ["multi"]
    rows = [l.split("\t")[2] for l in (tmp_path / "good.gtf").read_text().splitlines()
            if '"left_out"' in l]
    assert rows == ["CDS"]


def test_left_out_genes_go_to_bad_when_target_is_met(tmp_path):
    good = _gene("a", [(1, 300)])
    left_out = _gene("left_out", [(2000, 2299)])
    g, b, err = _run_pad(tmp_path, good, [], good + left_out, n=1)
    assert g == ["a"]
    assert b == ["left_out"]
    assert "added" not in err


def test_too_few_candidates_adds_all_and_warns(tmp_path):
    bad = _gene("x", [(1000, 1299)]) + _gene("y", [(2000, 2100), (2200, 2300)])
    g, b, err = _run_pad(tmp_path, [], bad, bad, n=10)
    assert sorted(g) == ["x", "y"] and b == []
    assert "WARNING" in err


def test_ties_are_random_but_reproducible(tmp_path):
    bad = []
    for i in range(30):
        bad += _gene(f"s{i}", [(1000 * i + 1, 1000 * i + 300)])
    first, _, _ = _run_pad(tmp_path, [], bad, bad, n=10, seed=1)
    again, _, _ = _run_pad(tmp_path, [], bad, bad, n=10, seed=1)
    other, _, _ = _run_pad(tmp_path, [], bad, bad, n=10, seed=2)
    assert first == again
    assert first != [f"s{i}" for i in range(10)]   # not file order
    assert set(first) != set(other)


def test_rows_are_kept_unchanged(tmp_path):
    bad = _gene("x", [(1000, 1100), (1200, 1300)])
    _run_pad(tmp_path, [], bad, bad, n=1)
    assert (tmp_path / "good.gtf").read_text() == "".join(bad)


# ----------------------------------------------------------- single_cds_hints

def _hints(tmp_path, text):
    p = tmp_path / "hints.gff"
    p.write_text(text)
    return str(p)


def test_single_member_groups_only(tmp_path):
    p = _hints(tmp_path,
               "chr1\tc2h\tCDSpart\t103\t300\t1\t+\t0\tsrc=M;grp=A;pri=4\n"
               "chr1\tc2h\tCDSpart\t400\t597\t1\t+\t0\tsrc=M;grp=A;pri=4\n"
               "chr1\tc2h\tCDSpart\t1003\t1296\t1\t-\t0\tsrc=M;grp=B;pri=4\n"
               "chr1\tb2h\tintron\t301\t399\t3\t+\t.\tsrc=E;mult=3;\n"
               "chr1\tc2h\tCDSpart\t5003\t5296\t1\t+\t0\tsrc=M;pri=4\n")
    assert sch.single_cds_hints(p) == [("chr1", "c2h", 1003, 1296, "-", 1)]


def test_identical_hints_are_collapsed(tmp_path):
    p = _hints(tmp_path,
               "chr1\tc2h\tCDSpart\t1003\t1296\t1\t+\t0\tsrc=M;grp=A;pri=4\n"
               "chr1\tc2h\tCDSpart\t1003\t1296\t1\t+\t0\tsrc=M;grp=B;pri=4\n")
    assert sch.single_cds_hints(p) == [("chr1", "c2h", 1003, 1296, "+", 2)]


def test_start_stop_hints_disable_the_file(tmp_path):
    p = _hints(tmp_path,
               "chr1\tc2h\tCDSpart\t1003\t1296\t1\t+\t0\tsrc=M;grp=B;pri=4\n"
               "chr1\tProtHint\tstart\t1000\t1002\t1\t+\t0\tsrc=P;mult=1;\n")
    assert sch.single_cds_hints(p) == []


@pytest.mark.parametrize("text,count", [
    ("chr1\tc2h\tCDSpart\t1003\t1296\t1\t+\t0\tsrc=M;grp=B;pri=4\n", 1),
    ("chr1\tb2h\tintron\t301\t399\t3\t+\t.\tsrc=E;mult=3;\n", 0),
])
def test_cli_writes_tab_separated_file(tmp_path, text, count):
    p = _hints(tmp_path, text)
    out = tmp_path / "singlecds.hints"
    proc = subprocess.run([sys.executable, os.path.join(SCRIPTS, "single_cds_hints.py"),
                           p, str(out)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == str(count)
    if count:
        cols = out.read_text().rstrip("\n").split("\t")
        # filterGenemark.pl read_cds uses columns 1, 3, 4, 5 and 7 (1-based)
        assert cols[0] == "chr1" and cols[2] == "CDSpart"
        assert (cols[3], cols[4], cols[6]) == ("1003", "1296", "+")
    else:
        assert not out.exists()

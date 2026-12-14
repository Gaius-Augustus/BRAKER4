"""
Tests for the minimum protein length of scripts/normalize_gtf.py (-m,
[PARAMS] min_protein_length, default 10 aa).

GeneMark.hmm3 writes degenerate models that TSEBRA passes on to braker.gtf,
e.g. a 1 bp CDS (A. thaliana g23612.t1) or a start codon exon and a 6 bp exon.
Such a transcript is removed on its own; its gene goes only when no
transcript is left. The length counts after stop codon trimming.

Same synthetic setup as tests/test_normalize_gtf.py: bare IDs in column 9 of
gene and transcript lines, a poly-C genome, so no stop codon is trimmed
unless one is placed.
"""

import os
import re
import subprocess
import sys

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "normalize_gtf.py")


def _gene(chrom, start, end, strand, gid):
    return f"{chrom}\tGeneMark.hmm3\tgene\t{start}\t{end}\t.\t{strand}\t.\t{gid}\n"


def _tx(chrom, strand, gid, tid, cds):
    """Transcript line plus one exon and one CDS line per (start, end)."""
    start, end = cds[0][0], cds[-1][1]
    attr = f'transcript_id "{tid}"; gene_id "{gid}";'
    lines = [f"{chrom}\tGeneMark.hmm3\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{tid}\n"]
    for s, e in cds:
        lines.append(f"{chrom}\tGeneMark.hmm3\texon\t{s}\t{e}\t.\t{strand}\t.\t{attr}\n")
        lines.append(f"{chrom}\tGeneMark.hmm3\tCDS\t{s}\t{e}\t.\t{strand}\t0\t{attr}\n")
    return "".join(lines)


def _run(tmp_path, gtf, x1=None, min_len=None):
    genome = tmp_path / "genome.fa"
    genome.write_text(">X1\n" + (x1 or "C" * 5000) + "\n")
    inp, out, log = tmp_path / "in.gtf", tmp_path / "out.gtf", tmp_path / "norm.log"
    inp.write_text(gtf)
    cmd = [sys.executable, SCRIPT, "-g", str(genome), "-f", str(inp),
           "-o", str(out), "-l", str(log)]
    if min_len is not None:
        cmd += ["-m", str(min_len)]
    subprocess.run(cmd, capture_output=True, text=True, check=True)
    rows = [line.split("\t") for line in out.read_text().splitlines() if line]
    return rows, log.read_text()


def _tids(rows):
    out = set()
    for r in rows:
        m = re.search(r'transcript_id "([^"]+)"', r[8])
        if m:
            out.add(m.group(1))
    return out


def _gene_span(rows, gid):
    g = [r for r in rows if r[2] == "gene" and r[8].strip() == gid]
    return (int(g[0][3]), int(g[0][4])) if g else None


def test_short_isoform_removed_gene_kept(tmp_path):
    # g1.t2: 18 bp CDS = 6 aa at the end of a 100 aa isoform (cf. g24767.t3)
    gtf = (_gene("X1", 101, 400, "+", "g1")
           + _tx("X1", "+", "g1", "g1.t1", [(101, 400)])
           + _tx("X1", "+", "g1", "g1.t2", [(383, 400)]))
    rows, log = _run(tmp_path, gtf)
    assert _tids(rows) == {"g1.t1"}
    assert _gene_span(rows, "g1") == (101, 400)
    assert "SHORT g1.t2: protein of 6 aa (CDS 18 bp) < min_protein_length 10, removed" in log
    assert "Transcripts removed (protein < 10 aa): 1 (0 genes)" in log


def test_one_bp_cds_gene_removed(tmp_path):
    # g23612.t1 of A. thaliana: minus strand, 1 bp CDS
    gtf = (_gene("X1", 1001, 1004, "-", "g2") + _tx("X1", "-", "g2", "g2.t1", [(1004, 1004)])
           + _gene("X1", 2001, 2300, "+", "g3") + _tx("X1", "+", "g3", "g3.t1", [(2001, 2300)]))
    rows, log = _run(tmp_path, gtf)
    assert _tids(rows) == {"g3.t1"}
    assert not any(r[8].strip() == "g2" for r in rows if r[2] == "gene")
    assert "SHORT gene g2: no transcripts left, removed" in log
    assert "Transcripts removed (protein < 10 aa): 1 (1 genes)" in log


def test_two_exon_micro_model_removed(tmp_path):
    # start codon exon, intron, 6 bp exon: 3 aa (cf. A. thaliana g532.t1)
    gtf = _gene("X1", 101, 179, "+", "g4") + _tx("X1", "+", "g4", "g4.t1", [(101, 103), (174, 179)])
    rows, log = _run(tmp_path, gtf)
    assert rows == []
    assert "SHORT g4.t1: protein of 3 aa (CDS 9 bp)" in log


def test_threshold_is_inclusive(tmp_path):
    # 30 bp = 10 aa is kept, 27 bp = 9 aa is removed
    gtf = (_gene("X1", 101, 130, "+", "g5") + _tx("X1", "+", "g5", "g5.t1", [(101, 130)])
           + _gene("X1", 201, 227, "+", "g6") + _tx("X1", "+", "g6", "g6.t1", [(201, 227)]))
    rows, _ = _run(tmp_path, gtf)
    assert _tids(rows) == {"g5.t1"}


def test_length_counted_after_stop_trimming(tmp_path):
    # 33 bp with a TAA at the end: 30 bp after trimming = 10 aa, kept;
    # 30 bp with a TAA at the end: 27 bp = 9 aa, removed
    x1 = list("C" * 5000)
    x1[130:133] = "TAA"     # 131-133, end of g7.t1 (101-133)
    x1[227:230] = "TAA"     # 228-230, end of g8.t1 (201-230)
    gtf = (_gene("X1", 101, 133, "+", "g7") + _tx("X1", "+", "g7", "g7.t1", [(101, 133)])
           + _gene("X1", 201, 230, "+", "g8") + _tx("X1", "+", "g8", "g8.t1", [(201, 230)]))
    rows, log = _run(tmp_path, gtf, x1="".join(x1))
    assert _tids(rows) == {"g7.t1"}
    assert "SHORT g8.t1: protein of 9 aa (CDS 27 bp)" in log


def test_zero_keeps_everything(tmp_path):
    gtf = _gene("X1", 1001, 1004, "-", "g2") + _tx("X1", "-", "g2", "g2.t1", [(1004, 1004)])
    rows, log = _run(tmp_path, gtf, min_len=0)
    assert _tids(rows) == {"g2.t1"}
    assert "SHORT" not in log


def test_custom_threshold(tmp_path):
    gtf = _gene("X1", 101, 160, "+", "g9") + _tx("X1", "+", "g9", "g9.t1", [(101, 160)])
    rows, _ = _run(tmp_path, gtf, min_len=25)
    assert rows == []
    rows, _ = _run(tmp_path, gtf, min_len=20)
    assert _tids(rows) == {"g9.t1"}

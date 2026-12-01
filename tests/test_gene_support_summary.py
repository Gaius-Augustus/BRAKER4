"""
Tests for scripts/gene_support_summary.py (per-transcript evidence support).

All data is synthetic and written into tmp_path.
"""

import importlib.util
import os
import sys

import pytest

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "gene_support_summary.py")
_spec = importlib.util.spec_from_file_location("gene_support_summary", SCRIPT)
gs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gs)


# One transcript: exons 100-200 and 301-400, intron 201-300
GTF = [
    'chr1\tAUGUSTUS\texon\t100\t200\t.\t+\t.\ttranscript_id "g1.t1"; gene_id "g1";',
    'chr1\tAUGUSTUS\texon\t301\t400\t.\t+\t.\ttranscript_id "g1.t1"; gene_id "g1";',
    'chr1\tAUGUSTUS\tCDS\t100\t200\t.\t+\t0\ttranscript_id "g1.t1"; gene_id "g1";',
    'chr1\tAUGUSTUS\tCDS\t301\t400\t.\t+\t1\ttranscript_id "g1.t1"; gene_id "g1";',
]


def hint(tool, feature, start, end, attr):
    return "\t".join(["chr1", tool, feature, str(start), str(end), "1", "+", ".", attr])


def run(tmp_path, hints):
    gtf = tmp_path / "braker.gtf"
    gtf.write_text("".join(line + "\n" for line in GTF))
    hintsfile = tmp_path / "hintsfile.gff"
    hintsfile.write_text("".join(line + "\n" for line in hints))
    out = tmp_path / "gene_support.tsv"
    argv = sys.argv
    sys.argv = ["gene_support_summary.py", "-g", str(gtf), "-H", str(hintsfile), "-o", str(out)]
    try:
        gs.main()
    finally:
        sys.argv = argv
    lines = out.read_text().splitlines()
    summary = [line for line in lines if line.startswith("#")]
    table = [line.split("\t") for line in lines if not line.startswith("#")]
    row = dict(zip(table[0], table[1]))
    return summary, row


@pytest.mark.parametrize(
    "tool, src, expected",
    [
        ("b2h", "E", "rnaseq"),
        ("b2h", "W", "rnaseq"),
        ("ProtHint", "P", "protein"),
        ("ProtHint", "C", "protein"),
        ("ProtHint", "M", "protein"),
        ("c2h", "M", "protein"),
        ("manual", "M", "other"),
        ("b2h", "", "other"),
    ],
)
def test_classify_hint(tool, src, expected):
    assert gs.classify_hint(tool, src) == expected


def test_etp_chained_protein_hints_are_protein_only(tmp_path):
    """src=C (ProtHint chains) counts as protein; RNA-Seq exon columns are NA."""
    summary, row = run(tmp_path, [
        hint("ProtHint", "intron", 201, 300, "grp=prot1;src=C;pri=4;"),
        hint("ProtHint", "CDSpart", 110, 190, "grp=prot1;src=C;pri=4;"),
        hint("ProtHint", "CDSpart", 310, 390, "grp=prot1;src=C;pri=4;"),
        hint("b2h", "intron", 500, 600, "mult=3;pri=4;src=E"),  # elsewhere
    ])
    assert row["introns_sup_rnaseq"] == "0"
    assert row["introns_sup_protein"] == "1"
    assert row["introns_sup_any"] == "1"
    assert row["exons_sup_rnaseq"] == "NA"
    assert row["pct_exons_sup_rnaseq"] == "NA"
    assert row["exons_sup_protein"] == "2"
    assert row["exons_sup_any"] == "2"
    assert "#   Supported by RNA-Seq: NA (the hintsfile has no RNA-Seq hints for exons)" in summary


def test_rnaseq_intron_hint_counts_as_rnaseq(tmp_path):
    _, row = run(tmp_path, [
        hint("b2h", "intron", 201, 300, "mult=12;pri=4;src=E"),
        hint("ProtHint", "intron", 201, 300, "mult=2;pri=4;src=M"),
    ])
    assert row["introns_sup_rnaseq"] == "1"
    assert row["introns_sup_protein"] == "1"
    assert row["introns_sup_any"] == "1"


def test_ep_hintsfile_has_na_rnaseq(tmp_path):
    """Without any RNA-Seq hints the RNA-Seq columns are NA at both levels."""
    summary, row = run(tmp_path, [
        hint("ProtHint", "intron", 201, 300, "src=P;mult=4;pri=4"),
        hint("c2h", "CDSpart", 120, 180, "src=M;grp=busco1;pri=4"),
    ])
    assert row["introns_sup_rnaseq"] == "NA"
    assert row["exons_sup_rnaseq"] == "NA"
    assert row["introns_sup_protein"] == "1"
    assert row["exons_sup_protein"] == "1"
    assert row["exons_sup_any"] == "1"
    assert "#   Supported by RNA-Seq: NA (the hintsfile has no RNA-Seq hints for introns)" in summary


def test_user_m_hints_are_not_counted(tmp_path):
    _, row = run(tmp_path, [
        hint("manual", "intron", 201, 300, "src=M;pri=6"),
        hint("ProtHint", "intron", 700, 800, "src=P"),
    ])
    assert row["introns_sup_protein"] == "0"
    assert row["introns_sup_any"] == "0"

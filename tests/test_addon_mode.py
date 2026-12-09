"""
Tests for the add-on mode ([PARAMS] addon = 1): rules/postprocessing/addon.smk,
the add-on branch of the Snakefile, the mode helpers of rules/common.smk and
the methods text that scripts/generate_report.py takes over from the report
of a finished run.

The central promise of the mode is that alignment, repeat masking, GeneMark,
AUGUSTUS, TSEBRA, UTR and QC rules do not exist in it. It is tested twice:
on the include statements of the Snakefile, and on the rule list Snakemake
itself prints for a synthetic finished run (tmp_path, no real data).
"""

import gzip
import os
import re
import subprocess
import sys
import types

import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SNAKEFILE = os.path.join(ROOT, "Snakefile")
ADDON = os.path.join(ROOT, "rules", "postprocessing", "addon.smk")
COMMON = os.path.join(ROOT, "rules", "common.smk")

sys.path.insert(0, os.path.join(ROOT, "scripts"))
import generate_report as gr  # noqa: E402

# Rule files the add-on mode may load, and the rules they define.
ALLOWED_INCLUDES = {
    "rules/preprocessing/prepare_genome.smk",
    "rules/ncrna/run_barrnap.smk",
    "rules/ncrna/run_trnascan.smk",
    "rules/ncrna/run_infernal.smk",
    "rules/ncrna/run_feelnc.smk",
    "rules/postprocessing/run_fantasia.smk",
    "rules/postprocessing/export_ena_gff3.smk",
    "rules/postprocessing/addon.smk",
}
ALLOWED_RULES = {
    "all",
    "prepare_genome", "prepare_masked_genome", "create_empty_hints",
    "run_barrnap", "merge_rrna_into_gff3", "run_trnascan",
    "plan_cmscan_chunks", "run_cmscan", "merge_cmscan_chunks", "convert_infernal_to_gff3",
    "run_feelnc", "convert_feelnc_to_gff3",
    "fantasia_gpu_check", "fantasia_annotate", "fantasia_decorate_gff3",
    "fantasia_summarize",
    "export_ena_gff3",
    "addon_restore_gene_set", "addon_restore_masked_genome", "addon_collect",
}


# ---------------------------------------------------------------- Snakefile

def _addon_branch():
    text = open(SNAKEFILE).read()
    start = text.index("\nif ADDON:\n")
    end = text.index("\nelse:\n", start)
    return text[start:end], text[end:]


def test_addon_branch_includes_only_addon_rule_files():
    branch, _ = _addon_branch()
    includes = set(re.findall(r'include:\s*"([^"]+)"', branch))
    assert includes == ALLOWED_INCLUDES


def test_all_other_includes_are_in_the_else_branch():
    """No rule file of the gene prediction is included outside the branch
    that add-on mode skips."""
    text = open(SNAKEFILE).read()
    before = text[:text.index("\nif ADDON:\n")]
    assert re.findall(r'include:\s*"([^"]+)"', before) == ["rules/common.smk"]
    _, rest = _addon_branch()
    # the else branch ends where the indentation ends
    after = rest[rest.index("# Target Rule"):]
    assert not re.findall(r"^\s*include:", after, re.M)
    includes = [l for l in rest.splitlines() if re.match(r"\s*include:", l)]
    assert len(includes) > 50
    assert all(l.startswith("    ") for l in includes)
    for forbidden in ("genemark/run_genemark_es.smk", "run_augustus_hints.smk",
                      "train_augustus.smk", "run_tsebra.smk", "run_masking.smk",
                      "hisat2_align.smk", "collect_results.smk"):
        assert any(forbidden in l for l in includes), forbidden


def test_addon_env_and_config_key():
    text = open(SNAKEFILE).read()
    assert "'BRAKER4_ADDON':                          ('PARAMS', 'addon')" in text
    assert re.search(r"config\['addon'\] = config_parser\.getboolean\(\s*'PARAMS', 'addon', fallback=False", text)


# ---------------------------------------------- Snakemake on a finished run

def _finished_run(tmp_path, sample="s1", extra_columns=None):
    """A run directory as collect_results leaves it: only results/."""
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 50 + "\n")
    proteins = tmp_path / "proteins.fa"
    proteins.write_text(">p1\nMKV\n")
    columns = {"sample_name": sample, "genome": str(genome), "genome_masked": str(genome),
               "protein_fasta": str(proteins), "busco_lineage": "eukaryota_odb12"}
    columns.update(extra_columns or {})
    pd.DataFrame([columns]).to_csv(tmp_path / "samples.csv", index=False)
    results = tmp_path / "output" / sample / "results"
    (results / "quality_control").mkdir(parents=True)
    for name in ("braker.gtf", "braker.gff3", "braker.aa", "braker.codingseq"):
        with gzip.open(results / (name + ".gz"), "wt") as fh:
            fh.write("")
    (results / "gene_support.tsv").write_text("transcript_id\tintrons_sup_any\texons_sup_any\n")
    (results / ".done").write_text("")
    (tmp_path / "config.ini").write_text(
        "[paths]\nsamples_file = samples.csv\naugustus_config_path = augustus_config\n"
        "[PARAMS]\nskip_busco = 1\n")
    return results


def _snakemake(tmp_path, *args, **env):
    pytest.importorskip("snakemake")
    full_env = dict(os.environ, BRAKER4_CONFIG=str(tmp_path / "config.ini"),
                    BRAKER4_CPUS_PER_TASK="2", BRAKER4_MEM_OF_NODE="4000",
                    BRAKER4_MAX_RUNTIME="60", **env)
    return subprocess.run([sys.executable, "-m", "snakemake", "--snakefile", SNAKEFILE,
                           "--cores", "2", "--nolock", *args],
                          cwd=tmp_path, env=full_env, capture_output=True, text=True)


def _jobs(stdout):
    block = stdout[stdout.index("Job stats:"):]
    names = re.findall(r"^([a-z_0-9]+)\s+\d+$", block, re.M)
    return set(names) - {"total"}


def test_addon_rule_list_has_no_gene_prediction_rule(tmp_path):
    _finished_run(tmp_path, extra_columns={"ena_locus_tag_prefix": "TSTADD"})
    out = _snakemake(tmp_path, "--list-rules", BRAKER4_ADDON="1", BRAKER4_RUN_NCRNA="1")
    assert out.returncode == 0, out.stderr[-2000:]
    # one line per rule: "name" or "name (docstring"; docstrings go on indented
    listing = out.stdout[out.stdout.index("Target outputs:"):]
    rules = set(re.findall(r"^([a-z_0-9]+)(?: \(.*)?$", listing, re.M))
    assert {"addon_collect", "addon_restore_gene_set", "run_trnascan", "export_ena_gff3"} <= rules
    assert rules <= ALLOWED_RULES, sorted(rules - ALLOWED_RULES)


def test_normal_mode_rule_list_is_unchanged_by_the_switch(tmp_path):
    """Without addon the gene prediction rules are there, the add-on rules not."""
    _finished_run(tmp_path)
    out = _snakemake(tmp_path, "--list-rules")
    assert out.returncode == 0, out.stderr[-2000:]
    listing = out.stdout[out.stdout.index("Target outputs:"):]
    rules = set(re.findall(r"^([a-z_0-9]+)(?: \(.*)?$", listing, re.M))
    assert {"run_genemark_ep", "run_augustus_hints", "train_augustus", "run_tsebra",
            "collect_results"} <= rules
    assert not {"addon_collect", "addon_restore_gene_set"} & rules


def test_addon_dry_run_on_cleaned_run(tmp_path):
    _finished_run(tmp_path, extra_columns={"ena_locus_tag_prefix": "TSTADD"})
    out = _snakemake(tmp_path, "-n", BRAKER4_ADDON="1", BRAKER4_RUN_NCRNA="1")
    assert out.returncode == 0, (out.stdout + out.stderr)[-3000:]
    assert _jobs(out.stdout) == {
        "all", "addon_collect", "addon_restore_gene_set", "prepare_genome",
        "prepare_masked_genome", "run_barrnap", "run_trnascan", "plan_cmscan_chunks",
        "run_cmscan", "merge_cmscan_chunks", "convert_infernal_to_gff3", "merge_rrna_into_gff3", "export_ena_gff3"}
    assert "output/s1/results/.addon_done" in out.stdout


def test_addon_report_only(tmp_path):
    """Without ncRNA, FANTASIA and ENA only the report is written again."""
    _finished_run(tmp_path)
    out = _snakemake(tmp_path, "-n", BRAKER4_ADDON="1")
    assert out.returncode == 0, (out.stdout + out.stderr)[-3000:]
    assert _jobs(out.stdout) == {"all", "addon_collect", "addon_restore_gene_set"}


def _unmasked_sample(tmp_path):
    """A sample whose genome BRAKER4 masked itself: no genome_masked column."""
    results = _finished_run(tmp_path)
    table = pd.read_csv(tmp_path / "samples.csv").drop(columns=["genome_masked"])
    table.to_csv(tmp_path / "samples.csv", index=False)
    return results


def test_addon_takes_the_masked_genome_from_results(tmp_path):
    results = _unmasked_sample(tmp_path)
    with gzip.open(results / "genome.fa.gz", "wt") as fh:
        fh.write(">chr1\n" + "acgt" * 50 + "\n")
    out = _snakemake(tmp_path, "-n", BRAKER4_ADDON="1", BRAKER4_RUN_NCRNA="1")
    assert out.returncode == 0, (out.stdout + out.stderr)[-3000:]
    jobs = _jobs(out.stdout)
    assert "addon_restore_masked_genome" in jobs
    assert jobs <= ALLOWED_RULES, sorted(jobs - ALLOWED_RULES)


def test_addon_refuses_when_the_masked_genome_is_gone(tmp_path):
    _unmasked_sample(tmp_path)
    out = _snakemake(tmp_path, "-n", BRAKER4_ADDON="1", BRAKER4_RUN_NCRNA="1")
    assert out.returncode != 0
    assert "give the masked genome in the genome_masked column" in out.stdout + out.stderr
    # only the ncRNA tools need it
    out = _snakemake(tmp_path, "-n", BRAKER4_ADDON="1")
    assert out.returncode == 0, (out.stdout + out.stderr)[-3000:]


def test_addon_refuses_unfinished_sample(tmp_path):
    results = _finished_run(tmp_path)
    os.remove(results / ".done")
    out = _snakemake(tmp_path, "-n", BRAKER4_ADDON="1")
    assert out.returncode != 0
    assert "addon = 1 runs on finished samples only" in out.stdout + out.stderr
    assert "the run did not finish" in out.stdout + out.stderr


def test_addon_refuses_missing_gene_set(tmp_path):
    results = _finished_run(tmp_path)
    os.remove(results / "braker.aa.gz")
    out = _snakemake(tmp_path, "-n", BRAKER4_ADDON="1")
    assert out.returncode != 0
    assert "braker.aa" in out.stdout + out.stderr


# -------------------------------------------------- mode helpers (common.smk)

def _mode_env(mode, config):
    with open(COMMON) as fh:
        text = fh.read()
    start = text.index("_MODE_STAGE_FILES = {")
    end = text.index("# Input Validation", start)

    class NoCheckpoints:
        def __getattr__(self, name):
            raise AssertionError("add-on mode must not ask a checkpoint: " + name)

    ns = {"os": os, "pd": pd,
          "samples_df": pd.DataFrame([dict(sample_name="s")]),
          "get_braker_mode": lambda s: mode, "config": config,
          "workflow": types.SimpleNamespace(dryrun=False, is_main_process=True),
          "checkpoints": NoCheckpoints()}
    exec(compile(text[start:end], COMMON, "exec"), ns)
    return types.SimpleNamespace(**{k: v for k, v in ns.items() if not k.startswith("__")})


def test_addon_mode_is_read_from_decision_files(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    os.makedirs("output/s/mode_selection")
    with open("output/s/mode_selection/etp_result.tsv", "w") as fh:
        fh.write("sufficient\t0\n")
    env = _mode_env("etp", {"auto_mode_fallback": True, "fallback_min_introns": 0, "addon": True})
    # ETP failed in the finished run, ep_result.tsv is not there: EP, and
    # only the existing decision file is an input
    assert env.get_effective_mode("s") == "ep"
    assert env.mode_decision_files("s") == ["output/s/mode_selection/etp_result.tsv"]
    assert env.effective_has_transcripts("s") is False


def test_addon_mode_without_decisions_is_planned_mode(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    os.makedirs("output/s/results")
    open("output/s/results/.done", "w").close()
    env = _mode_env("etp", {"auto_mode_fallback": True, "fallback_min_introns": 0, "addon": True})
    assert env.get_effective_mode("s") == "etp"
    assert env.mode_decision_files("s") == []


# ------------------------------------------------------ software versions

def _versions_awk():
    text = open(ADDON).read()
    m = re.search(r"awk -F'\\t' -v addon=\"\{params\.pipeline_version\}\" -v rerun=\"\{params\.ncrna_rerun\}\" "
                  r"'(.+?)' \"\$OUTDIR/software_versions\.tsv\"",
                  text, re.S)
    return m.group(1).replace("{{", "{").replace("}}", "}")


def test_versions_of_the_finished_run_are_kept(tmp_path):
    versions = tmp_path / "software_versions.tsv"
    versions.write_text(
        # finished run (addon_restore_gene_set puts it first)
        "AUGUSTUS\t3.5.0 (commit 220e5a6)\n"
        "BRAKER4 pipeline\t0.5.0-beta\n"
        "Snakemake\t8.18.2\n"
        "tRNAscan-SE\t2.0.9\n"
        "BRAKER4 add-on run\t0.8.0-beta\n"
        # this call
        "BRAKER4 pipeline\t0.8.7-beta\n"
        "Snakemake\t9.13.1\n"
        "tRNAscan-SE\t2.0.12\n"
        "FANTASIA-Lite\t1.2\n")
    out = subprocess.run(["awk", "-F\t", "-v", "addon=0.8.7-beta", _versions_awk(), str(versions)],
                         capture_output=True, text=True, check=True)
    got = dict(line.split("\t", 1) for line in out.stdout.splitlines())
    assert got == {"AUGUSTUS": "3.5.0 (commit 220e5a6)",
                   "BRAKER4 pipeline": "0.5.0-beta",
                   "Snakemake": "8.18.2",
                   "tRNAscan-SE": "2.0.12",
                   "FANTASIA-Lite": "1.2",
                   "BRAKER4 add-on run": "0.8.7-beta"}

@pytest.mark.parametrize("rerun", ["True", "False"])
def test_barrnap_version_of_an_old_run(tmp_path, rerun):
    """Old runs made the rRNA genes with barrnap. Its version line goes when
    the add-on run made them again with pybarrnap, and stays otherwise."""
    versions = tmp_path / "software_versions.tsv"
    lines = "AUGUSTUS\t3.5.0\nbarrnap\t0.9\nBRAKER4 pipeline\t0.5.0-beta\n"
    if rerun == "True":
        lines += "pybarrnap\t0.5.1\n"
    versions.write_text(lines)
    out = subprocess.run(["awk", "-F\t", "-v", "addon=0.8.8-beta", "-v", f"rerun={rerun}",
                          _versions_awk(), str(versions)],
                         capture_output=True, text=True, check=True)
    names = {line.split("\t", 1)[0] for line in out.stdout.splitlines()}
    assert ("barrnap" in names) == (rerun == "False")
    assert ("pybarrnap" in names) == (rerun == "True")


# -------------------------------------------------------------- citations

def _citation_block():
    """Shell lines of addon_collect that bring back the citations."""
    text = open(ADDON).read()
    start = text.index("        source {script_dir}/report_citations.sh")
    end = text.index("        export PATH=/opt/conda/bin:$PATH", start)
    block = text[start:end].replace("{{", "{").replace("}}", "}")
    return block.replace("{script_dir}", os.path.join(ROOT, "scripts"))


@pytest.mark.parametrize("rerun", ["True", "False"])
def test_barrnap_citation_of_an_old_run(tmp_path, rerun):
    """The key barrnap of an old run is cited again unless the add-on run
    replaced the rRNA genes; no key of an old run is unknown to cite()."""
    out = tmp_path / "output" / "s"
    results = out / "results"
    results.mkdir(parents=True)
    (results / "braker_citations.bib").write_text(
        "@unpublished{braker4,\n  title = {x}\n}\n\n@software{barrnap,\n  title = {y}\n}\n")
    script = (f'set -euo pipefail\nOUTDIR="{out}"\nRESULTS="{results}"\n'
              + _citation_block().replace("{params.ncrna_rerun}", rerun))
    done = subprocess.run(["bash", "-c", script], check=True, capture_output=True, text=True)
    assert "Unknown citation key" not in done.stderr
    keys = re.findall(r"^@\w+\{([^,]+),", (out / "report_citations.bib").read_text(), re.M)
    assert keys == (["braker4"] if rerun == "True" else ["braker4", "barrnap"])



# ------------------------------------------------- report of a finished run

CORE = ("Gene prediction was performed using the BRAKER4 pipeline (Krall & Hoff, 2026). "
        "GeneMark-ES (Lomsadze et al., 2005) predicted 300 genes. "
        "For IsoSeq integration, see also Bruna et al. (2025). "
        "The final gene set contains <strong>255 genes</strong> and "
        "<strong>379 transcripts</strong> after filtering for internal stop codons "
        "and CDS normalization.")
NCRNA = ("No ribosomal RNA genes were detected by pybarrnap (Onishi, 2025) in this genome. "
         "<strong>19</strong> transfer RNA genes were predicted using tRNAscan-SE "
         "(Chan & Lowe, 2019). <strong>16</strong> non-coding RNA features (snoRNAs, snRNAs, "
         "miRNAs, etc.) were identified by scanning against the Rfam database (Kalvari et al., "
         "2021) using Infernal (Nawrocki & Eddy, 2013). All ncRNA predictions were merged "
         "into the final GFF3 annotation.")
GFF3 = "The final annotation was converted to GFF3 format using AGAT (Dainat, 2024)."
QC = "Quality was assessed using compleasm (Huang & Li, 2023) with miniprot (Li, 2023)."
ACC = ("As a consistency check, the final gene set was scored on the 78 held-out AUGUSTUS "
       "test genes; 91.0% of them are reproduced with identical coding sequence structure.")


def _report(*parts, warnings=""):
    return ("<html><body>" + warnings + "<h2>Output Files</h2><p>files</p>\n"
            "<h2>Methods</h2>\n<p>" + " ".join(parts) + "</p>\n<h2>Runtime</h2></body></html>")


def test_split_previous_methods():
    parts = gr.split_previous_methods(_report(CORE, NCRNA, GFF3, QC, ACC))
    assert parts == {"core": CORE, "ncrna": NCRNA, "gff3": GFF3, "qc": QC,
                     "final_accuracy": ACC}


def test_split_report_without_later_parts():
    assert gr.split_previous_methods(_report(CORE)) == {"core": CORE}
    assert gr.split_previous_methods("<html><h2>Runtime</h2></html>") == {}


def test_core_and_qc_are_taken_from_the_previous_report(tmp_path):
    """Cleaned run directory: only what the add-on run restored and made."""
    (tmp_path / "braker.gff3").write_text("")
    (tmp_path / "ncrna").mkdir()
    (tmp_path / "ncrna" / "tRNAs.gff3").write_text(
        "chr1\ttRNAscan-SE\ttRNA\t1\t70\t.\t+\t.\tID=t1\n" * 3)
    previous = gr.split_previous_methods(_report(CORE, NCRNA, GFF3, QC, ACC))
    note = gr.addon_methods_note("0.8.7-beta", "ncRNA annotation")
    text = gr.generate_methods_text(str(tmp_path), "EP/BRAKER2 (proteins only)",
                                    previous=previous, addon_note=note)
    assert text.startswith(CORE)
    # the gene prediction steps are not written from the empty directory
    assert text.count("Gene prediction was performed using the BRAKER4 pipeline") == 1
    # ncRNA: new counts, not the sentences of the finished run
    assert "**3** transfer RNA genes" in text
    assert "<strong>19</strong> transfer RNA genes" not in text
    assert text.count("All ncRNA predictions were merged") == 1
    # QC did not run again: taken over, once, in the old order
    assert text.count(QC) == 1 and text.count(ACC) == 1 and text.count(GFF3) == 1
    assert text.index(GFF3) < text.index(QC) < text.index(ACC) < text.index(note)
    assert text.endswith(note)


def test_parts_without_new_files_are_taken_over(tmp_path):
    """ENA export only: ncRNA and FANTASIA text of the finished run stays."""
    fantasia = ("Predicted proteins were functionally annotated with FANTASIA-Lite "
                "(Martínez-Redondo et al., 2025; Cases et al., 2025).")
    previous = gr.split_previous_methods(_report(CORE, NCRNA, GFF3, fantasia, QC))
    text = gr.generate_methods_text(str(tmp_path), "ES (ab initio)", previous=previous)
    assert text == " ".join([CORE, NCRNA, GFF3, fantasia, QC])


def test_second_addon_run_reads_an_addon_report(tmp_path):
    """The report of an add-on run can be the previous report of the next."""
    note_1 = gr.addon_methods_note("0.8.7-beta", "ncRNA annotation")
    previous = gr.split_previous_methods(_report(CORE, NCRNA, GFF3, QC, note_1))
    assert previous["core"] == CORE and previous["addon"] == note_1
    note_2 = gr.addon_methods_note("0.9.0", "GFF3 export for ENA")
    text = gr.generate_methods_text(str(tmp_path), "ES (ab initio)",
                                    previous=previous, addon_note=note_2)
    assert text == " ".join([CORE, NCRNA, GFF3, QC, note_2])
    assert note_1 not in text


def test_without_previous_nothing_changes(tmp_path):
    (tmp_path / "braker.gff3").write_text("")
    assert gr.generate_methods_text(str(tmp_path), "ES (ab initio)") == \
        gr.generate_methods_text(str(tmp_path), "ES (ab initio)", previous=None, addon_note="")


def test_addon_note_wording():
    assert gr.addon_methods_note("0.8.7-beta", "ncRNA annotation, GFF3 export for ENA") == (
        "In a later add-on run of BRAKER4 0.8.7-beta, ncRNA annotation, GFF3 export for ENA "
        "and this report were made for the finished gene set; the gene prediction steps "
        "were not repeated.")
    assert "this report was made" in gr.addon_methods_note("0.8.7-beta", "")


def test_previous_run_warnings():
    warning = ('<div class="warning"><strong>Warning: some steps failed and were skipped; '
               'the pipeline continued.</strong><ul><li>best_by_compleasm failed; A &amp; B'
               '</li><li>second</li></ul></div>\n')
    assert gr.previous_run_warnings(_report(CORE, warnings=warning)) == [
        "best_by_compleasm failed; A & B", "second"]
    assert gr.previous_run_warnings(_report(CORE)) == []


def test_main_uses_previous_report_only_without_intermediates(tmp_path):
    """--previous-report on a run directory that still has augustus.hints.gtf
    (no_cleanup run): the methods text is written from the files."""
    script = os.path.join(ROOT, "scripts", "generate_report.py")
    for name, with_intermediates in (("cleaned", False), ("kept", True)):
        work = tmp_path / name / "output" / "s"
        results = work / "results"
        results.mkdir(parents=True)
        (results / "braker_report.html").write_text(_report(CORE, QC))
        if with_intermediates:
            (work / "augustus.hints.gtf").write_text("chr1\tAUGUSTUS\tgene\t1\t9\t.\t+\t.\tg1\n")
        subprocess.run([sys.executable, script, "-d", str(work), "-o", str(results),
                        "-s", "s", "--mode", "es", "--planned-mode", "es",
                        "--previous-report", str(results / "braker_report.html"),
                        "--addon-version", "0.8.7-beta", "--addon-steps", "ncRNA annotation"],
                       check=True, capture_output=True)
        html = (results / "braker_report.html").read_text()
        methods = re.search(r"<h2>Methods</h2>\s*<p>(.*?)</p>", html, re.S).group(1)
        assert "In a later add-on run of BRAKER4 0.8.7-beta, ncRNA annotation and this report" in methods
        if with_intermediates:
            assert "GeneMark-ES (Lomsadze et al., 2005) predicted 300 genes" not in methods
            assert "AUGUSTUS predicted 1 genes" in methods
        else:
            assert methods.startswith(CORE)
            assert QC in methods

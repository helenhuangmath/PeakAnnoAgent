"""Regression tests for the errors recorded in debug_120126.txt (item numbers in the test names).

Every item has at least one test that fails on the code before the fixes; a few more guard
behaviour that must stay as it was. No test contacts a language-model API or any
network service: agent mode is exercised with a stand-in module, patched functions and a client
that raises.
"""

import contextlib
import inspect
import io
import json
import os
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from peakannoagent import analysis, engine
from peakannoagent.agent import execute, run_pipeline
from peakannoagent.cli import main
from peakannoagent.config import BiologyContext, RunConfig
from peakannoagent.engine import Peaks, annotate_peaks, build_reference, read_peak_file
from peakannoagent.engine import annotate as annotate_mod
from peakannoagent.evidence import EvidenceStore
from peakannoagent.report import auto_interpretation, auto_narrative, methods_text
from peakannoagent.tools import TOOLS, RunContext, run_tool

from helpers import DATA, EXAMPLE_PEAKS, MOTIFS, PEAK_TABLE, FakeBridge, temp_dir
from test_engine import toy_gtf, toy_peaks

GTF = DATA / "gencode_vM25_chr11_subset.gtf.gz"
CREDENTIAL_VARS = ("ANTHROPIC_API_KEY", "ANTHROPIC_AUTH_TOKEN", "ANTHROPIC_FEDERATION_RULE_ID",
                   "ANTHROPIC_ORGANIZATION_ID")


def write(tmp, name, text) -> str:
    path = Path(tmp) / name
    path.write_text(text)
    return str(path)


@contextlib.contextmanager
def no_credentials(tmp):
    """The Anthropic SDK looks importable, and no credentials can be found anywhere."""
    empty = Path(tmp) / "anthropic_config"
    empty.mkdir(exist_ok=True)
    env = {k: v for k, v in os.environ.items() if k not in CREDENTIAL_VARS}
    env["ANTHROPIC_CONFIG_DIR"] = str(empty)
    sdk = types.ModuleType("anthropic")              # a stand-in: importable, and unable to call anything
    sdk.__version__ = "0.0-test-stand-in"
    with patch.dict(sys.modules, {"anthropic": sdk}), \
            patch.dict(os.environ, env, clear=True):
        yield


def store_with(tool, **result) -> EvidenceStore:
    store = EvidenceStore()
    store.add(tool, tool, {}, {"status": "ok", "result": result})
    return store


def config(tmp, **kw) -> RunConfig:
    return RunConfig(peaks=str(EXAMPLE_PEAKS), genome="mm10", out_dir=str(tmp), prefix="t", offline=True, **kw)


class AgentWithoutCredentialsTest(unittest.TestCase):
    def test_item12_cli_stops_before_any_work_when_credentials_are_absent(self):
        tmp = temp_dir(self)
        out = Path(tmp) / "out"
        err = io.StringIO()
        with no_credentials(tmp), patch("peakannoagent.agent.execute",
                                        return_value={"report": "r.html", "status": "partial"}) as run, \
                contextlib.redirect_stderr(err):
            code = main(["run", "--offline", "--peaks", str(EXAMPLE_PEAKS), "--genome", "mm10", "--out", str(out)])
        self.assertEqual(code, 2)
        run.assert_not_called()
        self.assertFalse(out.exists())                      # nothing written
        self.assertIn("Agent mode needs Anthropic credentials", err.getvalue())
        self.assertIn("--no-llm", err.getvalue())

    def test_item12_no_llm_never_asks_for_credentials(self):
        tmp = temp_dir(self)
        with no_credentials(tmp), patch("peakannoagent.agent.execute",
                                        return_value={"report": "r.html", "status": "success"}) as run, \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            code = main(["run", "--no-llm", "--offline", "--peaks", str(EXAMPLE_PEAKS), "--genome", "mm10",
                         "--out", str(Path(tmp) / "out")])
        self.assertEqual(code, 0)
        run.assert_called_once()

    def test_item12_report_is_honest_when_the_agent_fails(self):
        tmp = temp_dir(self)

        class Broken:
            """A client whose first call fails, as the SDK does without a usable login."""
            def __init__(self):
                self.beta = types.SimpleNamespace(messages=types.SimpleNamespace(create=self.create))

            def create(self, **kwargs):
                raise TypeError("Could not resolve authentication method.")

        factory = lambda **kw: RunContext(bridge=FakeBridge(tmp), **kw)
        with patch("peakannoagent.agent.RunContext", side_effect=factory):
            manifest = execute(config(tmp, use_llm=True), client=Broken(), log=lambda _: None)
        self.assertEqual(manifest["status"], "partial")          # exit code 3 is kept
        self.assertIn("Could not resolve authentication method", manifest["agent_error"])
        self.assertTrue(manifest["fixed_plan_fallback"])
        self.assertEqual([s["tool"] for s in manifest["steps"]][:2], ["peak_qc", "annotate_peaks"])
        html = Path(manifest["report"]).read_text()
        self.assertNotIn("selected and results interpreted by an LLM agent", html)
        self.assertNotIn("This report was generated without the LLM agent", html)
        self.assertIn("requested but did not complete", html)
        self.assertIn("fixed plan", html)
        self.assertIn("requested, not completed", html)             # the Mode row

    def test_item12_report_of_a_completed_agent_run_is_unchanged(self):
        tmp = temp_dir(self)
        text, _ = methods_text(store_with("peak_qc"), config(tmp, use_llm=True))
        self.assertIn("selected and results interpreted by an LLM agent", text)
        text, _ = methods_text(store_with("peak_qc"), config(tmp, use_llm=True), "RuntimeError: x", False)
        self.assertNotIn("selected and results interpreted", text)
        self.assertIn("chosen by the agent", text)

    def test_item12_web_form_checks_credentials_for_agent_mode(self):
        try:
            from peakannoagent.web import create_app
        except ImportError:
            self.skipTest("Flask not installed")
        tmp = temp_dir(self)
        app = create_app(str(Path(tmp) / "runs"))
        started = []
        app.manager.start = lambda job, cfg: started.append(job)
        with no_credentials(tmp):
            r = app.test_client().post("/runs", data={"use_example": "ctcf", "mode": "agent"})
        self.assertEqual(r.status_code, 400)
        self.assertIn(b"Agent mode needs Anthropic credentials", r.data)
        self.assertEqual(started, [])


class PositiveControlTest(unittest.TestCase):
    def test_item13_tfs_without_any_evidence_are_not_tested(self):
        tmp = temp_dir(self)
        res = analysis.check_expectations(["Tox"], ["Ctcf"], write(tmp, "p.tsv", PEAK_TABLE), None, None)
        self.assertEqual(res["tfs_recovered"], "not tested")
        self.assertIs(res["tfs_tested"], False)
        self.assertFalse(any("None of the expected TFs" in w for w in res["warnings"]))
        self.assertTrue(any("could not be checked" in w for w in res["warnings"]))
        self.assertEqual(res["genes_recovered"], "1/1")

    def test_item13_tested_tfs_keep_their_count_and_warning(self):
        tmp = temp_dir(self)
        peaks, motifs = write(tmp, "p.tsv", PEAK_TABLE), write(tmp, "m.tsv", MOTIFS)
        res = analysis.check_expectations([], ["Batf", "Ctcf"], peaks, motifs, None)
        self.assertEqual((res["tfs_recovered"], res["tfs_tested"]), ("1/2", True))
        res = analysis.check_expectations([], ["Ctcf"], peaks, motifs, None)
        self.assertEqual(res["tfs_recovered"], "0/1")
        self.assertTrue(any("None of the expected TFs" in w for w in res["warnings"]))
        res = analysis.check_expectations([], ["Ctcf"], peaks, None, [])     # ChIP-Atlas ran, no hit
        self.assertEqual((res["tfs_recovered"], res["tfs_tested"]), ("0/1", True))

    def test_item13_report_says_not_tested(self):
        tmp = temp_dir(self)
        res = analysis.check_expectations(["Tox"], ["Ctcf"], write(tmp, "p.tsv", PEAK_TABLE), None, None)
        store = store_with("check_expectations", **res)
        summary = auto_narrative(store)["executive_summary"]
        self.assertIn("expected TFs not tested", summary)
        self.assertNotIn("0/1", summary)
        body = " ".join(s["body"] for s in auto_interpretation(store))
        self.assertIn("were not tested", body)
        self.assertNotIn("0 of 1 expected factors", body)


class MethodsTextTest(unittest.TestCase):
    def setUp(self):
        self.cfg = config(temp_dir(self), use_llm=False)

    def test_item5_simpnetworkviz_cutoff_is_the_one_used(self):
        text, _ = methods_text(store_with("network_viz", similarity_cutoff=0.6, similarity_genes="hit genes"), self.cfg)
        self.assertIn("hit genes", text)
        self.assertIn("≥ 0.6)", text)
        self.assertNotIn("0.375", text)
        text, _ = methods_text(store_with("network_viz", similarity_cutoff=0.375, similarity_genes="full gene sets"),
                               self.cfg)
        self.assertIn("full gene sets", text)
        self.assertIn("≥ 0.375)", text)
        self.assertNotIn("hit genes", text)
        text, _ = methods_text(store_with("network_viz", n_pathways=3), self.cfg)     # older evidence file
        self.assertIn("SimpNetworkViz", text)
        self.assertNotIn("0.375", text)
        self.assertNotIn("0.6", text)

    def test_item3_item17_feature_levels_and_background(self):
        store = store_with("annotate_peaks", promoter_window={"upstream": 2000, "downstream": 500},
                           reference={"source": "GENCODE vM25", "gene_types": "protein_coding"})
        store.add("enrich_pathways", "Enrichment", {}, {"status": "ok", "result": {"gene_set_sources": {"go_bp": "X"}}})
        text, _ = methods_text(store, self.cfg)
        for words in ("first exon", "other exon", "first intron", "other intron", "1-kb distance bins",
                      "downstream within 300 bp"):
            self.assertIn(words, text)
        self.assertNotIn("3' UTR, exon, intron", text)
        self.assertIn("annotated genes that occur in each library", text)
        self.assertIn("all annotated genes for custom signatures", text)
        self.assertNotIn("annotated genes of the same gene models as background", text)

    def test_item8_report_states_the_downstream_window_that_was_used(self):
        text, _ = methods_text(store_with("annotate_peaks", downstream_bp=1000), self.cfg)
        self.assertIn("downstream within 1 kb", text)
        text, _ = methods_text(store_with("annotate_peaks", downstream_bp=1500), self.cfg)
        self.assertIn("downstream within 1500 bp", text)

    def test_item9_chipatlas_statistics_are_attributed_to_the_service(self):
        text, _ = methods_text(store_with("chipatlas_collect", ready=True), self.cfg)
        self.assertIn("reported by the service", text)
        self.assertIn("computed remotely", text)

    def test_item7_report_states_how_motif_peaks_were_chosen(self):
        text, _ = methods_text(store_with("find_motifs", window_bp=200, n_sequences=5000, selection="top score"),
                               self.cfg)
        self.assertIn("5000 peaks with the highest score", text)
        text, _ = methods_text(store_with("find_motifs", window_bp=200, n_sequences=5000, selection="file order"),
                               self.cfg)
        self.assertIn("first 5000 peaks in file order", text)


class PeakScoreTest(unittest.TestCase):
    def scored(self) -> Peaks:
        return Peaks(["a", "b", "c", "d", "e"], np.array(["chr1"] * 5, dtype=object), np.arange(5) * 100,
                     np.arange(5) * 100 + 50, np.array([5.0, 900.0, 900.0, 10.0, 1000.0]))

    def test_item7_strongest_peaks_are_selected_when_scores_exist(self):
        from peakannoagent.engine.motifs import select_peaks
        chosen, rule = select_peaks(self.scored(), 3)
        self.assertEqual((chosen.ids, rule), (["b", "c", "e"], "top score"))     # ties in file order
        chosen, rule = select_peaks(self.scored(), 2)
        self.assertEqual(chosen.ids, ["b", "e"])                                 # first of the tied pair
        chosen, rule = select_peaks(self.scored(), 10)
        self.assertEqual((len(chosen), rule), (5, "all peaks"))
        plain = self.scored()
        plain.score = None
        chosen, rule = select_peaks(plain, 3)
        self.assertEqual((chosen.ids, rule), (["a", "b", "c"], "file order"))

    def test_item7_score_survives_reading_subsetting_and_writing(self):
        tmp = Path(temp_dir(self))
        bed = tmp / "p.bed"
        bed.write_text("chr1\t10\t20\tp1\t7\nchr1\t30\t40\tp2\t950\nchr2\t5\t9\tp3\t12.5\n")
        peaks = read_peak_file(bed)
        self.assertEqual(list(peaks.score), [7.0, 950.0, 12.5])
        self.assertEqual(list(peaks.subset(np.array([False, True, True])).score), [950.0, 12.5])
        again = read_peak_file(peaks.write_bed(tmp / "out.bed"))
        self.assertEqual((again.ids, list(again.score)), (["p1", "p2", "p3"], [7.0, 950.0, 12.5]))
        self.assertEqual((tmp / "out.bed").read_text().splitlines()[1], "chr1\t30\t40\tp2\t950")
        # narrowPeak: ten columns, the score is still column 5
        bed.write_text("chr1\t10\t20\tp1\t321\t.\t5.1\t30.2\t28.0\t5\n")
        self.assertEqual(list(read_peak_file(bed).score), [321.0])
        # a header names the column
        bed.write_text("Chr\tStart\tEnd\tname\tscore\nchr1\t10\t20\ta\t3\n")
        self.assertEqual(list(read_peak_file(bed).score), [3.0])

    def test_item7_files_without_a_score_still_read_and_write_four_columns(self):
        tmp = Path(temp_dir(self))
        bed = tmp / "p.bed"
        for text in ("chr1\t10\t20\tp1\nchr1\t30\t40\tp2\n",              # four columns
                     "chr1\t10\t20\nchr1\t30\t40\n",                      # three columns
                     "chr1\t10\t20\tp1\t.\nchr1\t30\t40\tp2\t.\n",        # placeholder score
                     "chr1\t10\t20\tp1\t5\nchr1\t30\t40\tp2\n"):          # score missing in one row
            bed.write_text(text)
            peaks = read_peak_file(bed)
            self.assertIsNone(peaks.score, text)
            self.assertEqual(len(Path(peaks.write_bed(tmp / "o.bed")).read_text().splitlines()[0].split("\t")), 4)

    def test_item7_qc_keeps_the_score_in_the_cleaned_peaks(self):
        tmp = Path(temp_dir(self))
        (tmp / "p.bed").write_text("chr1\t100\t400\ta\t50\nchrUn_JH584304\t5\t50\tb\t999\nchr2\t1000\t1300\tc\t700\n")
        res = engine.run_peak_qc(read_peak_file(tmp / "p.bed"), tmp / "qc", "t")
        self.assertEqual(Path(res["clean_peaks"]).read_text(), "chr1\t100\t400\ta\t50\nchr2\t1000\t1300\tc\t700\n")

    def test_item7_region_subsets_carry_the_score(self):
        from peakannoagent.tools import _subset_bed
        tmp = temp_dir(self)
        ctx = RunContext(config=config(tmp, use_llm=False), bridge=FakeBridge(tmp), log=lambda _: None)
        ctx.state["clean_peaks"] = write(tmp, "clean.bed", "chr1\t100\t400\tp1\t11\nchr1\t9000\t9300\tp2\t22\n"
                                         "chr2\t500\t800\tp3\t33\nchr3\t500\t800\tp4\t44\nchr4\t500\t800\tp5\t55\n")
        ctx.state["peak_table"] = write(tmp, "pg.tsv", PEAK_TABLE)
        ctx.tables_dir.mkdir(parents=True, exist_ok=True)
        distal = Path(_subset_bed(ctx, "distal")).read_text().splitlines()
        self.assertEqual(distal, ["chr1\t9000\t9300\tp2\t22", "chr3\t500\t800\tp4\t44", "chr4\t500\t800\tp5\t55"])
        self.assertEqual(read_peak_file(_subset_bed(ctx, "promoter")).score.tolist(), [11.0, 33.0])


class WindowAndLabelTest(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)
        self.ref = build_reference("mm10", gtf=toy_gtf(self.tmp), cache=self.tmp)

    def test_item14_negative_windows_are_rejected(self):
        for name in ("promoter_upstream", "promoter_downstream", "downstream_bp", "distal_max_distance"):
            with self.subTest(argument=name), self.assertRaisesRegex(ValueError, name):
                annotate_peaks(toy_peaks(), self.ref, **{name: -5})
        annotate_peaks(toy_peaks(), self.ref, promoter_upstream=0, promoter_downstream=0)      # zero is allowed

    def test_item14_cli_returns_2_for_a_negative_window(self):
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            code = main(["annotate", "--peaks", str(DATA / "example_peaks_mm10_chr11.bed"), "--genome", "mm10",
                         "--gtf", str(GTF), "--out", str(Path(self.tmp) / "neg"), "--no-figures", "--no-download",
                         "--promoter-upstream", "-5"])
        self.assertEqual(code, 2)
        self.assertIn("error: promoter_upstream must be 0 or more", err.getvalue())
        self.assertFalse((Path(self.tmp) / "neg").exists())

    def test_item15_downstream_label_uses_kb_only_for_whole_kilobases(self):
        expected = {300: "Downstream (<=300bp)", 1000: "Downstream (<=1kb)", 1500: "Downstream (<=1500bp)",
                    3000: "Downstream (<=3kb)"}
        for bp, label in expected.items():
            anno = annotate_peaks(toy_peaks(), self.ref, 200, 50, downstream_bp=bp)
            self.assertEqual(dict(zip(anno["PeakID"], anno["feature"]))["p07"], label)

    def test_item15_promoter_bins_are_sorted_by_distance(self):
        labels = (["Promoter (<=1kb)"] + [f"Promoter ({k}-{k + 1}kb)" for k in range(1, 12)]
                  + ["5' UTR", "1st Intron", "Downstream (<=300bp)", "Distal Intergenic"])
        shuffled = [labels[i] for i in np.random.default_rng(1).permutation(len(labels))]
        table = annotate_mod.feature_distribution({"feature": shuffled})
        self.assertEqual([r["Annotation"] for r in table], labels)
        start = np.array([849, 3299, 13999, 21999, 22999])       # 0.1, 2.3, 2.5, 10.5 and 11.5 kb from a TSS
        peaks = Peaks([f"w{i}" for i in range(5)], np.array(["chr1"] * 5, dtype=object), start, start + 100)
        wide = annotate_peaks(peaks, self.ref, 12000, 12000)
        bins = [r["Annotation"] for r in annotate_mod.feature_distribution(wide) if r["Annotation"].startswith("Promoter")]
        lows = [0 if "<=" in b else int(b.split("(")[1].split("-")[0]) for b in bins]
        self.assertGreater(len(bins), 2)
        self.assertEqual(lows, sorted(lows))
        self.assertTrue(any(low >= 10 for low in lows))                 # the case that used to sort as text

    def test_item8_downstream_window_from_the_command_line(self):
        bed = Path(self.tmp) / "toy.bed"
        toy_peaks().write_bed(bed)
        out = Path(self.tmp) / "cli"
        with patch.dict(os.environ, {"PEAKANNOAGENT_CACHE": self.tmp}), \
                contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            code = main(["annotate", "--peaks", str(bed), "--genome", "mm10", "--gtf", toy_gtf(self.tmp),
                         "--out", str(out), "--prefix", "t", "--no-figures", "--no-download",
                         "--promoter-upstream", "200", "--promoter-downstream", "50", "--downstream-bp", "1000"])
        self.assertEqual(code, 0)
        summary = json.loads((out / "t_annotation.json").read_text())
        self.assertEqual(summary["downstream_bp"], 1000)
        self.assertIn("Downstream (<=1kb)", summary["feature_pct"])

    def test_item8_downstream_window_through_the_agent_tool(self):
        self.assertIn("downstream_bp", TOOLS["annotate_peaks"].properties)
        ctx = RunContext(config=config(self.tmp, use_llm=False), bridge=FakeBridge(self.tmp), log=lambda _: None)
        run_tool(ctx, "annotate_peaks", {"downstream_bp": 1000})
        run_tool(ctx, "annotate_peaks", {})
        sent = [p["downstream_bp"] for t, p in ctx.bridge.calls if t == "annotate_peaks"]
        self.assertEqual(sent, [1000, 300])


class ChromosomeNameTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(temp_dir(self))
        self.bed = self.tmp / "nochr.bed"
        self.bed.write_text("11\t3100000\t3100500\n11\t3200000\t3200400\n")

    def test_item16_qc_names_the_missing_prefix(self):
        # 1.2.0: Ensembl-style names are given the prefix on reading (open item 6); names that are not
        # chromosome numbers still end QC with the message that names the missing prefix
        (self.tmp / "scaffold.bed").write_text("scaffold_7\t3100000\t3100500\nscaffold_9\t3200000\t3200400\n")
        with self.assertRaisesRegex(ValueError, r"lack the 'chr' prefix \(found e\.g\. 'scaffold_7'\)"):
            engine.run_peak_qc(read_peak_file(self.tmp / "scaffold.bed"), self.tmp / "qc", "t")
        (self.tmp / "contig.bed").write_text("chrUn_JH584304\t5\t50\n")              # another cause: old message
        with self.assertRaisesRegex(ValueError, "after QC and blacklist filtering"):
            engine.run_peak_qc(read_peak_file(self.tmp / "contig.bed"), self.tmp / "qc2", "t")

    def test_item16_unplaced_peaks_are_not_called_far_from_a_tss(self):
        (self.tmp / "chr5.bed").write_text("chr5\t3100000\t3100500\nchr5\t3200000\t3200400\n")   # not in the chr11 GTF
        res = engine.run_annotation(read_peak_file(self.tmp / "chr5.bed"), self.tmp / "anno", "t", genome="mm10",
                                    gtf=str(GTF), cache=str(self.tmp), draw_figures=False)
        self.assertEqual(len(res["warnings"]), 1, res["warnings"])
        self.assertIn("absent from the reference", res["warnings"][0])

    def test_open6_ensembl_names_get_the_chr_prefix(self):
        (self.tmp / "ens.bed").write_text("11\t3100000\t3100500\nMT\t10\t200\nGL456210.1\t5\t90\n")
        peaks = read_peak_file(self.tmp / "ens.bed")
        self.assertEqual(list(peaks.chrom), ["chr11", "chrM", "GL456210.1"])
        self.assertEqual(len(peaks.notes), 1)
        self.assertIn("'11'", peaks.notes[0])
        self.assertIn("MT -> chrM", peaks.notes[0])
        qc = engine.run_peak_qc(peaks, self.tmp / "qc", "t")
        self.assertEqual(qc["n_clean_peaks"], 2)                       # the unplaced contig is dropped
        self.assertTrue(any("no 'chr' prefix" in w for w in qc["warnings"]))
        res = engine.run_annotation(read_peak_file(self.bed), self.tmp / "anno", "t", genome="mm10", gtf=str(GTF),
                                    cache=str(self.tmp), draw_figures=False)
        self.assertTrue(any("no 'chr' prefix" in w for w in res["warnings"]))
        self.assertEqual(res["n_peaks"], 2)
        # a file that already uses chr names is not touched, even with a numbered contig among them
        (self.tmp / "mixed.bed").write_text("chr1\t5\t50\n7\t5\t50\n")
        mixed = read_peak_file(self.tmp / "mixed.bed")
        self.assertEqual(list(mixed.chrom), ["chr1", "7"])
        self.assertEqual(mixed.notes, [])


class DefaultLibrariesTest(unittest.TestCase):
    def test_item6_one_default_in_every_layer(self):
        from peakannoagent.engine import DEFAULT_METHODS
        from peakannoagent.engine import enrich
        self.assertEqual(tuple(DEFAULT_METHODS), ("go_bp", "kegg", "hallmark"))
        self.assertEqual(inspect.signature(enrich.run_enrichment).parameters["methods"].default, DEFAULT_METHODS)
        with patch("peakannoagent.engine.run_enrichment", return_value={}) as run:      # the engine dispatcher
            engine.Engine().run("enrich_pathways", {"gene_sets": "x", "out_dir": "y"})
        self.assertEqual(list(run.call_args.kwargs["methods"]), list(DEFAULT_METHODS))
        tmp = temp_dir(self)
        cfg = RunConfig(peaks=str(EXAMPLE_PEAKS), genome="mm10", out_dir=tmp, prefix="t", offline=True, use_llm=False,
                        biology=BiologyContext(target="H3K27me3"))
        ctx = RunContext(config=cfg, bridge=FakeBridge(tmp), log=lambda _: None)
        run_pipeline(ctx)                                                                # the fixed plan
        plan = [p["methods"] for t, p in ctx.bridge.calls if t == "enrich_pathways"]
        self.assertEqual(plan, [list(DEFAULT_METHODS)])

    def test_item6_the_tool_default_can_be_reached(self):
        from peakannoagent.engine import DEFAULT_METHODS
        self.assertNotIn("methods", TOOLS["enrich_pathways"].required)
        tmp = temp_dir(self)
        ctx = RunContext(config=config(tmp, use_llm=False), bridge=FakeBridge(tmp), log=lambda _: None)
        run_tool(ctx, "annotate_peaks", {})
        ev = run_tool(ctx, "enrich_pathways", {})
        self.assertEqual(ev.status, "ok", ev.error)
        sent = [p["methods"] for t, p in ctx.bridge.calls if t == "enrich_pathways"]
        self.assertEqual(sent, [list(DEFAULT_METHODS)])


if __name__ == "__main__":
    unittest.main()

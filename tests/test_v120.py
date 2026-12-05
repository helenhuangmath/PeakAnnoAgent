"""Regression tests for the items left open after the 2026-12-02 fixes and fixed in 1.2.0
(OPEN ITEMS in debug_120126.txt): annotation windows for `run` (open item 5), Ensembl chromosome
names (open item 6, in test_regressions.ChromosomeNameTest), the feature-pie legend (open item 8) and
the legacy "r_warnings" key (open item 9, in test_units). No network, no language-model API."""

import contextlib
import io
import unittest
from pathlib import Path

from peakannoagent import __version__
from peakannoagent.agent import initial_message, run_pipeline
from peakannoagent.cli import build_parser, main
from peakannoagent.config import WINDOW_DEFAULTS, RunConfig
from peakannoagent.tools import RunContext, run_tool

from helpers import EXAMPLE_PEAKS, FakeBridge, temp_dir


def config(tmp, **kw) -> RunConfig:
    return RunConfig(peaks=str(EXAMPLE_PEAKS), genome="mm10", out_dir=str(tmp), prefix="t", offline=True,
                     use_llm=False, **kw)


class RunWindowsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = temp_dir(self)

    def test_run_accepts_the_four_window_options(self):
        args = build_parser().parse_args(["run", "--peaks", "p.bed", "--genome", "mm10", "--out", "o",
                                          "--promoter-upstream", "1000", "--promoter-downstream", "100",
                                          "--downstream-bp", "1500", "--distal-max-distance", "50000"])
        self.assertEqual((args.promoter_upstream, args.promoter_downstream, args.downstream_bp,
                          args.distal_max_distance), (1000, 100, 1500, 50000))
        unset = build_parser().parse_args(["run", "--peaks", "p.bed", "--genome", "mm10", "--out", "o"])
        self.assertIsNone(unset.promoter_upstream)

    def test_negative_window_in_run_is_an_error_before_any_work(self):
        out = Path(self.tmp) / "neg"
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            code = main(["run", "--peaks", str(EXAMPLE_PEAKS), "--genome", "mm10", "--out", str(out), "--no-llm",
                         "--offline", "--downstream-bp", "-1"])
        self.assertEqual(code, 2)
        self.assertIn("downstream_bp must be 0 or more", err.getvalue())
        self.assertFalse(out.exists())

    def test_user_windows_are_fixed_for_the_annotation_tool(self):
        cfg = config(self.tmp, promoter_upstream=1000, downstream_bp=1500)
        self.assertEqual(cfg.fixed_windows(), {"promoter_upstream": 1000, "downstream_bp": 1500})
        ctx = RunContext(config=cfg, bridge=FakeBridge(self.tmp), log=lambda _: None)
        run_tool(ctx, "annotate_peaks", {"promoter_upstream": 3000, "promoter_downstream": 200})
        params = [p for t, p in ctx.bridge.calls if t == "annotate_peaks"][0]
        self.assertEqual(params["promoter_upstream"], 1000)          # the user's value wins over the agent's
        self.assertEqual(params["promoter_downstream"], 200)         # not set by the user: the agent may choose
        self.assertEqual(params["downstream_bp"], 1500)
        self.assertEqual(params["distal_max_distance"], WINDOW_DEFAULTS["distal_max_distance"])

    def test_without_user_windows_nothing_changes(self):
        ctx = RunContext(config=config(self.tmp), bridge=FakeBridge(self.tmp), log=lambda _: None)
        run_tool(ctx, "annotate_peaks", {})
        params = [p for t, p in ctx.bridge.calls if t == "annotate_peaks"][0]
        for key, value in WINDOW_DEFAULTS.items():
            self.assertEqual(params[key], value)
        self.assertNotIn("Annotation windows", initial_message(ctx.config))

    def test_fixed_plan_and_agent_prompt_name_the_user_windows(self):
        cfg = config(self.tmp, promoter_upstream=1000, promoter_downstream=100)
        self.assertIn("promoter_upstream=1000 bp", initial_message(cfg))
        ctx = RunContext(config=cfg, bridge=FakeBridge(self.tmp), log=lambda _: None)
        run_pipeline(ctx)
        ev = ctx.evidence.latest("annotate_peaks", ok_only=False)
        self.assertIn("-1000/+100 bp", ev.rationale)
        params = [p for t, p in ctx.bridge.calls if t == "annotate_peaks"][0]
        self.assertEqual((params["promoter_upstream"], params["promoter_downstream"]), (1000, 100))


class FeaturePieLegendTest(unittest.TestCase):
    def test_long_legend_labels_stay_inside_the_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from peakannoagent.engine import figures
        tab = [{"Annotation": a, "Freq": f, "Pct": p} for a, f, p in [
            ("Promoter (<=1kb)", 50, 50.0), ("Promoter (1-2kb)", 10, 10.0), ("Distal Intergenic", 30, 30.0),
            ("Downstream (<=1500bp)", 2, 1.71), ("Other Intron", 8, 8.29)]]
        fig = plt.figure(figsize=(8.5, 5))
        try:
            figures._pie(fig, tab, "Feature distribution")
            fig.canvas.draw()
            legend = fig.legends[0].get_window_extent()
            self.assertLessEqual(legend.x1, fig.bbox.x1 + 0.5)
            pie = fig.axes[0].get_window_extent()
            self.assertLessEqual(pie.x1, legend.x0 + 1)                 # the pie does not run under the legend
        finally:
            plt.close(fig)


class VersionTest(unittest.TestCase):
    def test_version_is_1_2_0(self):
        self.assertEqual(__version__, "1.2.0")
        root = Path(__file__).resolve().parent.parent
        self.assertIn('version = "1.2.0"', (root / "pyproject.toml").read_text())
        self.assertIn("Version: 1.2.0", (root / "r" / "PeakAnnoAgent" / "DESCRIPTION").read_text())


if __name__ == "__main__":
    unittest.main()

"""Regression tests for the 2026-12-06 review: peak counts per gene, hub genes, the enrichment
background, the explorer's significance cutoff, figure side effects and the `compare` command.
No network, no language-model API."""

import threading
import unittest
from pathlib import Path

from peakannoagent import analysis
from peakannoagent.cli import build_parser, main
from peakannoagent.compare import compare_runs, parse_runs
from peakannoagent.engine import common, figures
from peakannoagent.engine.enrich import ora
from peakannoagent.engine.networks import gene_concept
from peakannoagent.evidence import Evidence
from peakannoagent.explore import explore_data
from peakannoagent.report import figure_note, summary_label

from helpers import PEAK_TABLE, temp_dir


def write(tmp, name, text):
    path = Path(tmp) / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return str(path)


class PeakGeneLinkTest(unittest.TestCase):
    def test_a_promoter_peak_counts_once_for_its_gene(self):
        links = analysis.peak_gene_links(write(temp_dir(self), "p.tsv", PEAK_TABLE))
        self.assertEqual(links["Pdcd1"]["n_peaks"], 1)              # was 2: promoter gene and nearest gene
        self.assertEqual(links["Pdcd1"]["min_abs_distance"], 100)   # was 0 for every promoter gene
        self.assertEqual(links["Tox"]["n_peaks"], 2)

    def test_second_promoter_gene_has_no_distance_of_its_own(self):
        table = PEAK_TABLE + "p6\tchr5\t10\t300\t5\t-50\t50\tupstream\tBatf\tBatf;Jdp2\tpromoter\n"
        links = analysis.peak_gene_links(write(temp_dir(self), "p.tsv", table))
        self.assertEqual((links["Batf"]["n_peaks"], links["Jdp2"]["n_peaks"]), (1, 1))
        self.assertEqual(links["Batf"]["min_abs_distance"], 50)
        self.assertIsNone(links["Jdp2"]["min_abs_distance"])        # distance_to_tss belongs to the nearest gene


class HubGeneTest(unittest.TestCase):
    def test_hubs_do_not_depend_on_the_alphabet(self):
        many = [f"Aaa{i:02d}" for i in range(40)]
        rows = [{"method": "m", "group": "all", "term": "T1", "padj": 1e-9, "count": 42,
                 "genes": ";".join(many + ["Zap70", "Zeb2"])},
                {"method": "m", "group": "all", "term": "T2", "padj": 1e-8, "count": 3, "genes": "Tcf7;Zap70;Zeb2"}]
        cn = gene_concept(rows, 0.05, ["T1", "T2"], max_genes=25)
        self.assertEqual([h["gene"] for h in cn["hub_genes"]], ["Zap70", "Zeb2"])     # both were cut off before
        drawn = [g for t, g in cn["links"] if t == "T1"]
        self.assertEqual(len(drawn), 25)
        self.assertEqual(drawn[:2], ["Zap70", "Zeb2"])               # the shared genes are drawn first


class BackgroundTest(unittest.TestCase):
    def test_background_counts_genes_of_sets_outside_the_size_filter(self):
        universe = [f"G{i}" for i in range(100)]
        sets = {"kept": universe[:12], "too_small": universe[50:53], "too_big": universe[:90]}
        rows = ora({"all": universe[:6]}, sets, universe, "m", min_size=10, max_size=50)
        self.assertEqual({r["term"] for r in rows}, {"kept"})
        self.assertEqual(rows[0]["bg_ratio"], "12/90")               # was 12/12: only the genes of tested sets


class ExploreTest(unittest.TestCase):
    def setUp(self):
        self.rows = [{"method": "go_bp", "group": "all", "term_id": f"T{i}", "term": f"GOBP_TERM_{i}",
                      "gene_ratio": "2/10", "padj": str(p), "count": "2", "genes": "A;B"}
                     for i, p in enumerate((1e-6, 0.03, 0.2, 0.9))]
        self.ev = Evidence(id="E4", tool="enrich_pathways", title="t", status="ok", params={},
                           tables={"enrichment": "x.tsv"})

    def test_cutoff_and_counts_are_sent_with_the_terms(self):
        data = explore_data(self.ev, lambda name: [dict(r) for r in self.rows])
        self.assertEqual(data["padj_cutoff"], 0.05)
        self.assertEqual(data["n_significant"], {"go_bp|all": 2})    # the table also holds the two that fail
        self.assertEqual(len(data["enrichment"]), 4)
        self.ev.params = {"padj": 0.01}
        self.assertEqual(explore_data(self.ev, lambda name: [dict(r) for r in self.rows])["n_significant"],
                         {"go_bp|all": 1})

    def test_colours_follow_the_palette_of_the_run(self):
        table = lambda name: [dict(r) for r in self.rows]
        default = explore_data(self.ev, table)["palette"]
        self.assertEqual(default, common.Palette("chippeakanno").colors(10))
        self.assertEqual(explore_data(self.ev, table, palette="npg")["palette"], common.Palette("npg").colors(10))
        self.assertEqual(explore_data(self.ev, table, palette="no-such")["palette"], default)

    def test_script_marks_what_is_not_significant(self):
        js = (Path(common.__file__).resolve().parents[1] / "static" / "explore.js").read_text()
        for needle in ("padj_cutoff", "sigOnly", "significant only", "niceTicks"):
            self.assertIn(needle, js)


class FigureTest(unittest.TestCase):
    def test_drawing_leaves_the_matplotlib_session_alone(self):
        import matplotlib
        before = (matplotlib.get_backend(), matplotlib.rcParams["font.size"], matplotlib.rcParams["axes.spines.top"])
        matplotlib.rcParams["font.size"] = 9.5
        self.addCleanup(matplotlib.rcParams.__setitem__, "font.size", before[1])
        tmp = temp_dir(self)
        path = common.save_figure(lambda fig: fig.add_axes([0.1, 0.1, 0.8, 0.8]).plot([0, 1], [0, 1]), tmp, "f")
        self.assertTrue(Path(path).is_file())
        self.assertEqual((matplotlib.get_backend(), matplotlib.rcParams["font.size"],
                          matplotlib.rcParams["axes.spines.top"]), (before[0], 9.5, before[2]))

    def test_dot_sizes_span_the_counts_shown(self):
        small, large = figures.dot_sizes([8, 11])
        self.assertGreater(large / small, 5)                          # 8 and 11 genes looked the same before
        self.assertEqual(len(set(figures.dot_sizes([4, 4, 4]))), 1)

    def test_dotplot_and_gene_network_are_drawn(self):
        tmp = temp_dir(self)
        rows = [{"method": "m", "group": g, "term": f"GOBP_LONG_TERM_NAME_NUMBER_{i}", "padj": 10.0 ** -(i + 2),
                 "count": 3 + i, "gene_ratio": f"{3 + i}/40", "genes": "A;B;C"}
                for g in ("promoter", "distal", "all") for i in range(5)]
        self.assertTrue(Path(figures.dotplot(rows, "Pathway enrichment: m", tmp, "dot", padj_cutoff=0.05)).is_file())
        terms = [{"term": f"T{i}", "count": 6 + i, "padj": 1e-5} for i in range(4)]
        links = [(f"T{i}", g) for i in range(4) for g in ["Stat5a", "Thy1", "Pdcd1", "Il2rb", f"Own{i}a", f"Own{i}b"]]
        colour = {f"T{i}": c for i, c in enumerate(common.Palette("chippeakanno").colors(4))}
        self.assertTrue(Path(figures.gene_concept_figure(terms, links, colour, "Gene-pathway network: m", tmp,
                                                         "cnet")).is_file())

    def test_network_notes_are_captions_not_drawn_text(self):
        self.assertIn("module", figure_note("map_go_bp"))
        self.assertIn("hubs", figure_note("cnet_go_bp"))
        self.assertEqual(figure_note("go_bp"), "")
        source = Path(figures.__file__).read_text()
        self.assertNotIn("Dark genes belong to several", source)
        self.assertNotIn("Node size: genes in the term", source)


class SmallFixesTest(unittest.TestCase):
    def test_offline_is_set_per_thread(self):
        seen = {}
        common.set_offline(True)
        self.addCleanup(common.set_offline, False)
        worker = threading.Thread(target=lambda: seen.setdefault("other", common.is_offline()))
        worker.start()
        worker.join()
        self.assertTrue(common.is_offline())
        self.assertFalse(seen["other"])                               # another run in the same process

    def test_chromosomes_sort_naturally(self):
        chroms = ["chr10", "chrX", "chr2", "chrM", "chr1", "chrUn_GL456239"]
        self.assertEqual(sorted(chroms, key=common.chrom_key), ["chr1", "chr2", "chr10", "chrX", "chrM", "chrUn_GL456239"])

    def test_cards_use_readable_labels(self):
        self.assertEqual(summary_label("n_nonstandard_chrom"), "Peaks on non-standard contigs")
        self.assertEqual(summary_label("some_new_key"), "Some new key")

    def test_command_line_runs_keep_the_png_previews(self):
        base = ["run", "--peaks", "p.bed", "--genome", "mm10", "--out", "o"]
        self.assertFalse(build_parser().parse_args(base).no_previews)
        self.assertTrue(build_parser().parse_args(base + ["--no-previews"]).no_previews)


class CompareTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(temp_dir(self))
        for name, prom, term in (("wt", 60.0, "GOBP_T_CELL_ACTIVATION"), ("ko", 20.0, "GOBP_CELL_CYCLE")):
            write(self.tmp, f"{name}/results/{name}_feature_distribution.tsv",
                  f"Annotation\tFreq\tPct\nPromoter (<=1kb)\t{int(prom)}\t{prom}\n"
                  f"Distal Intergenic\t{int(100 - prom)}\t{100 - prom}\n")
            write(self.tmp, f"{name}/results/{name}_enrich1_enrichment.tsv",
                  "method\tgroup\tterm_id\tterm\tgene_ratio\tbg_ratio\tpvalue\tpadj\tcount\tgenes\n"
                  f"go_bp\tall\t{term}\t{term}\t5/50\t20/9000\t1e-8\t1e-6\t5\tA;B;C;D;E\n"
                  "go_bp\tall\tGOBP_SHARED\tGOBP_SHARED\t4/50\t30/9000\t1e-5\t1e-3\t4\tA;B;C;D\n"
                  "go_bp\tall\tGOBP_NOT_SIG\tGOBP_NOT_SIG\t1/50\t30/9000\t0.4\t0.8\t1\tA\n"
                  "go_bp\tpromoter\tGOBP_PROMOTER_ONLY\tGOBP_PROMOTER_ONLY\t3/20\t30/9000\t1e-5\t1e-3\t3\tA;B;C\n")

    def test_two_runs_give_one_feature_figure_and_one_dot_plot(self):
        runs = parse_runs([f"WT={self.tmp / 'wt'}", str(self.tmp / "ko")])
        self.assertEqual(list(runs), ["WT", "ko"])
        res = compare_runs(runs, self.tmp / "out", "cmp")
        self.assertEqual(set(res["figures"]), {"features", "pathways_go_bp"})
        for path in list(res["figures"].values()) + list(res["tables"].values()):
            self.assertTrue(Path(path).is_file(), path)
        rows = common.read_tsv(res["tables"]["pathways"])
        self.assertEqual({r["term"] for r in rows}, {"GOBP_T_CELL_ACTIVATION", "GOBP_CELL_CYCLE", "GOBP_SHARED"})
        feats = common.read_tsv(res["tables"]["features"])
        self.assertEqual((feats[0]["Annotation"], feats[0]["WT"], feats[0]["ko"]), ("Promoter (<=1kb)", "60.0", "20.0"))

    def test_one_run_or_a_missing_folder_is_an_error(self):
        with self.assertRaisesRegex(ValueError, "at least two"):
            parse_runs([str(self.tmp / "wt")])
        self.assertEqual(main(["compare", str(self.tmp / "wt"), str(self.tmp / "absent"), "--out", str(self.tmp / "o")]), 2)


if __name__ == "__main__":
    unittest.main()

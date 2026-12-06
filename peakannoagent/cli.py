"""Command line: `peakanno-agent run|annotate|check|login|tools|web`."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import os
import sys

from .config import CREDENTIALS_HELP, DEFAULT_MODEL, anthropic_credentials,SUPPORTED_GENOMES, RunConfig, build_biology, load_biology_file
from .engine import Engine, REFERENCE_OPTIONS

PALETTE_HELP = ("Figure colours: chippeakanno (default), npg (Nature style), spectral, or a Matplotlib colormap name "
                "(e.g. Set2, Dark2, tab10, viridis, RdYlBu_r)")
from .tools import TOOLS


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="peakanno-agent", description=__doc__)
    from . import __version__
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="Annotate peaks, find pathways/motifs/regulators, write an HTML report.")
    run.add_argument("--peaks", required=True, help="BED (or TSV with Chr/Start/End) peak file")
    run.add_argument("--genome", required=True, help=f"{', '.join(SUPPORTED_GENOMES)} (or mouse/human)")
    run.add_argument("--out", required=True, help="Output directory")
    run.add_argument("--prefix", default="run", help="Prefix for output files")
    bio = run.add_argument_group("known biology")
    bio.add_argument("--biology", help="Free-text description of the experiment and what is known")
    bio.add_argument("--biology-file", help="JSON with biology fields, or a text/markdown notes file")
    bio.add_argument("--assay", help='e.g. "TF ChIP-seq", "ATAC-seq", "H3K27ac CUT&Tag"')
    bio.add_argument("--target", help="ChIPped TF or histone mark, e.g. Tox or H3K27ac")
    bio.add_argument("--cell-type")
    bio.add_argument("--condition", help="Treatment or comparison")
    bio.add_argument("--expected-genes", help="Comma-separated genes expected to be bound (positive controls)")
    bio.add_argument("--expected-tfs", help="Comma-separated TFs expected to drive these peaks")
    bio.add_argument("--gmt", help="Custom gene signatures (GMT) to test")
    bio.add_argument("--rnaseq", help="Differential expression table (gene, log2FC, padj columns)")
    run.add_argument("--blacklist", help="Blacklist BED to remove (e.g. ENCODE mm10 blacklist)")
    run.add_argument("--no-previews", action="store_true",
                     help="Do not keep results/.preview (PNG copies of the figures). The report embeds its own "
                          "copies; the web app shows these when it opens the run")
    win = run.add_argument_group("annotation windows (default: -2000/+500 bp promoter, 300 bp downstream, "
                                 "100 kb distal; when set, fixed for the whole run, also in agent mode)")
    win.add_argument("--promoter-upstream", type=int, help="Promoter window upstream of a TSS, bp")
    win.add_argument("--promoter-downstream", type=int, help="Promoter window downstream of a TSS, bp")
    win.add_argument("--downstream-bp", type=int, help="Width of the 'Downstream' feature after a gene end, bp")
    win.add_argument("--distal-max-distance", type=int,
                     help="Peaks farther than this from every TSS are not linked to a gene, bp")
    run.add_argument("--reference", default="gencode",
                     help="Gene models for annotation: gencode (default), gencode:<release> "
                          "(e.g. gencode:v44, gencode:vM25), refseq or ucsc")
    run.add_argument("--gtf", help="Annotate against this GTF file instead (GENCODE, Ensembl, RefSeq or custom)")
    run.add_argument("--palette", default="chippeakanno", help=PALETTE_HELP)
    run.add_argument("--offline", action="store_true", help="No ChIP-Atlas / literature / GEO calls. Gene models and gene sets are still "
                          "downloaded once if they are not in the cache")
    run.add_argument("--no-llm", action="store_true", help="Fixed analysis plan, no Claude interpretation")
    run.add_argument("--model", default=DEFAULT_MODEL)
    run.add_argument("--effort", default="high", choices=["low", "medium", "high", "xhigh", "max"])
    run.add_argument("--max-turns", type=int, default=40)
    run.add_argument("--chipatlas-wait", type=float, default=25.0,
                     help="Minutes the deterministic plan waits for ChIP-Atlas (default 25)")

    ann = sub.add_parser("annotate", help="Annotate peaks only: features, nearest genes, tables and figures. "
                                          "Fast; no agent, no enrichment.")
    ann.add_argument("--peaks", required=True, help="BED (or TSV with Chr/Start/End) peak file")
    ann.add_argument("--genome", required=True, help=f"{', '.join(SUPPORTED_GENOMES)} (or mouse/human)")
    ann.add_argument("--out", required=True, help="Output directory")
    ann.add_argument("--prefix", default="run", help="Prefix for output files")
    ann.add_argument("--reference", default="gencode",
                     help="Gene models: " + "; ".join(f"{k}: {v}" for k, v in REFERENCE_OPTIONS.items()))
    ann.add_argument("--gtf", help="Annotate against this GTF file instead")
    ann.add_argument("--promoter-upstream", type=int, default=2000, help="Promoter window upstream of a TSS, bp")
    ann.add_argument("--promoter-downstream", type=int, default=500, help="Promoter window downstream of a TSS, bp")
    ann.add_argument("--downstream-bp", type=int, default=300,
                     help="Width of the downstream feature after a transcript end, bp (default 300)")
    ann.add_argument("--distal-max-distance", type=int, default=100000,
                     help="Peaks further than this from any TSS are not linked to a gene, bp")
    ann.add_argument("--gene-types", default="auto", choices=["auto", "protein_coding", "all"],
                     help="Genes to annotate against: protein-coding (default) or all")
    ann.add_argument("--palette", default="chippeakanno", help=PALETTE_HELP)
    ann.add_argument("--no-figures", action="store_true", help="Write tables only")
    ann.add_argument("--no-download", action="store_true", help="Use cached gene models only; never download")

    cmp_ = sub.add_parser("compare", help="Compare finished runs side by side: feature distribution per sample "
                                          "and a shared pathway dot plot.")
    cmp_.add_argument("runs", nargs="+", metavar="NAME=DIR",
                      help="Two or more output folders of `run` or `annotate` (NAME= is optional: the folder name)")
    cmp_.add_argument("--out", required=True, help="Output directory")
    cmp_.add_argument("--prefix", default="compare", help="Prefix for output files")
    cmp_.add_argument("--group", default="all", choices=["all", "promoter", "distal"],
                      help="Peak group whose enriched terms are compared (default all)")
    cmp_.add_argument("--methods", help="Comma-separated collections to plot (default: every collection found)")
    cmp_.add_argument("--padj", type=float, default=0.05, help="Adjusted p cutoff (default 0.05)")
    cmp_.add_argument("--top", type=int, default=8, help="Top terms per run (default 8)")
    cmp_.add_argument("--palette", default="chippeakanno", help=PALETTE_HELP)

    chk = sub.add_parser("check", help="Check the installation: packages, HOMER, cache, credentials, network.")
    chk.add_argument("--genome", default="mm10")
    chk.add_argument("--offline", action="store_true", help="Check local dependencies without contacting public services.")

    login = sub.add_parser("login", help="Sign in to the Claude API with the browser (for agent mode and the "
                                         "chat). No API key to copy.")
    login.add_argument("--no-browser", action="store_true",
                       help="Print the sign-in address instead of opening a browser (remote machines)")
    login.add_argument("--yes", action="store_true",
                       help="Download Anthropic's sign-in helper without asking, when it is not installed")

    sub.add_parser("tools", help="List the agent's tools.")

    web = sub.add_parser("web", help="Start the web app: submit runs, watch progress, search results, chat.")
    web.add_argument("--runs-dir", default="runs", help="Where runs are written (default ./runs)")
    web.add_argument("--host", default="127.0.0.1")
    web.add_argument("--port", type=int, default=8766)
    web.add_argument("--model", default=DEFAULT_MODEL, help="Default model for agent runs and the chat")
    web.add_argument("--open", action="store_true", help="Open the browser")
    web.add_argument("--debug", action="store_true")
    return p


def cmd_run(args) -> int:
    file_fields = load_biology_file(args.biology_file) if args.biology_file else {}
    biology = build_biology(file_fields, description=args.biology, assay=args.assay, target=args.target,
                            cell_type=args.cell_type, condition=args.condition,
                            expected_genes=args.expected_genes, expected_tfs=args.expected_tfs,
                            custom_gmt=args.gmt, rnaseq=args.rnaseq)
    config = RunConfig(peaks=args.peaks, genome=args.genome, out_dir=args.out, prefix=args.prefix,
                       biology=biology, blacklist=args.blacklist, reference=args.reference, gtf=args.gtf,
                       palette=args.palette, keep_previews=not args.no_previews, offline=args.offline,
                       use_llm=not args.no_llm,
                       model=args.model, effort=args.effort, max_turns=args.max_turns,
                       chipatlas_wait_min=args.chipatlas_wait, promoter_upstream=args.promoter_upstream,
                       promoter_downstream=args.promoter_downstream, downstream_bp=args.downstream_bp,
                       distal_max_distance=args.distal_max_distance)
    if config.use_llm:
        try:
            import anthropic  # noqa: F401
        except ImportError:
            print("Agent mode needs the Anthropic SDK: pip install 'peakannoagent[agent]' (or use --no-llm).",
                  file=sys.stderr)
            return 2
        if anthropic_credentials() is None and sys.stdin.isatty() and sys.stderr.isatty():
            answer = input("Agent mode needs a Claude API sign-in. Sign in with the browser now? [Y/n] ")
            if answer.strip().lower() in ("", "y", "yes"):
                sign_in(no_browser=False, assume_yes=False)
        if anthropic_credentials() is None:
            # stop before any work: without credentials the agent cannot start, and the fallback
            # (the fixed plan) is not what the user asked for
            print("Agent mode needs Anthropic credentials. " + CREDENTIALS_HELP + " Or run with --no-llm.",
                  file=sys.stderr)
            return 2
    from .agent import execute
    manifest = execute(config)
    print(manifest["report"])
    print(f"Analysis status: {manifest['status']}", file=sys.stderr)
    return {"success": 0, "partial": 3, "failed": 1}[manifest["status"]]


def cmd_compare(args) -> int:
    from .compare import compare_runs, parse_runs
    from .config import split_list
    res = compare_runs(parse_runs(args.runs), args.out, args.prefix, group=args.group, padj=args.padj, top=args.top,
                       methods=split_list(args.methods) or None, palette=args.palette)
    for name, n in res["n_peaks"].items():
        print(f"{name}: {n:,} peaks")
    for kind in ("figures", "tables"):
        for path in res[kind].values():
            print(path)
    for note in res["notes"]:
        print(f"note: {note}", file=sys.stderr)
    return 0


def cmd_annotate(args) -> int:
    from . import engine
    from .engine import common
    common.set_offline(args.no_download)
    palette = engine.resolve_palette(args.palette)
    result = engine.run_annotation(engine.read_peak_file(args.peaks), args.out, args.prefix, genome=args.genome,
                                   reference=args.reference, gtf=args.gtf,
                                   promoter_upstream=args.promoter_upstream,
                                   promoter_downstream=args.promoter_downstream,
                                   distal_max_distance=args.distal_max_distance,
                                   downstream_bp=args.downstream_bp, gene_types=args.gene_types,
                                   draw_figures=not args.no_figures, palette=palette)
    summary = Path(args.out) / f"{args.prefix}_annotation.json"
    summary.write_text(json.dumps(result, indent=1))
    ref, t = result["reference"], result["timing_sec"]
    print(f"{result['n_peaks']:,} peaks annotated against {ref['source']} ({ref['genome']}, "
          f"{ref['genes_used']:,} {ref['gene_types'].replace('_', '-')} genes) in {sum(t.values()):.1f} s",
          file=sys.stderr)
    for feature, pct in result["feature_pct"].items():
        print(f"  {pct:6.2f}%  {feature}", file=sys.stderr)
    for warning in result["warnings"]:
        print(f"warning: {warning}", file=sys.stderr)
    print(summary)
    return 0


def cmd_check(args) -> int:
    info = Engine().run("session_info", {"genome": args.genome})["result"]
    ready = not info["required_missing"]
    print(f"Python {info['python']}")
    for pkg, ver in sorted(info["packages"].items()):
        print(f"  ok       {pkg} {ver}")
    for pkg in info["missing"]:
        print(f"  missing  {pkg}")
    print(f"HOMER findMotifsGenome.pl: {'found' if info['homer'] else 'not found (motif enrichment is skipped)'}")
    print(f"Cache: {info['cache_dir']} ({len(info['cached_references'])} gene-model reference(s) built)")
    from .external import available
    for name, cmd in available().items():
        print(f"{ {'snv': 'SimpNetworkViz', 'pathwayagent': 'PathwayAgent'}[name]}: {cmd or 'not found (optional)'}")
    try:
        import anthropic
        print(f"anthropic SDK: {anthropic.__version__}")
    except ImportError:
        print("anthropic SDK: not installed (needed for agent mode; --no-llm works without it)")
    from .signin import find_ant
    print(f"Sign-in helper (ant): {find_ant() or 'not installed (`peakanno-agent login` offers to download it)'}")
    print(f"Anthropic credentials: "
          f"{anthropic_credentials() or 'none (run `peakanno-agent login` or set ANTHROPIC_API_KEY)'}")
    if args.offline:
        return 0 if ready else 1
    from .http import get_text
    for name, url in [("Europe PMC", "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=CTCF&format=json&pageSize=1"),
                      ("NCBI E-utilities", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json"),
                      ("ChIP-Atlas", "https://chip-atlas.org/wabi_endpoint_status")]:
        try:
            get_text(url, timeout=20)
            print(f"{name}: reachable")
        except Exception as err:
            print(f"{name}: unreachable ({err})")
    return 0 if ready else 1


def sign_in(no_browser: bool, assume_yes: bool) -> int:
    """Browser sign-in with Anthropic's `ant`, downloading it first when the user agrees."""
    from . import signin
    ant = signin.find_ant()
    if ant is None:
        if not assume_yes:
            if not sys.stdin.isatty():
                print("The sign-in needs Anthropic's `ant` program, which is not installed. Run "
                      "`peakanno-agent login --yes` to download it, or set ANTHROPIC_API_KEY.", file=sys.stderr)
                return 2
            answer = input(f"The sign-in uses Anthropic's `ant` program, which is not installed. Download it "
                           f"(about 15 MB, from {signin.HELPER_SOURCE}) into the PeakAnnoAgent cache? [Y/n] ")
            if answer.strip().lower() not in ("", "y", "yes"):
                print("Nothing was downloaded.", file=sys.stderr)
                return 2
        ant = signin.install_ant(lambda msg: print(msg, file=sys.stderr))
    code = signin.login_in_terminal(ant, no_browser=no_browser)
    found = anthropic_credentials()
    if code == 0 and found:
        print(f"Signed in: {found}. Agent mode and the chat are ready.", file=sys.stderr)
        return 0
    print("The sign-in did not finish. Run `peakanno-agent login` again, or set ANTHROPIC_API_KEY.", file=sys.stderr)
    return code or 1


def cmd_login(args) -> int:
    if os.environ.get("ANTHROPIC_API_KEY") or os.environ.get("ANTHROPIC_AUTH_TOKEN"):
        print("Note: ANTHROPIC_API_KEY (or ANTHROPIC_AUTH_TOKEN) is set and takes priority over a browser "
              "sign-in. Unset it to use the sign-in.", file=sys.stderr)
    return sign_in(no_browser=args.no_browser, assume_yes=args.yes)


def cmd_tools(_args) -> int:
    for tool in TOOLS.values():
        net = " [network]" if tool.needs_network else ""
        print(f"{tool.name}{net}\n  {tool.description}\n")
    return 0


def cmd_web(args) -> int:
    try:
        from .web import serve
    except ImportError:
        print("The web app needs Flask: pip install 'peakannoagent[web]'", file=sys.stderr)
        return 2
    serve(args.runs_dir, args.host, args.port, model=args.model,
          open_browser=args.open, debug=args.debug)
    return 0


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return {"run": cmd_run, "annotate": cmd_annotate, "compare": cmd_compare, "check": cmd_check, "login": cmd_login,
                "tools": cmd_tools, "web": cmd_web}[args.command](args)
    except (FileNotFoundError, ValueError, RuntimeError, json.JSONDecodeError) as err:
        print(f"error: {err}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

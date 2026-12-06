# Changelog

## Unreleased

### Added

- **Sign in with Claude.** Agent mode and the chat no longer need an API key to be found and copied.
  The web app shows a **Sign in with Claude** button wherever credentials are missing (the "How to run"
  step and the chat), and `peakanno-agent login` does the same from a terminal; `peakanno-agent run`
  offers the sign-in when it is started in a terminal without credentials. The sign-in opens the Claude
  Console in the browser and is carried out by Anthropic's `ant` program (`ant auth login`), whose login
  profile the Anthropic SDK reads by itself. PeakAnnoAgent never reads or stores the tokens.
- **The sign-in program is fetched on request.** When `ant` is not installed, PeakAnnoAgent asks first
  and then downloads the build for the computer (macOS, Linux or Windows; Intel or ARM) from
  github.com/anthropics/anthropic-cli into its cache, after checking the SHA-256 published with the
  release. `PEAKANNOAGENT_ANT` points at a copy of your own. Apache Ant (the Java build tool with the
  same name) is recognised and not used.
- **A refused or expired sign-in is explained.** When the Claude API rejects the credentials, the run
  log, the report and the chat say to sign in again instead of showing the raw error.

- **`peakanno-agent compare`.** Two or more finished runs side by side: one stacked feature bar per
  sample and, per gene-set collection, a dot plot with one panel per sample. It reads the tables the
  runs wrote; nothing is recomputed.
- **Overview at a glance (web app).** The Overview shows the feature distribution and the three leading
  pathway modules, and every tile opens the part it summarises. Figures enlarge on click.
- **Annotation windows in the web form** (Advanced): promoter upstream and downstream, distal limit.

### Fixed (review of 2026-12-06)

- **Peaks per gene were over-counted.** A promoter peak whose nearest gene is its promoter gene was
  counted twice for that gene, so `n_peaks` in the RNA-seq integration table and in the positive-control
  check was too high (Pdcd1 in the bundled example: 6 instead of 5), and `min_abs_distance` was 0 for
  every promoter gene. A peak now counts once per gene; the distance is that of the nearest gene.
- **Hub genes depended on the alphabet.** The gene-pathway network kept the first 25 genes of each
  pathway, and gene lists are alphabetical, so hubs late in the alphabet were lost for large pathways.
  Hubs are now counted over every gene, and the most shared genes are drawn first.
- **Enrichment background.** The background of the public libraries is every annotated gene of the
  library, counted before the 10-500 size filter, as documented and as clusterProfiler does. It was the
  genes of the tested sets only. Adjusted p-values change slightly.
- **The pathway explorer showed terms that are not significant.** It drew the best 20 terms whatever
  their adjusted p. It now shows significant terms only (a tick box brings the others back, in grey),
  marks the cutoff with a dashed line, says how many significant terms there are, uses round axis
  ticks, and takes its colours from the palette of the run.
- **"Enriched gene sets" tile** counted a term once per peak group (promoter, distal, all). It now
  counts distinct terms (`n_significant_terms` in the enrichment summary).
- **Figures of command-line runs in the web app.** `run` keeps `results/.preview` (PNG copies), so the
  web app shows the figures instead of embedded PDFs; `--no-previews` drops them.
- **Matplotlib session.** Drawing a figure no longer switches the backend or changes `rcParams` of the
  calling notebook or script.
- **Offline mode** is set per run, not per process, so two web runs with different settings do not
  affect each other.
- Smaller: annotation tables are in natural chromosome order (chr2 before chr10);
  `--downstream-bp 0` no longer flags a "Downstream" overlap; a failed QC figure no longer fails QC; HOMER
  has a time limit (`PEAKANNO_HOMER_TIMEOUT`, default 6 h); the engine accepts `mouse`/`human` for the
  motif scan; the search result of a promoter peak lists all its promoter genes; the H3K4me3 example
  text no longer says motifs are skipped.

### Changed figures
- HTML report: a sidebar ("On this page") links to every section and to each result block (E1, E2, …),
  stays in view while scrolling and marks the block being read. On narrow screens and in print it is
  hidden and the row of section links at the top is used instead.
- Interactive pathway explorer (web page and HTML report): the "Top terms" chart uses larger type
  (term names 15 px, numbers 13 px), wraps long names onto two lines instead of cutting them, and has
  an axis title; collections are buttons with their number of significant terms; terms can be sorted
  by significance, gene count or gene ratio and searched by term name or gene symbol; hovering shows a
  card with padj, gene ratio and the first genes. Network and gene-pathway map labels are larger too.
- Collections are named in full in figure titles and in the explorer (`go_bp` -> "GO Biological
  Process", `custom` -> "Custom signatures (your GMT)"); table columns and file names keep the keys.
- Network figures: larger labels (enrichment map 17 pt terms / 21 pt module names; gene-pathway
  network 14 pt genes / 17 pt pathways).

- **Dot plot.** One panel per peak group with the gene ratio on the x-axis; dot sizes span the counts
  shown (8 and 11 genes no longer look alike); the colour scale starts at the cutoff; the canvas is
  sized from its content.
- **Gene-pathway network.** Gene and pathway labels are kept apart, the canvas is cropped to the
  drawing, and a legend replaces the note.
- **Feature distribution.** The stacked bar comes first, with percentages on the bar and peak counts in
  the legend.
- **No notes inside images.** The reading notes of the enrichment map and the gene-pathway network are
  captions in the report and the web app.
- Evidence cards use readable labels ("Peaks on non-standard contigs" instead of "N Nonstandard Chrom").

### Limits

- The button works only for a browser on the computer that runs the web app (opened as
  `http://127.0.0.1` or `http://localhost`). In Docker or on a remote server it says so; set
  `ANTHROPIC_API_KEY` there.
- A Claude Console account with credits is still needed. Usage is billed to that account, not to a
  claude.ai chat plan.

## 1.2.0

### Fixed in this release

- **Annotation windows for `run`.** `run` takes `--promoter-upstream`, `--promoter-downstream`,
  `--downstream-bp` and `--distal-max-distance`, as `annotate` does. A value given on the command line is
  fixed for the whole run: the fixed plan uses it, and in agent mode the agent is told and
  `annotate_peaks` uses it whatever the agent passes. Options left out keep the defaults (or the agent's
  choice). Negative values are rejected before any work (exit code 2).
- **Peak files with Ensembl-style chromosome names** (`1`, `X`, `MT`) are read with the `chr` prefix
  added (`chr1`, `chrX`, `chrM`) when no name in the file has it, and QC and annotation report this as a
  warning. Before, the run failed with "No valid peaks remain after QC". Unplaced Ensembl contigs keep
  their names and are removed by QC as non-standard.
- **Feature pie legend.** A long label (for example `Downstream (<=1500bp) (1.71%)`) no longer runs past
  the right edge: the figure is widened to fit the legend.
- **Legacy key.** `EvidenceStore.add` no longer reads the `r_warnings` key of the R engine (removed in 1.1.0).
- **Documentation figures.** `docs/demo/without_agent` was regenerated with 1.2.0, and the README figures
  that come from it (`docs/figures/*.png` except `report.png`, and `docs/figures/demo/without_agent_*.png`)
  were redrawn. Images of agent runs (`report.png`, `with_agent_*`, `docs/figures/web/*`) were not changed.

### Fixed in the 2026-12-02 round (see `debug_120126.txt`)

Behaviour changes:

- **Default gene-set collections**: one default, `go_bp`, `kegg` and `hallmark`, for
  `run_enrichment()`, the `enrich_pathways` tool and the fixed plan. `run_enrichment()` called
  without `methods` used to test `go_bp` only and now tests the three libraries. The tool no longer
  requires `methods`.
- **Agent mode without credentials** stops at once with a message and exit code 2, in the command
  line and in the web form, instead of logging an SDK error and running the fixed plan. When the
  agent starts and then fails, the fixed plan still runs and the exit code is still 3, and the
  report now says that the agent was requested but did not complete.
- **Motif scan**: above `max_peaks` the highest-scoring peaks are scanned (BED column 5) instead
  of the first peaks in file order. Peak scores are kept through QC, so the cleaned and
  promoter/distal BED files have a fifth column when the input has a score.
- **Positive controls**: expected TFs are reported as "not tested" when the run has neither a
  motif nor a ChIP-Atlas result, instead of "0/N recovered".
- **Window sizes** below zero are rejected with an error (exit code 2).
- **Feature labels**: a downstream window that is not a whole number of kb is labelled in bp
  (`Downstream (<=1500bp)`); promoter bins are sorted numerically.
- **Peak files without the `chr` prefix**: `run` names the cause in its error (1.2.0: Ensembl-style
  names are now given the prefix, see above); `annotate` no longer adds the "> 100 kb from any TSS"
  warning for peaks that have no TSS at all.
- New option `--downstream-bp` for `annotate`, `downstream_bp` in the `annotate_peaks` tool and in
  the R function.

Text corrections: the report Methods paragraph (nine feature labels and promoter bins, enrichment
background, SimpNetworkViz cutoff actually used, ChIP-Atlas statistics attributed to the service),
README, `docs/methods.md`, `docs/agent_design.md`, and the install line of the R interface.

## 1.1.0 — add-features

PeakAnnoAgent is now one Python package. The R package and every Bioconductor dependency are gone.

- **Python analysis engine** (`peakannoagent.engine`), replacing the R engine:
  - fast peak annotation: gene models are parsed once and cached, then peaks are annotated with
    array lookups; about a second for the whole step on the bundled example, well under a second
    of annotation for 100,000 peaks, 6-10 s once to build a reference
  - one genomic feature per peak (promoter, 5' UTR, 3' UTR, exon, intron, downstream, distal
    intergenic), the nearest TSS and gene, and all promoter-bound genes
  - peak QC, pathway over-representation (hypergeometric test, Benjamini-Hochberg), enrichment
    maps and gene-pathway networks, all figures drawn with Matplotlib as vector PDF
- **Gene models**: `--reference gencode` (default; pinned release per build), `gencode:<release>`,
  `refseq`, `ucsc`, or `--gtf <file>`. Peaks are annotated against protein-coding genes by default
  (`--gene-types all` for every gene). The web form has the same choice.
- **Figure colours**: `--palette chippeakanno` (ChIPpeakAnno's default colours, the default), `npg`
  (Nature Publishing Group), `spectral`, or any Matplotlib colormap name. Also in the web form, the MCP `start_run` tool and the R functions.
- **Figures**: larger type throughout; enrichment-map modules are laid out by their links inside
  rounded outlines instead of on a grid. Figures are written as PDF only: the PNG copies the report
  embeds (300 dpi) are removed when the report is written, so there is no `.preview` folder in the output.
- **`peakanno-agent annotate`**: annotation only, with its tables, eight figures and a JSON summary.
- **Python API**: `build_reference`, `read_peak_file`, `annotate_peaks`, `run_annotation`,
  `run_peak_qc`, `run_enrichment`, `Engine`.
- **R interface** (`r/PeakAnnoAgent`): `annotate_peaks()` and `run_analysis()` call the program and
  return data frames. It needs only `jsonlite`.
- **Gene sets** come from MSigDB 2024.1 (human and mouse) and Enrichr (mouse KEGG), downloaded once
  and cached. Methods: `go_bp`, `go_mf`, `go_cc`, `hallmark`, `reactome`, `wikipathways`, `kegg`,
  `tf_targets`, `immunesigdb`, `cell_types`, `custom`. The old `msigdb_*` names still work.
- Reference data is cached in `~/.cache/peakannoagent` (`PEAKANNOAGENT_CACHE` to change).
  `--offline` still skips ChIP-Atlas, literature and GEO; reference data is fetched once if missing.
- Reports embed each figure once instead of twice, which roughly halves their size.
- Documentation site in the MACS3 layout, published to GitHub Pages by a workflow.

Removed or changed behaviour:

- ChIPpeakAnno, ChIPseeker, clusterProfiler, ReactomePA, msigdbr, monaLisa and rGREAT are no
  longer used. The `great_enrichment` tool is removed.
- Motif enrichment needs HOMER. Without it the step is skipped, and a skipped motif step no longer
  makes a run "partial".
- The default gene models are GENCODE instead of the UCSC knownGene package; the annotation output
  files are named `<prefix>_peak_genes.tsv`, `<prefix>_feature_*`, `<prefix>_tss_*` and
  `<prefix>_region_*` instead of `<prefix>_chippeakanno_*`.
- `--rscript`, `PEAKANNOAGENT_RSCRIPT` and the `chipseeker_crosscheck` tool argument are removed.
- The repository layout is a standard Python project: `peakannoagent/`, `tests/`, `pyproject.toml`
  at the root; examples are bundled in `peakannoagent/examples/`.

Later additions:

- **Interpretation without the agent**: runs with `--no-llm` now include an automated, rule-based
  reading of the results (where the peaks are, pathway themes, candidate regulators, positive
  controls, expression), each statement linked to its result.
- **Interactive pathway views** in the web app and report show readable pathway names wrapped onto
  several rows, keep labels apart and use the same colours and module names as the PDF figures.
- **Sign in with the browser**: agent mode and the chat accept an `ant auth login` profile as well
  as `ANTHROPIC_API_KEY`; messages say how to sign in when no credentials are found.
- **Figures**: module names are written out ("Module 1: ...") and explained in the figure; long
  names wrap and are never cut; gene-pathway networks grow to fit pathways with many genes.
- **Lookups work on Python builds without root certificates** (python.org on macOS): the HTTP
  helper falls back to the system certificate bundle; verification stays on.
- **Documentation**: Tutorial 6 walks through a real ENCODE run with every figure; the bundled
  without-agent demo is regenerated with the current engine.

## 1.0.2 — update-network-plots

Release preparation, 2026-11-12. See `docs/release_1.0.2.md` for validation and external checks.

- Correct BED-to-GRanges conversion and half-open blacklist overlaps; reject fractional coordinates and empty QC results.
- Import data.table in the installed R package, repair fixture discovery, move the source test runner out of installed test discovery, and document previously undocumented exports.
- Record successful, partial and failed analyses consistently in manifests, reports, CLI exit codes, web jobs and MCP reports. Preserve partial outputs and expose pathway-method failures.
- Isolate web jobs with unique, exclusively created directories; preserve outcomes across restarts, separate uploaded inputs, and write status/evidence/manifests atomically.
- Bundle the R engine and examples in Python wheels and source distributions. Align R/Python versions at 1.0.2 and require Python 3.10 or later.
- Add input SHA-256 fingerprints, runtime versions, unique tool logs, local dependency checks and explicit integration-test switches.
- Add GitHub Actions checks, resolved Python constraints, a Bioconductor container recipe and mouse/human biological validation with a CTCF motif positive control.
- Treat empty pathway results as a valid network skip and preserve genomic boundary/sequence warnings in reports.

- Pathway networks redrawn in the SimpNetworkViz / AutoAnnotate style, so they are no longer crowded:
  - each module is laid out on its own, and the modules are packed in rows with room for their labels
  - every module has a tinted outline and its name (`M1: ...`) above it, with one colour per module
  - node labels sit under the nodes; links between modules are faint
  - terms that join no module are grey, with no outline
  - the legend is drawn at the bottom, and the figure size follows the layout
- The gene–pathway network uses the same module colours. Genes found in a single pathway take that
  pathway's tint, and genes shared by several pathways are dark.
- The interactive pathway network uses the same layout, outlines and colours as the figure.
- Network node tables gain `x`/`y` columns (the figure layout, in inches).
- Pathway modules are now reproducible: Louvain clustering is seeded.
- `ggrepel` is no longer needed.

## 1.0.1

Public release.

- Four example peak sets on the home page, each runnable in one click or editable first:
  - Exhausted CD8 T cells, ATAC-seq (synthetic, mm10, 351 peaks, with signatures and RNA-seq)
  - CTCF ChIP-seq, K562 (ENCODE ENCFF582SNT, hg38, 1000 strongest peaks)
  - H3K27ac ChIP-seq, human CD8 T cells (ENCODE ENCFF283CAQ, hg38, 1000 strongest peaks)
  - H3K4me3 ChIP-seq, mouse bone-marrow macrophages (ENCODE ENCFF813FPW, mm10, 800 strongest peaks)
- Interactive pathway explorer in the Pathways card of the run page and in the HTML report: a clickable
  top-terms chart, a draggable pathway network (enrichment map, coloured by module) and a gene–pathway
  map. Click a pathway to list its genes, click a gene to see its pathways, peaks and expression; every
  view downloads as SVG, PNG or TSV. No external libraries.
- Every figure has PNG and PDF download links; the run page has a "Download all" zip of the report,
  evidence and every table and figure. New JSON routes: `/api/runs/<id>/explore/<E>` and
  `/api/runs/<id>/table/<E>/<name>`.
- MIT licence, author and contact recorded in the Python package, R package and README.

## 0.2.0

- Analysis agent, web app, search, chat, external tools (ChIP-Atlas, Europe PMC, GEO), HTML report.

## 0.1.0

- R package scaffold.

# Example: 200 memory T cell peaks

A small peak set with its gene list, and the finished PeakAnnoAgent run made from it. Use it to try
the peak-to-pathway route: peaks are annotated to genes by
[PeakAnnoAgent](https://github.com/helenhuangmath/PeakAnnoAgent), and the gene lists can then go
through PathwayAgent.

## Files

| Path | What it is |
|---|---|
| `input/tmem_peaks_mm10.bed` | The peak list: 200 peaks, mm10, BED5 (chrom, start, end, peak id, score) |
| `input/tmem_peaks_design.tsv` | How each peak was placed: `promoter` (90), `distal` (80) or `background` (30), and the gene it was placed near |
| `input/tmem_genes.txt` | The 131 memory T cell genes the promoter and distal peaks were placed near, one per line |
| `peakannoagent_fixed/tmem_report.html` | The PeakAnnoAgent report (open it in a browser) |
| `peakannoagent_fixed/tmem_manifest.json`, `tmem_evidence.json` | Run record: settings, steps, versions, and every result behind the report |
| `peakannoagent_fixed/results/` | Tables and figures: peak-to-gene table, feature distribution, enrichment, pathway networks, HOMER motifs, ChIP-Atlas |

The peaks are a designed test set, not an experiment: they were placed at promoters and distal sites
of known memory T cell genes, with 30 background peaks added.

## How the result was made

PeakAnnoAgent 1.2.0, fixed plan (no language model), online, on 2026-12-05:

```bash
peakanno-agent run --peaks input/tmem_peaks_mm10.bed --genome mm10 \
  --out peakannoagent_fixed --prefix tmem --no-llm \
  --cell-type "memory T cells" \
  --expected-genes "Il7r,Sell,Ccr7,Tcf7,Lef1,Bcl2,Klf2,S1pr1" \
  --biology "200 test peaks: promoter and distal peaks placed near memory T cell genes, plus 30 background peaks."
```

The run finished with status `success` in about 5.6 minutes. Steps that ran: peak QC, annotation
(GENCODE vM25), pathway enrichment, pathway networks (SimpNetworkViz), HOMER known motifs, ChIP-Atlas
co-binding, the expected-gene check, and literature and GEO searches.

What to know before using it:

- **No PathwayAgent consensus is included.** That step was skipped because PathwayAgent was not
  installed on the machine that made the run.
- **No agent-mode run is included.** Only the fixed plan was run.
- **Paths in the JSON files were rewritten** from the original machine to `/work/...`. The files in
  this folder are otherwise as PeakAnnoAgent wrote them.

## Result in brief

- All 200 peaks passed QC; 98 were classed as promoter and 102 as distal.
- Expected genes with a peak: Il7r, Tcf7, Lef1, Bcl2, Klf2. Without one: Sell, Ccr7, S1pr1.

## Run the gene list through PathwayAgent

```bash
python -m pathwayagent run docs/demo/example_tmem_200peaks/input/tmem_genes.txt \
  --organism mmusculus --out results/tmem_genes
```

The peak-linked gene lists that PeakAnnoAgent derived (promoter, distal, all) are in
`peakannoagent_fixed/results/tmem_peak_gene_sets.tsv`.

# Methods

How each analysis step works. The Methods section of every report states the same, with the gene
models and gene-set versions used in that run.

## Peak QC

Peaks are read as zero-based, half-open intervals. QC counts duplicated intervals, peaks on
non-standard contigs and peaks that overlap a blacklist, reports the width distribution and peaks
per chromosome, and writes a cleaned peak set (standard chromosomes, no duplicates, no blacklisted
peaks) that later steps use. Chromosome names in Ensembl/NCBI style (`1`, `X`, `MT`) are given the `chr`
prefix on reading (`chr1`, `chrX`, `chrM`) when no name in the file has it, to match the gene models;
QC reports this as a warning. Unplaced Ensembl contigs (for example `GL456210.1`) keep their names and
are removed as non-standard.

## Gene models

| `reference` | Gene models |
|---|---|
| `gencode` (default) | GENCODE basic: hg38 v46, hg19 v46lift37, mm39 vM35, mm10 vM25 |
| `gencode:<release>` | a chosen GENCODE release |
| `refseq` | NCBI RefSeq (UCSC ncbiRefSeq GTF) |
| `ucsc` | UCSC knownGene (UCSC knownGene GTF) |
| `gtf = <file or URL>` | any GTF with `gene_id` and `transcript_id` |

The GTF is parsed once into sorted arrays of transcription start sites, exons, introns, UTRs (the
exonic parts outside each transcript's coding range) and transcript ends, and cached. Peaks are
annotated against protein-coding genes unless `gene_types` is `all`. When a GTF carries no gene
types, genes with a coding sequence are called protein-coding.

## Peak annotation

- **Feature.** Each peak gets the first that applies of: promoter (the peak overlaps the window
  from `promoter_upstream` bp upstream to `promoter_downstream` bp downstream of any TSS), 5' UTR,
  3' UTR, first exon, other exon, first intron, other intron, downstream (within `downstream_bp`, 300 bp
  by default, past a
  transcript end), distal intergenic. When the promoter window is wider than 1 kb (the default
  window is), the promoter label carries a 1-kb distance bin: `Promoter (<=1kb)`,
  `Promoter (1-2kb)`, and so on.
- **Nearest gene.** The gene of the TSS nearest to the peak centre, with the signed distance
  (negative upstream of the gene).
- **Promoter genes.** Every gene with a TSS whose promoter window the peak overlaps.
- **Region class.** `promoter`; `distal` if the nearest TSS is within `distal_max_distance`
  (100 kb); otherwise `distal_far`, which is not linked to a gene.
- **Gene sets.** `promoter` (promoter genes), `distal` (nearest genes of distal peaks) and `all`
  (their union), with the annotated genes of the same gene models as the background.

Nearest-gene links are associations and do not establish enhancer targets.

## Pathway enrichment

Each gene set is tested for over-representation in each gene-set library with the hypergeometric
test, and p-values are adjusted with the Benjamini-Hochberg method within each library and gene
set. For the public libraries the background is the annotated genes that occur in the library, and
sets of 10-500 genes are tested; for your own GMT the background is all annotated genes and sets
of 3 genes or more are tested. Gene symbols are matched without regard to case. When no method is
named, `go_bp`, `kegg` and `hallmark` are tested (the same default in the Python API, the agent tool
and the fixed plan).

| Method | Source |
|---|---|
| `go_bp`, `go_mf`, `go_cc`, `hallmark`, `reactome`, `wikipathways`, `tf_targets`, `cell_types` | MSigDB 2024.1, human and mouse collections |
| `immunesigdb` | MSigDB 2024.1 C7 ImmuneSigDB (human; matched to mouse genes by symbol) |
| `kegg` | MSigDB KEGG Medicus (human), Enrichr KEGG 2019 (mouse) |
| `custom` | your GMT file |

## Pathway networks

- **Enrichment map.** The 30 most significant terms are nodes. Two terms are linked when the
  Jaccard index of their hit genes is at least 0.25, keeping each term's three strongest links.
  Modules are found by greedy modularity clustering and named after their most significant term.
- **Gene-pathway network.** The lead terms of the modules, filled up to five terms with the next
  most significant terms; at most 25 genes are linked per term;
  genes in two or more of those terms are reported as hubs.

## Motif enrichment

Known-motif enrichment uses HOMER `findMotifsGenome.pl` on 200 bp windows centred on the peaks
when HOMER and its genome package are installed. Otherwise the step is
skipped. At most 5,000 peaks are scanned. When the set is larger, the 5,000 peaks with the highest
score (column 5 of the BED, narrowPeak or broadPeak file, or a `score` column) are used, ties in
file order; a file without scores gives its first 5,000 peaks in file order, which for a sorted
file are the first chromosomes only, and the step says so in a warning. The rule that was used
is recorded as `selection` in the result and stated in the report. MACS2 writes an integer score
(`int(-10*log10 q)`) in column 5, so peaks can tie at the cut.

## Public data and literature

Co-binding with public ChIP-seq and ATAC-seq experiments is taken from ChIP-Atlas Enrichment Analysis;
fold enrichment, p-values and Q-values are those reported by the service (Fisher's exact test
against a random-permutation background, Benjamini-Hochberg correction, computed remotely). The
package downloads and summarises that table. Papers come
from Europe PMC and datasets from NCBI GEO.

## Reporting standard

Every tool result has an evidence ID. The report cites only those IDs and the PMIDs and accessions
retrieved in the run; any other citation is struck through. Failed and skipped steps are shown with
their reason.

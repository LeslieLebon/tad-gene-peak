# TADGenePeak: link ChIP-seq and ATAC-seq peaks to genes by TAD in R

Which genes could a ChIP-seq or ATAC-seq peak regulate? The nearest gene is not always the right one. TADGenePeak is a small R package that links **TADs, genes and peaks**: a peak and a gene are linked when they sit in the same topologically associating domain (TAD). Use it to assign peaks, enhancers or differentially accessible regions (DARs) to candidate target genes with Hi-C domains, beyond nearest-gene peak annotation.

- **Bring your own files, or pick public ones.** 674 TAD sets (human and mouse), ENCODE ChIP-seq, ATAC-seq and DNase-seq peaks, TCGA ATAC-seq peaks and GENCODE genes, all already processed.
- **See each result in UCSC.** The report has one link per TAD and per gene-peak pair, with the public tracks you picked already displayed (for ENCODE peaks, the signal too). TADs and peak-gene links are drawn as arcs.
- **Test the link with differential genes.** A permutation test accounts for the fact that TADs with many genes hit everything more often.

![rs6983267, POU5F1B and MYC in the same TAD](man/figures/myc_example.png)

**New here? Read the [step-by-step guide](docs/guide.md).**

## Install

```r
install.packages(c("BiocManager", "remotes", "optparse"))
BiocManager::install("LeslieLebon/tad-gene-peak")
```

## Quick start

With public data only:

```r
library(TADGenePeak)

listPublicTADs("hg38", cell = "MCF7")               # pick TADs
searchEncodePeaks("hg38", "MCF-7", target = "CTCF")  # pick peaks

res <- linkTADGenePeak(
    tads = "ucsc:tads3dgb_265",   # VCaP TADs, 3D Genome Browser
    genes = "gencode:v50",
    peaks = "tcga:PRAD",          # prostate cancer ATAC-seq, TCGA
    genome = "hg38", geneType = "protein_coding", maxDistance = 500000
)
writeResults(res, "prostate")     # tables and prostate_report.html
```

With your own files (the small example files are made up):

```r
ex <- function(f) system.file("extdata", f, package = "TADGenePeak")
res <- linkTADGenePeak(ex("tads.bed"), ex("genes.gtf"), ex("dar.csv"),
    genome = "hg38", deg = ex("deg.csv"))
```

From the command line:

```bash
CLI=$(Rscript -e 'cat(system.file("scripts/tad_gene_peak.R", package = "TADGenePeak"))')
Rscript $CLI --list tads --genome hg38 --cell MCF7
Rscript $CLI --genome hg38 --tads my_tads.bed --genes gencode:v50 --peaks my_peaks.narrowPeak --deg deg.csv --out results
```

## Public data

| Data | Source | Genomes | How to list it |
|---|---|---|---|
| TADs | 3D Genome Browser 2.0 (494 sets), ENCODE (163), Dixon 2012, Rao 2014, TAD Map | hg38, hg19, mm10, mm9 (one set) | `listPublicTADs()` |
| Peaks | ENCODE ChIP-seq, ATAC-seq, DNase-seq | hg38, hg19, mm10 | `searchEncodePeaks()` |
| Peaks | TCGA ATAC-seq, 23 cancer types | hg38 | `listTCGAPeaks()` |
| Genes | GENCODE | hg38, hg19, mm10, mm9 | `listPublicGenes()` |

Files are downloaded from their source on first use, then kept on your computer. The first use of a GENCODE annotation takes about a minute. Please cite the original studies: the `reference` column gives the GEO, ENCODE or 4DN accession.

**Are the boundaries supported by CTCF?** The tool asks if you want to see CTCF (`ctcf = TRUE` or `FALSE` answers in advance; `--ctcf yes` or `no` on the command line). If so, for public data on hg38, hg19 or mm10, the ENCODE CTCF signal and peaks of the TAD cells are added to the UCSC links, with the same treatment if ENCODE has it, otherwise from untreated cells. If ENCODE has no CTCF for these cells, those of the peaks are used, and the track says so. For your own files, give the cell type with `cell = "MCF-7"`. CTCF near a boundary supports it but does not prove it: CTCF also binds inside TADs, and some boundaries have none.

**Which TADs?** Use the cell type you study, or a close one. The `ucsc:tadsEncode` and `rao2014` sets hold contact domains, which are smaller than classical TADs and leave large parts of the genome out. The other sets cover most of the genome.

## Your own files

- **TADs:** BED, BEDPE, or a table with `chr`, `start`, `end`.
- **Genes:** GTF, GFF3, BED6 or a table.
- **Peaks or DARs:** BED, narrowPeak, broadPeak, CSV or TSV. Extra columns such as log2FC and FDR are kept.
- **Differential genes (optional):** a table with a gene name or id, and either a `status` column (`up`/`down`) or `log2FoldChange` and `padj`.

BED files are read as 0-based, tables with a header as 1-based. All files must use the same genome. The package checks this for public data only.

## Results

- `*_links.tsv`: one row per TAD-gene-peak trio. `distance_to_tss` is negative when the peak is upstream. `gene_rank` ranks the genes linked to each peak: differential genes first, then the closest TSS.
- `*_tads.tsv`: one row per TAD, with its genes, number of peaks and peak density. With `deg`, `deg_status` is `up`, `down`, `mixed`, `none` or `no_gene`.
- `*_stats.tsv` (with `deg`): do TADs with only up (or only down) genes hold a peak more often than expected? Read `enrichment` and `permutation_p`.
- `*_boundaries.tsv`: share of TAD boundaries with a CTCF peak within 20 kb, and the same share after moving the boundaries by 100 to 300 kb.
- `*_report.html`: clickable UCSC links.

**Privacy:** nothing you load is sent anywhere. A UCSC link holds only public data and the coordinates of the row you click (its TAD, or its peak and gene), which UCSC receives when you open it. Your other peaks and TADs are not in the links, unless you ask for it: with `showMine = TRUE` (`--show-mine yes`), your peaks and the differential genes of the region (up in red, down in blue) are displayed too, so UCSC receives them. Name your tracks with `trackNames = c(peaks = "p53 ChIP", deg = "KO vs WT", tads = "My Hi-C")` (`--peaks-name`, `--deg-name`, `--tads-name`).

**Your bigWig files:** `signal = c("p53 ChIP" = "p53.bw")` (`--signal "p53 ChIP=p53.bw"`). The file is not uploaded: with `showMine`, the signal of the region, in up to 150 bins, is written in the link, with a second, coarser curve that lets you zoom out 10 times. Zooming in does not add detail, and there is no signal further away. To see the whole genome at full resolution, open the file in [IGV-Web](https://igv.org/app/) (it stays on your computer), or put the file on a public web address and give its `https://` link instead. The bigWig must be on the same genome as the other files. Opening a link hides the other UCSC tracks of your current session.

## How it works

- A gene belongs to the TAD that holds its TSS; a peak to the TAD that holds its summit (narrowPeak) or centre. `peakOverlap = TRUE` assigns a peak to every TAD it touches.
- `merge = TRUE` first merges TADs that overlap by at least 10 bp.
- The permutation test shuffles the up/down/none labels among genes, so the gene count and the peaks of each TAD stay the same. The chi-squared and Fisher p-values, which ignore this bias, are given for comparison.

## Example: a cancer risk variant and MYC

The colorectal cancer risk variant rs6983267 lies in a gene desert. The nearest protein-coding TSS is *POU5F1B*, 13 kb away. The gene it is best known to act on is *MYC*, 334 kb away. TADGenePeak links the H3K27ac peak over the variant to exactly two protein-coding genes, *POU5F1B* and *MYC*.

| Gene | Distance from peak summit to TSS | Nearest gene |
|---|---|---|
| *POU5F1B* | 12,853 bp | yes |
| *MYC* | 333,998 bp | no |

Reproduce it with [`inst/scripts/myc_example.R`](inst/scripts/myc_example.R). Data (hg19): TADs from DLD-1 cells ([ENCFF569KNS](https://www.encodeproject.org/files/ENCFF569KNS/)), H3K27ac peaks from HCT116 cells ([ENCFF590YIB](https://www.encodeproject.org/files/ENCFF590YIB/)), GENCODE v19 genes. Evidence for *MYC*: [Pomerantz et al., 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2763485) and [Sur et al., 2012](https://pubmed.ncbi.nlm.nih.gov/23118011/).

**What this example does not show**

- The tool lists candidates. It does not rank *MYC* above *POU5F1B* or prove regulation.
- This locus was chosen because the answer is known and the TAD holds few genes. Genome-wide, the same files give a median of 9 candidate genes per linked peak.
- The result depends on the TADs used. Of 13 ENCODE hg19 files checked, 7 place the variant and the *MYC* TSS in the same TAD.
- It also depends on the peaks used. A second HCT116 H3K27ac file ([ENCFF282NVG](https://www.encodeproject.org/files/ENCFF282NVG/)) has no peak at the variant.

## Limits

- Each gene has one TSS: the start of the gene in the annotation. Genes with several promoters, and other annotation versions, can give other distances.
- Sharing a TAD does not prove regulation. Links are candidates to test.
- The permutation test treats genes as independent. Neighbouring genes that respond together make its p-values too optimistic.
- Use expressed genes rather than all genes as the background of the test.

## Related work

[InTAD](https://bioconductor.org/packages/InTAD/) also links enhancers and genes within TADs, using the correlation of their signals across samples. TADGenePeak needs no sample matrix: it works from a list of peaks, and adds public data and UCSC links.

## Tests

```bash
R CMD build . && R CMD check TADGenePeak_*.tar.gz
```

## License

[GPL-3](LICENSE)

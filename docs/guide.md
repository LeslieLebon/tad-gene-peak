Link peaks and genes by TAD, from input files to UCSC
================
Leslie Cohen

- [What the package does](#what-the-package-does)
- [Install](#install)
- [A first run](#a-first-run)
- [Input files](#input-files)
- [Public data](#public-data)
- [How genes and peaks are linked](#how-genes-and-peaks-are-linked)
- [Read the tables](#read-the-tables)
- [See the results in UCSC](#see-the-results-in-ucsc)
  - [Are the TAD boundaries supported by
    CTCF?](#are-the-tad-boundaries-supported-by-ctcf)
- [Show your own data in UCSC](#show-your-own-data-in-ucsc)
  - [bigWig files and zooming](#bigwig-files-and-zooming)
- [Privacy](#privacy)
- [Command line](#command-line)
- [Common problems](#common-problems)

# What the package does

A ChIP-seq or ATAC-seq peak does not always act on the nearest gene.
TADGenePeak links a peak and a gene when both sit in the same
topologically associating domain (TAD). It then:

1.  ranks the candidate genes of each peak;
2.  tests if TADs with differential genes hold a peak more often than
    expected;
3.  writes tables and a web page where each row opens the UCSC Genome
    Browser.

A link is a candidate to test. Sharing a TAD does not prove regulation.

# Install

``` r
install.packages(c("BiocManager", "remotes", "optparse"))
BiocManager::install("LeslieLebon/tad-gene-peak")
```

# A first run

The package holds small made-up files, so this example runs offline.

``` r
library(TADGenePeak)
```

``` r
ex <- function(f) system.file("extdata", f, package = "TADGenePeak")

res <- linkTADGenePeak(
    tads = ex("tads.bed"),
    genes = ex("genes.gtf"),
    peaks = ex("dar.csv"),
    deg = ex("deg.csv"),
    genome = "hg38"
)
#> 2 differential genes, 2 found among the genes.
#> 3 TADs, 5 genes (1 outside TADs), 3 peaks (0 outside TADs), 5 links.
res$links[, c("tad_id", "gene_name", "peak_id", "distance_to_tss", "gene_rank", "gene_status")]
#>   tad_id gene_name          peak_id distance_to_tss gene_rank gene_status
#> 1  TAD_A     GeneA chr1:18901-19101           -1000         1          up
#> 2  TAD_A     GeneB chr1:18901-19101           50999         2        none
#> 3  TAD_A     GeneA chr1:74901-75101           55000         1          up
#> 4  TAD_A     GeneB chr1:74901-75101           -5001         2        none
#> 5  TAD_C     GeneD chr2:39901-40101           30000         1        down
```

Write the tables and the web page:

``` r
out <- file.path(tempdir(), "example")
basename(writeResults(res, out))
#> [1] "example_links.tsv"   "example_tads.tsv"    "example_stats.tsv"   "example_report.html"
```

# Input files

| Input                         | Argument | Formats                                                                                   |
|-------------------------------|----------|-------------------------------------------------------------------------------------------|
| TADs                          | `tads`   | BED, BEDPE, or a table with `chr`, `start`, `end`                                         |
| Genes                         | `genes`  | GTF, GFF3, BED6 or a table                                                                |
| Peaks or DARs                 | `peaks`  | BED, narrowPeak, broadPeak, CSV, TSV                                                      |
| Differential genes (optional) | `deg`    | a table with a gene name or id, and `status` (`up`/`down`) or `log2FoldChange` and `padj` |
| Signal (optional)             | `signal` | bigWig                                                                                    |

- **All files must use the same genome.** The package checks this for
  public data and, when they hold chromosome 1, for local bigWig files.
  It cannot check it for your BED files or tables.
- BED files are read as 0-based, tables with a header as 1-based.
- With `log2FoldChange` and `padj`, a gene is differential when `padj`
  is below `maxPadj` (0.05) and the fold change passes `minLFC` (0).

# Public data

Each input can be a public data set, given by its id. Files are
downloaded from their source on first use, then kept on your computer.

``` r
tads <- listPublicTADs("hg38", cell = "MCF7")
nrow(tads)
#> [1] 4
head(tads$id)
#> [1] "ucsc:tadsEncode_ENCSR660LPJ" "ucsc:tads3dgb_462"           "ucsc:tads3dgb_461"          
#> [4] "ucsc:tads3dgb_313"
```

These need an internet connection:

``` r
searchEncodePeaks("hg38", "MCF-7", target = "CTCF") # ENCODE peaks
listTCGAPeaks()                                     # TCGA ATAC-seq peaks
listPublicGenes("hg38")                             # GENCODE genes
```

You can mix public data and your own files:

``` r
res <- linkTADGenePeak(
    tads = "ucsc:tads3dgb_265", # VCaP TADs, 3D Genome Browser
    genes = "gencode:v50",
    peaks = "my_peaks.narrowPeak",
    deg = "my_deg.csv",
    genome = "hg38", geneType = "protein_coding"
)
```

Use TADs from the cell type you study, or a close one. The `reference`
column of `listPublicTADs()` gives the study to cite.

# How genes and peaks are linked

- A gene belongs to the TAD that holds its transcription start site
  (TSS).
- A peak belongs to the TAD that holds its summit (narrowPeak) or its
  centre. With `peakOverlap = TRUE`, it belongs to every TAD it touches.
- `maxDistance` drops the pairs that are too far apart.
- `merge = TRUE` first merges TADs that overlap by at least 10 bp.

# Read the tables

**Links** (`res$links`, `*_links.tsv`): one row per TAD, gene and peak.
`distance_to_tss` is negative when the peak is upstream of the gene.
`gene_rank` ranks the genes of each peak: differential genes first, then
the closest TSS.

**TADs** (`res$tads`, `*_tads.tsv`): one row per TAD.

``` r
res$tads[, c("tad_id", "n_genes", "n_peaks", "up_genes", "down_genes", "deg_status")]
#>   tad_id n_genes n_peaks up_genes down_genes deg_status
#> 1  TAD_A       2       2    GeneA                    up
#> 2  TAD_B       1       0                           none
#> 3  TAD_C       1       1               GeneD       down
```

**Statistics** (`res$stats`, `*_stats.tsv`), when `deg` is given:

``` r
res$stats[, c("deg_status", "fraction_with_peak", "expected_fraction", "enrichment", "permutation_p")]
#>   deg_status fraction_with_peak expected_fraction enrichment permutation_p
#> 1         up                  1         0.7118848   1.404722             1
#> 2       down                  1         0.7022809   1.423932             1
```

- `fraction_with_peak`: share of the TADs with only up (or only down)
  genes that hold a peak.
- `expected_fraction`: the same share when the up, down and none labels
  are shuffled among the genes. Each TAD keeps its genes and peaks, so
  TADs with many genes do not bias the result.
- `enrichment`: the first divided by the second. Around 1 means no more
  than expected.
- `permutation_p`: p-value of this test.

These example files are too small for a meaningful p-value. Use
expressed genes as the background, not all genes. The test treats genes
as independent, so neighbouring genes that respond together make the
p-value too optimistic.

# See the results in UCSC

Open `*_report.html` and click on a row. For public data, the link shows
the TADs, the peaks and, for ENCODE, their signal. An arc joins the two
boundaries of each TAD (first table), or the peak and the gene (second
table).

<img src="../vignettes/images/public_tracks.png" alt="UCSC view of the MYC TAD with a TAD arc, CTCF signal and peaks, and H3K27ac signal and peaks" width="100%" />

*The TAD that holds MYC (hg19, highlighted): TADs of DLD-1 cells, CTCF
and H3K27ac of HCT116 cells, ENCODE.*

Opening a link hides the other UCSC tracks of your current session.

## Are the TAD boundaries supported by CTCF?

The package asks if you want to see CTCF; `ctcf = TRUE` or `FALSE`
answers in advance. For public data on hg38, hg19 or mm10, it looks in
ENCODE for CTCF in the cells of the TADs, with the same treatment if
there is one, otherwise untreated. If there is none, it uses the cells
of the peaks, and the track says so. For your own files, name the cells:

``` r
res <- linkTADGenePeak("my_tads.bed", "gencode:v50", "my_peaks.bed",
    genome = "hg38", cell = "MCF-7", ctcf = TRUE)
res$boundaries
```

`res$boundaries` gives the share of boundaries with a CTCF peak within
20 kb, and the same share after moving the boundaries by 100 to 300 kb.
The first should be clearly higher. CTCF near a boundary supports it but
does not prove it.

# Show your own data in UCSC

By default, your peaks and genes are **not** in the links. With
`showMine = TRUE`, they are, and you can name the tracks:

``` r
res <- linkTADGenePeak("ucsc:tads3dgb_140", "gencode:v50", "my_peaks.bed",
    deg = "my_deg.csv", genome = "hg38", showMine = TRUE,
    trackNames = c(peaks = "My peaks", deg = "KO vs WT"),
    signal = c("My ChIP" = "my_chip.bw"))
writeResults(res, "my_results")
```

<img src="../vignettes/images/own_tracks.png" alt="UCSC view with a user's differential genes in red and blue, peaks and signal" width="100%" />

*Up genes are red and down genes blue. This image uses public data in
place of a user’s files (CTCF in MCF 10A, ENCODE ENCFF132JHE and
ENCFF593ZYF), and made-up differential genes.*

A link has a limited length. It holds at most 80 peaks and 20
differential genes: those of the region first, then those around it. The
track name says how many are shown.

## bigWig files and zooming

|              | Local file                         | File on the web (`https://`)                    |
|--------------|------------------------------------|-------------------------------------------------|
| Example      | `signal = c(ChIP = "chip.bw")`     | `signal = c(ChIP = "https://site.org/chip.bw")` |
| Sent to UCSC | the curve around the row you click | the address; UCSC reads the file                |
| Shown when   | `showMine = TRUE`                  | always                                          |
| Zoom in      | no more detail                     | full resolution                                 |
| Zoom out     | up to 10 times                     | the whole genome                                |

A bigWig file is too large for a link, so for a local file the link
holds two curves:

- **the region**, in at most 150 bins (the maximum of each bin);
- **“zoom out”**, coarser, which covers 10 times the region.

<img src="../vignettes/images/zoom_out.png" alt="After zooming out, the detailed curve covers the centre and the zoom out curve covers the whole window" width="100%" />

*After zooming out: the first curve stops at the edges of the region,
the second one goes on.*

Further away there is no signal. **An empty area there means “not in the
link”, not “no peak”.** Click on another row to see another region.

To move freely across the genome at full resolution without sending your
data, open the bigWig in [IGV-Web](https://igv.org/app/): choose the
genome, then *Tracks \> Local File*. IGV reads the file in your browser;
it has no server to receive it.

# Privacy

- Your files are never uploaded.
- A link holds the coordinates of its row. UCSC receives them when you
  open it.
- With `showMine = TRUE`, a link also holds your peaks, differential
  genes and signal in and around its region. UCSC receives them when you
  open it. The report itself holds them too, so share it with care.
- A file with a web address can be read by anyone who has the address.

# Command line

``` bash
CLI=$(Rscript -e 'cat(system.file("scripts/tad_gene_peak.R", package = "TADGenePeak"))')

Rscript $CLI --list tads --genome hg38 --cell MCF7
Rscript $CLI --genome hg38 --tads ucsc:tads3dgb_140 --genes gencode:v50 \
    --peaks my_peaks.bed --deg my_deg.csv --ctcf yes --show-mine yes \
    --peaks-name "My peaks" --deg-name "KO vs WT" --signal "My ChIP=my_chip.bw" \
    --out my_results
```

`--help` lists all the options.

# Common problems

| Problem                          | What to check                                                                                                                        |
|----------------------------------|--------------------------------------------------------------------------------------------------------------------------------------|
| Few or no links                  | Are all files on the same genome?                                                                                                    |
| My peaks are not in UCSC         | Use `showMine = TRUE`.                                                                                                               |
| No signal track                  | Give a bigWig file with `signal`. A BED file holds positions only. If the bigWig lacks a chromosome, its links have no signal track. |
| The signal stops when I zoom out | See “bigWig files and zooming” above.                                                                                                |
| The bigWig is refused            | It is on another genome: the message says which one, if known.                                                                       |

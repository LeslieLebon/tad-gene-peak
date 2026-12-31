test_that("links stay within a TAD", {
    l <- run("chip_peaks.bed")$links
    expect_setequal(paste(l$tad_id, l$gene_name, l$peak_id),
        c("TAD_A GeneA peak1", "TAD_A GeneA peak2", "TAD_A GeneB peak1",
            "TAD_A GeneB peak2", "TAD_B GeneC peak3", "TAD_C GeneD peak4"))
})

test_that("distances are signed by strand", {
    l <- run("chip_peaks.bed")$links
    d <- function(g, p) l$distance_to_tss[l$gene_name == g & l$peak_id == p]
    expect_equal(d("GeneA", "peak1"), -1000)
    expect_equal(d("GeneB", "peak1"), 50999)
    expect_equal(d("GeneB", "peak2"), -5001)
})

test_that("genes are ranked by distance, differential genes first", {
    rank <- function(l, g, p) l$gene_rank[l$gene_name == g & l$peak_id == p]
    l <- run("chip_peaks.bed")$links
    expect_equal(c(rank(l, "GeneA", "peak2"), rank(l, "GeneB", "peak2")), 2:1)
    l <- run("chip_peaks.bed", deg = ex("deg.csv"))$links
    expect_equal(c(rank(l, "GeneA", "peak2"), rank(l, "GeneB", "peak2")), 1:2)
    expect_false(l$nearest_gene[l$gene_name == "GeneA" & l$peak_id == "peak2"])
})

test_that("chromosome styles are matched and extra columns kept", {
    l <- run("dar.csv")$links
    expect_equal(nrow(l), 5)
    expect_true(all(c("peak_log2FoldChange", "peak_padj") %in% names(l)))
})

test_that("differential genes annotate the TADs", {
    t <- run("chip_peaks.bed", deg = ex("deg.csv"))$tads
    expect_equal(t$deg_status, c("up", "none", "down"))
    expect_equal(t$up_genes, c("GeneA", "", ""))
    expect_equal(t$peaks_per_kb[1], 0.02)
    both <- data.frame(gene = c("G1", "G2"), status = c("up", "down"))
    expect_equal(run("chip_peaks.bed", deg = both)$tads$deg_status,
        c("mixed", "none", "none"))
})

test_that("Ensembl versions are ignored", {
    g <- GRanges("chr1", IRanges::IRanges(1, 2),
        gene_id = "ENSG00000000001.5", gene_name = "X")
    deg <- data.frame(gene = "ENSG00000000001", status = "up")
    expect_equal(suppressMessages(TADGenePeak:::gene_status(g, deg)), "up")
})

test_that("TADs are merged from 10 bp of overlap", {
    g <- function(s, e) GRanges("chr1", IRanges::IRanges(s, e))
    expect_length(mergeTADs(g(c(1, 91), c(100, 200))), 1) # 10 bp
    expect_length(mergeTADs(g(c(1, 92), c(100, 200))), 2) # 9 bp
    expect_length(mergeTADs(g(c(1, 101), c(100, 200))), 2) # adjacent
    m <- mergeTADs(g(c(1, 20, 150), c(100, 50, 300)))
    expect_equal(c(start(m), end(m)), c(1, 150, 100, 300))
})

test_that("options and empty results work", {
    expect_equal(run("chip_peaks.bed", peakOverlap = TRUE)$tads$n_peaks,
        c(3, 1, 1))
    near <- run("chip_peaks.bed", maxDistance = 10000)$links
    expect_true(all(abs(near$distance_to_tss) <= 10000))
    far <- GRanges("chr9", IRanges::IRanges(10, 20))
    expect_warning(r <- run(far), "No link")
    expect_equal(nrow(r$links), 0)
})

test_that("inputs on different genomes are refused", {
    p <- readRegions(ex("dar.csv"))
    metadata(p)$genome <- "hg19"
    expect_error(run(p, genome = "hg38"), "different genomes")
    expect_error(run("nope.bed"), "File not found")
})

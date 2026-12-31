test_that("the uncorrected tests match chisq.test and fisher.test", {
    t <- data.frame(deg_status = rep(c("up", "none", "mixed"), c(30, 60, 5)),
        n_peaks = rep(c(1, 0, 2, 0, 1), c(20, 10, 20, 40, 5)))
    s <- TADGenePeak:::naive_test(t, "up")
    m <- matrix(c(20, 10, 20, 40), 2)
    expect_equal(s$odds_ratio, 4)
    expect_equal(s$chisq_p, chisq.test(m, correct = FALSE)$p.value)
    expect_equal(s$fisher_p, fisher.test(m)$p.value)
})

# TADs of very different sizes; peaks and differential genes are independent
# (effect = 0) or peaks favour TADs that hold an "up" gene.
simulate <- function(effect) {
    size <- rep(c(1, 5, 25), each = 100)
    tads <- GRanges("chr1", IRanges::IRanges(
        cumsum(c(1, head(size, -1) * 1000)), width = size * 1000))
    genes <- GRanges("chr1", IRanges::IRanges(
        seq(1, sum(size) * 1000, by = 1000) + 10, width = 1), strand = "+")
    genes$gene_id <- genes$gene_name <- paste0("g", seq_along(genes))
    status <- sample(c("up", "down", "none"), length(genes), TRUE,
        c(0.04, 0.04, 0.92))
    tad <- subjectHits(findOverlaps(genes, tads))
    up <- seq_along(tads) %in% tad[status == "up"]
    n <- rpois(length(tads), size / 10 + effect * up)
    peaks <- GRanges("chr1", IRanges::IRanges(
        rep(start(tads), n) + 500, width = 1))
    keep <- status != "none"
    suppressMessages(testTADs(tads, genes, peaks, data.frame(
        gene = genes$gene_id[keep], status = status[keep]), nPerm = 200))
}

test_that("the permutation test removes the TAD size bias", {
    set.seed(42)
    p <- vapply(1:25, function(i) {
        s <- simulate(0)
        c(s$chisq_p[1], s$permutation_p[1])
    }, numeric(2))
    expect_gt(mean(p[1, ] < 0.05), 0.8) # the plain test is almost always wrong
    expect_lt(mean(p[2, ] < 0.05), 0.25)
    expect_lt(simulate(2)$permutation_p[1], 0.05)
})

# Contingency table and uncorrected tests for one status, on the TAD table.
naive_test <- function(tads, status) {
    n <- function(s, peak) {
        sum(tads$deg_status == s & (tads$n_peaks > 0) == peak)
    }
    m <- matrix(c(n(status, TRUE), n(status, FALSE), n("none", TRUE),
        n("none", FALSE)), 2)
    testable <- all(rowSums(m) > 0) && all(colSums(m) > 0)
    data.frame(
        deg_status = status,
        tads_with_peak = m[1, 1], tads_without_peak = m[2, 1],
        none_with_peak = m[1, 2], none_without_peak = m[2, 2],
        odds_ratio = m[1, 1] * m[2, 2] / (m[2, 1] * m[1, 2]),
        chisq_p = if (testable) {
            suppressWarnings(chisq.test(m, correct = FALSE)$p.value)
        } else {
            NA_real_
        },
        fisher_p = if (testable) fisher.test(m)$p.value else NA_real_
    )
}

# Share of "up" and "down" TADs (mixed TADs excluded) that hold a peak.
peak_fraction <- function(tad_of_hit, status_of_hit, has_peak) {
    n <- length(has_peak)
    up <- tabulate(tad_of_hit[status_of_hit == "up"], n) > 0
    down <- tabulate(tad_of_hit[status_of_hit == "down"], n) > 0
    c(up = mean(has_peak[up & !down]), down = mean(has_peak[down & !up]))
}

test_status <- function(tads, gene_hits, status, n_perm) {
    out <- rbind(naive_test(tads, "up"), naive_test(tads, "down"))
    has_peak <- tads$n_peaks > 0
    tad <- subjectHits(gene_hits)
    gene <- queryHits(gene_hits)
    # Only genes inside a TAD are shuffled.
    pool <- unique(gene)
    gene <- match(gene, pool)
    status <- status[pool]
    observed <- peak_fraction(tad, status[gene], has_peak)
    permuted <- vapply(seq_len(n_perm), function(i) {
        peak_fraction(tad, sample(status)[gene], has_peak)
    }, numeric(2))
    permuted <- matrix(permuted, nrow = 2)
    out$fraction_with_peak <- unname(observed)
    out$expected_fraction <- rowMeans(permuted, na.rm = TRUE)
    out$enrichment <- out$fraction_with_peak / out$expected_fraction
    out$permutation_p <- vapply(1:2, function(i) {
        x <- permuted[i, !is.na(permuted[i, ])]
        if (is.na(observed[i]) || !length(x)) return(NA_real_)
        # Tolerance: equal fractions must count as ties.
        tail <- min(sum(x >= observed[i] - 1e-12), sum(x <= observed[i] + 1e-12))
        min(1, 2 * (tail + 1) / (length(x) + 1))
    }, numeric(1))
    out
}

#' Test the association between peaks and differentially expressed genes
#'
#' Asks whether TADs with only up-regulated (or only down-regulated) genes hold
#' a peak more often than expected.
#'
#' A plain chi-squared test on TADs is biased, because a large TAD with many
#' genes is more likely to hold both a peak and a differential gene by chance.
#' The permutation test shuffles the up/down/none labels among the genes. The
#' number of genes and the peaks of each TAD are unchanged, so this effect is
#' part of the expected value. Use `permutation_p` and `enrichment` to conclude;
#' the chi-squared and Fisher p-values are given for comparison only.
#'
#' The test assumes that genes are exchangeable. Neighbouring genes that respond
#' together make it somewhat too optimistic. Use expressed genes rather than all
#' genes as the background. Call [set.seed()] first for a reproducible p-value.
#'
#' @param tads,genes,peaks,deg,... Passed to [linkTADGenePeak()].
#' @return A `data.frame` with one row for `up` and one for `down`. TADs that
#'   hold both are excluded.
#' @export
#' @examples
#' ex <- function(f) system.file("extdata", f, package = "TADGenePeak")
#' set.seed(1)
#' testTADs(ex("tads.bed"), ex("genes.gtf"), ex("dar.csv"), ex("deg.csv"),
#'     nPerm = 100)
testTADs <- function(tads, genes, peaks, deg, ...) {
    linkTADGenePeak(tads, genes, peaks, deg = deg, ...)$stats
}

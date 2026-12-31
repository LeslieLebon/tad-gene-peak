test_that("the TAD catalogue is valid", {
    all <- lapply(c("hg38", "hg19", "mm10", "mm9"), listPublicTADs)
    expect_true(all(vapply(all, nrow, 1L) > 0))
    ids <- unlist(lapply(all, `[[`, "id"))
    expect_true(all(TADGenePeak:::is_public_id(ids)))
    hit <- listPublicTADs("hg38", "mcf7")
    expect_true("ucsc:tadsEncode_ENCSR660LPJ" %in% hit$id)
})

test_that("unknown or misplaced ids are refused", {
    expect_error(getPublicData("foo", "hg38"), "Unknown")
    expect_error(getPublicData("rao2014:K562", "hg38"), "not available")
    expect_error(getPublicData("tcga:BRCA", "hg19"), "not available")
    expect_error(listPublicTADs("hg18"), "must be one of")
})

test_that("UCSC links hold the region and the public tracks", {
    r <- data.frame(chr = "1", start = 100000, end = 2e6)
    u <- ucscLink(r, "hg38", highlight = r, tracks = list(
        list(tracks = "knownGene"),
        list(tracks = c("tadsEncode", "tadsEncode_X")),
        list(custom = "track name=\"a b\" bigDataUrl=https://e.org/x.bigBed")))
    expect_match(u, "db=hg38&position=chr1%3A100000-2000000", fixed = TRUE)
    expect_match(u, paste0("&tadsEncode_X=pack&tads=show",
        "&tadsEncode_hideKids=1&tadsEncode_X_sel=1"),
        fixed = TRUE)
    expect_match(u, "highlight=hg38.chr1%3A100000-2000000%23fff3b0",
        fixed = TRUE)
    # "hideTracks" would hide the custom tracks too.
    expect_false(grepl("hideTracks", u))
    text <- strsplit(URLdecode(sub(".*hgct_customText=", "", u)), "\n")[[1]]
    expect_equal(text, c("browser hide all", "browser pack knownGene",
        "browser pack tadsEncode",
        "track name=\"a b\" bigDataUrl=https://e.org/x.bigBed"))
    expect_match(ucscLink(r, "hg38"), "&hideTracks=1", fixed = TRUE)
    expect_match(ucscLink(r, "hg38", tracks = list(list(tracks = c("a", "a_b")))),
        "&tads_hideKids=1&hideTracks=1", fixed = TRUE)
})

test_that("the report escapes names and links every row", {
    res <- run("chip_peaks.bed", deg = ex("deg.csv"), genome = "hg38")
    res$tads$genes[1] <- "<script>"
    f <- suppressMessages(writeResults(res, tempfile()))
    html <- paste(readLines(f[4]), collapse = "\n")
    expect_false(grepl("<script>", html, fixed = TRUE))
    n <- lengths(regmatches(html, gregexpr(">UCSC</a>", html)))
    expect_equal(n, 3 + nrow(res$links))
})

test_that("TADs and peak-gene links are drawn as arcs", {
    r <- data.frame(chr = "1", start = 1, end = 2e6)
    u <- ucscLink(r, "hg38", arcs = list(
        data.frame(chr = "1", start = 1e6, end = 500001, name = "my TAD")))
    text <- strsplit(URLdecode(sub(".*hgct_customText=", "", u)), "\n")[[1]]
    expect_match(text[3], "type=interact")
    expect_equal(text[4], paste("chr1 500000 1000000 my_TAD 0 1 . 200,60,0",
        "chr1 500000 500001 . . chr1 999999 1000000 . ."))
    res <- run("chip_peaks.bed", genome = "hg38")
    rows <- res$tads
    region <- data.frame(chr = rows$chr, start = 1, end = 1e9)
    # A user's file: only the TAD of the row. Public TADs: the neighbours too.
    expect_equal(vapply(TADGenePeak:::tad_arcs(res, region, rows), nrow, 1L),
        rep(1L, nrow(rows)))
    res$publicTADs <- TRUE
    expect_true(max(vapply(TADGenePeak:::tad_arcs(res, region, rows), nrow,
        1L)) > 1)
})

test_that("CTCF comes from the same cells, then the same condition", {
    files <- data.frame(id = c("a", "b", "c", "d", "e"),
        cell = c("MCF-7", "MCF-7", "IMR-90", "liver", "K562"),
        class = c(rep("cell line", 3), "tissue", "cell line"),
        condition = c("", "treated with estradiol", "", "male adult (32 years)",
            "treated with IFN"),
        output_type = "IDR thresholded peaks")
    pick <- function(cell, condition = NULL) TADGenePeak:::pick_ctcf(
        TADGenePeak:::match_cell(files, cell), condition)
    expect_equal(pick("MCF7", "treated with estradiol")$id, "b")
    expect_equal(pick("MCF7", "treated with X")$id, "a")
    expect_match(pick("MCF7", "treated with X")$match, "reference")
    expect_equal(pick("IMR90 fetal lung fibroblasts")$id, "c")
    expect_equal(pick("liver")$id, "d")
    expect_null(pick("K562"))
    expect_null(pick("HeLa"))
})

test_that("boundaries are compared with moved boundaries", {
    tads <- data.frame(chr = "chr1", tad_start = 1e6 * (1:20) + 1,
        tad_end = 1e6 * (2:21))
    ctcf <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1e6 * (1:21), width = 200))
    b <- TADGenePeak:::test_boundaries(tads, ctcf)
    expect_equal(c(b$boundaries, b$with_ctcf, b$with_ctcf_moved), c(21, 1, 0))
})

test_that("the user can refuse the CTCF tracks", {
    expect_true(TADGenePeak:::ask("?", ""))
    expect_true(TADGenePeak:::ask("?", "yes"))
    expect_false(TADGenePeak:::ask("?", "No"))
    expect_true(TADGenePeak:::ask("?")) # nobody to ask
    gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 2))
    expect_null(TADGenePeak:::get_ctcf("hg38", "MCF-7", gr, gr, FALSE))
})

test_that("own peaks and DEGs are in the links only on request", {
    text <- function(...) {
        res <- run("dar.csv", deg = ex("deg.csv"), genome = "hg38", ...)
        f <- suppressMessages(writeResults(res, tempfile()))
        URLdecode(paste(readLines(grep("html", f, value = TRUE)), collapse = "\n"))
    }
    expect_false(grepl("My peaks|name=\"DEG", text()))
    shown <- text(showMine = TRUE)
    expect_match(shown, "track name=\"My peaks\"", fixed = TRUE)
    expect_match(shown, " 210,0,0", fixed = TRUE)
    region <- data.frame(chr = "chr1", start = 1, end = 1e6)
    own <- list(peaks = data.frame(chr = "chr1", start = 1:200 * 1000,
        end = 1:200 * 1000, score = 1:200))
    lines <- strsplit(TADGenePeak:::own_tracks(own, region), "\n")[[1]]
    expect_match(lines[1], "80 of 200 shown")
    expect_equal(lines[2], "chr1 120999 121000")
})

test_that("the user can name their own tracks", {
    res <- run("dar.csv", deg = ex("deg.csv"), genome = "hg38",
        showMine = TRUE, trackNames = c(peaks = "p53 \"ChIP\"\n", tads = "Hi-C"))
    f <- suppressMessages(writeResults(res, tempfile()))
    html <- URLdecode(paste(readLines(grep("html", f, value = TRUE)),
        collapse = "\n"))
    expect_match(html, "track name=\"p53 ChIP\" description=\"p53 ChIP\"",
        fixed = TRUE)
    expect_match(html, "type=interact name=\"Hi-C\"", fixed = TRUE)
    expect_match(html, "track name=\"DEG\"", fixed = TRUE)
    expect_error(run("dar.csv", trackNames = c(peak = "x")), "trackNames")
})

# A bigWig file with one block per call, uncompressed: chr1 (size `len`).
write_bigwig <- function(start, end, value, len = 248956422) {
    f <- tempfile(fileext = ".bw")
    con <- file(f, "wb")
    on.exit(close(con))
    i <- function(...) writeBin(as.integer(c(...)), con, 4L, endian = "little")
    s <- function(...) writeBin(as.integer(c(...)), con, 2L, endian = "little")
    b <- function(...) writeBin(as.raw(c(...)), con)
    size <- 24L + 12L * length(start)
    data <- 64L + 32L + 4L + 12L # header, chromosome tree, node, one item
    index <- data + 4L + size
    b(0x26, 0xfc, 0x8f, 0x88)
    s(4, 0)
    i(64, 0, data, 0, index, 0)
    s(0, 0)
    i(0, 0, 0, 0, 0, 0, 0)
    b(0x91, 0x8c, 0xca, 0x78)
    i(1, 4, 8, 1, 0, 0, 0)
    b(1, 0)
    s(1)
    writeBin(charToRaw("chr1"), con)
    i(0, len, 1)
    i(0, start[1], max(end), 0, 0)
    b(1, 0)
    s(length(start))
    for (k in seq_along(start)) {
        i(start[k], end[k])
        writeBin(value[k], con, 4L, endian = "little")
    }
    b(0xe0, 0xac, 0x68, 0x24)
    i(1, 1, 0, 0, start[1], 0, max(end), 0, 0, 1, 0)
    b(1, 0)
    s(1)
    i(0, start[1], 0, max(end), data + 4L, 0, size, 0)
    f
}

test_that("bigWig files are read, checked and shown on request", {
    f <- write_bigwig(c(0, 1000, 5000), c(500, 1200, 6000), c(1, 7.5, 3))
    bw <- TADGenePeak:::open_bigwig(f)
    expect_equal(TADGenePeak:::bigwig_max(bw, "chr1", 1, 6000, 6),
        c(1, 7.5, NA, NA, NA, 3))
    expect_true(all(is.na(TADGenePeak:::bigwig_max(bw, "chr2", 1, 6000, 6))))
    close(bw$con)
    region <- data.frame(chr = c("chr1", "chr2"), start = 1, end = 6000)
    tracks <- TADGenePeak:::signal_tracks(
        TADGenePeak:::check_signal(f, "hg38"), region, 6)
    expect_match(tracks[1], "\n7.5\n", fixed = TRUE)
    expect_equal(tracks[2], "")
    # A second curve reaches beyond the region, for zooming out.
    region <- data.frame(chr = "chr1", start = 1001, end = 1200)
    wide <- TADGenePeak:::wide_region(region)
    expect_true(wide$start < 200 && wide$end > 2000)
    tracks <- TADGenePeak:::signal_tracks(
        TADGenePeak:::check_signal(f, "hg38"), region, 6)
    expect_match(tracks, "- zoom out", fixed = TRUE)
    expect_error(TADGenePeak:::check_signal(f, "hg19"), "but on hg38")
    link <- function(...) {
        res <- run("dar.csv", genome = "hg38", ...)
        out <- suppressMessages(writeResults(res, tempfile()))
        URLdecode(paste(readLines(grep("html", out, value = TRUE)),
            collapse = "\n"))
    }
    signal <- c("My ChIP" = f, Web = "https://e.org/x.bw")
    shown <- link(signal = signal, showMine = TRUE)
    expect_match(shown, "type=wiggle_0 name=\"My ChIP\"", fixed = TRUE)
    hidden <- link(signal = signal, showMine = FALSE)
    expect_false(grepl("My ChIP", hidden))
    expect_match(hidden, "bigDataUrl=https://e.org/x.bw", fixed = TRUE)
})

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

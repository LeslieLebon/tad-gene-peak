ex <- function(f) system.file("extdata", f, package = "TADGenePeak")
run <- function(peaks, ...) {
    suppressMessages(linkTADGenePeak(ex("tads.bed"), ex("genes.gtf"),
        if (is.character(peaks)) ex(peaks) else peaks, nPerm = 50, ...))
}
tmp <- function(text, ext) {
    f <- tempfile(fileext = ext)
    writeLines(text, f)
    f
}

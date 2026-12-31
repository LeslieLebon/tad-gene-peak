#' TADGenePeak: link genes and peaks within the same TAD
#'
#' The main function is [linkTADGenePeak()]. Public data are listed with
#' [listPublicTADs()], [listPublicGenes()], [searchEncodePeaks()] and
#' [listTCGAPeaks()], and results are written with [writeResults()].
#'
#' @return No value, this is a package overview.
#' @keywords internal
#' @import GenomicRanges
#' @importFrom GenomeInfoDb seqlevels seqlevels<- seqnames
#' @importFrom IRanges IRanges findOverlaps overlapsAny
#' @importFrom S4Vectors DataFrame mcols mcols<- metadata metadata<- queryHits
#'   subjectHits countQueryHits countSubjectHits
#' @importFrom stats ave chisq.test fisher.test
#' @importFrom utils URLencode download.file read.delim read.table unzip
#'   write.table
"_PACKAGE"

supported_genomes <- c("hg38", "hg19", "mm10", "mm9")

check_genome <- function(genome, choices = supported_genomes) {
    if (length(genome) != 1L || !genome %in% choices) {
        stop("`genome` must be one of: ", paste(choices, collapse = ", "),
            call. = FALSE)
    }
    genome
}

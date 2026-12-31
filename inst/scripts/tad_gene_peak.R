#!/usr/bin/env Rscript
# Command line interface of TADGenePeak.
#
#   Rscript tad_gene_peak.R --list tads --genome hg38 --cell MCF7
#   Rscript tad_gene_peak.R --genome hg38 --tads ucsc:tadsEncode_ENCSR660LPJ \
#     --genes gencode:v50 --peaks ENCFF278FNP --deg deg.csv --out results
suppressPackageStartupMessages({
    library(TADGenePeak)
    library(optparse)
})
flag <- function(name, help) {
    make_option(name, action = "store_true", default = FALSE, help = help)
}
args <- parse_args(OptionParser(
    usage = "Rscript %prog --tads X --genes X --peaks X [options]",
    description = "Each input is a file or the id of a public dataset.",
    option_list = list(
        make_option("--tads", help = "TADs: BED, table or dataset id"),
        make_option("--genes", help = "Genes: GTF/GFF, BED6, table or dataset id"),
        make_option("--peaks", help = "Peaks or DARs: BED, table or dataset id"),
        make_option("--genome", help = "hg38, hg19, mm10 or mm9"),
        make_option("--out", default = "tad_gene_peak",
            help = "Prefix of the output files [%default]"),
        make_option("--deg", help = "Differential genes: up/down, or log2FC and padj"),
        make_option("--padj", type = "double", default = 0.05,
            help = "Adjusted p-value threshold for --deg [%default]"),
        make_option("--lfc", type = "double", default = 0,
            help = "Absolute log2FC threshold for --deg [%default]"),
        make_option("--max-distance", type = "double", default = Inf,
            help = "Maximum peak-TSS distance in bp [no limit]"),
        make_option("--gene-type", help = "Gene types to keep, comma-separated"),
        flag("--merge-tads", "Merge TADs that overlap by at least 10 bp"),
        flag("--peak-overlap", "Assign a peak to every TAD it overlaps"),
        make_option("--peaks-name", help = "Name of your peak track in UCSC"),
        make_option("--deg-name", help = "Name of your DEG track in UCSC"),
        make_option("--tads-name", help = "Name of your TAD track in UCSC"),
        make_option("--signal", help = paste("Your bigWig files, for example",
            "\"WT=wt.bw,KO=https://site.org/ko.bw\"")),
        make_option("--permutations", type = "integer", default = 1000,
            help = "Number of permutations for the DEG test [%default]"),
        make_option("--seed", type = "integer", default = 1,
            help = "Random seed of the permutations [%default]"),
        make_option("--list", help = "List public data: tads, genes, peaks or tcga"),
        make_option("--cell", help = "Cell type or tissue, for --list and to find CTCF peaks"),
        make_option("--ctcf", default = "ask", help = paste("Show the ENCODE",
            "CTCF of the same cells: yes, no or ask [%default]")),
        make_option("--show-mine", default = "ask", help = paste("Show your own",
            "peaks and DEGs in UCSC (sends them): yes, no or ask [%default]")),
        make_option("--target", help = "With --list peaks: protein or histone mark"),
        make_option("--assay", help = "With --list peaks: for example ATAC-seq")
    )
))
if (!is.null(args$list)) {
    found <- switch(args$list,
        tads = listPublicTADs(args$genome, args$cell),
        genes = listPublicGenes(args$genome),
        peaks = searchEncodePeaks(args$genome, args$cell, args$target,
            args$assay),
        tcga = listTCGAPeaks(),
        stop("--list takes tads, genes, peaks or tcga", call. = FALSE)
    )
    found <- found[setdiff(names(found), c("parent", "url"))]
    write.table(found, sep = "\t", quote = FALSE, row.names = FALSE)
    quit(status = 0)
}
for (name in c("tads", "genes", "peaks")) {
    if (is.null(args[[name]])) stop("Missing option: --", name, call. = FALSE)
}
choice <- function(name) switch(args[[name]], yes = TRUE, no = FALSE,
    ask = NULL, stop("--", name, " takes yes, no or ask", call. = FALSE))
options(TADGenePeak.terminal = isatty(stdin()))
signal <- if (!is.null(args$signal)) {
    files <- strsplit(args$signal, ",")[[1]]
    named <- grepl("^[^=/]+=", files)
    stats::setNames(ifelse(named, sub("^[^=/]+=", "", files), files),
        ifelse(named, sub("=.*", "", files), ""))
}
set.seed(args$seed)
res <- linkTADGenePeak(args$tads, args$genes, args$peaks,
    genome = args$genome, deg = args$deg, maxPadj = args$padj,
    minLFC = args$lfc, maxDistance = args[["max-distance"]],
    geneType = if (!is.null(args[["gene-type"]])) {
        strsplit(args[["gene-type"]], ",")[[1]]
    },
    merge = args[["merge-tads"]], peakOverlap = args[["peak-overlap"]],
    nPerm = args$permutations, cell = args$cell, ctcf = choice("ctcf"),
    showMine = choice("show-mine"), trackNames = unlist(list(
        peaks = args[["peaks-name"]], deg = args[["deg-name"]],
        tads = args[["tads-name"]])), signal = signal)
writeResults(res, args$out)

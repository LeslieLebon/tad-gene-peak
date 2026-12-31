ENCODE_URL <- "https://www.encodeproject.org"
GENCODE_URL <- "https://ftp.ebi.ac.uk/pub/databases/gencode/"
TCGA_ZIP <- paste0("https://api.gdc.cancer.gov/data/",
    "71ccfc55-b428-4a04-bb5a-227f7f3bf91c")
UCSC_API <- "https://api.genome.ucsc.edu/getData/track"

is_public_id <- function(x) {
    grepl("^(ucsc|rao2014|tadmap|gencode|tcga):|^ENCFF[0-9]{3}[A-Z]{3}$", x)
}

# Downloads once, then uses the local copy. The file is moved into the cache only
# when complete, so an interrupted download is never reused.
cached <- function(url) {
    dir <- tools::R_user_dir("TADGenePeak", "cache")
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(dir, gsub("[^A-Za-z0-9._-]+", "_",
        sub("^https://", "", url)))
    if (!file.exists(path)) {
        old <- options(timeout = max(1200, getOption("timeout")))
        on.exit(options(old))
        partial <- tempfile(tmpdir = dir)
        on.exit(unlink(partial), add = TRUE)
        for (attempt in 1:3) { # large files are sometimes cut off
            error <- tryCatch({
                download.file(url, partial, quiet = TRUE, mode = "wb")
                NULL
            }, error = conditionMessage, warning = conditionMessage)
            if (is.null(error)) break
        }
        if (!is.null(error)) {
            stop("Download failed: ", url, " (", error, ")", call. = FALSE)
        }
        file.rename(partial, path)
    }
    path
}

encode_assembly <- c(hg38 = "GRCh38", hg19 = "hg19", mm10 = "mm10")

#' List public TADs
#'
#' The catalogue ships with the package, so this works offline. It covers:
#' * TAD tracks hosted by UCSC (ids starting with `ucsc:`): the 3D Genome Browser
#'   2.0 collection, ENCODE contact domains and Dixon et al. 2012;
#' * ENCODE TADs in BED format (`ENCFF...`);
#' * Rao et al. 2014 contact domains, from GEO GSE63525 (`rao2014:`);
#' * the consensus TAD Map of Singh and Berger (`tadmap:`).
#'
#' The `ucsc:tadsEncode` and Rao et al. sets hold contact domains, which are smaller than
#' classical TADs, can be nested and leave large parts of the genome out. TADs are best taken from the cell type under
#' study, or from a close one.
#'
#' @param genome Genome assembly: `"hg38"`, `"hg19"`, `"mm10"` or `"mm9"`.
#' @param cell Optional text to look for in the cell type or tissue. Case,
#'   spaces and hyphens are ignored, so `"MCF7"` finds `MCF-7`.
#' @return A `data.frame` with one row per dataset. Pass its `id` to
#'   [linkTADGenePeak()] or [getPublicData()].
#' @export
#' @examples
#' listPublicTADs("hg38", cell = "MCF7")
listPublicTADs <- function(genome, cell = NULL) {
    check_genome(genome)
    path <- system.file("extdata", "tad_catalog.tsv", package = "TADGenePeak",
        mustWork = TRUE)
    tads <- read.delim(path, quote = "", stringsAsFactors = FALSE)
    tads <- tads[tads$genome == genome, ]
    if (!is.null(cell)) {
        simplify <- function(x) gsub("[^a-z0-9]", "", tolower(x))
        text <- simplify(paste(tads$cell, tads$tissue))
        tads <- tads[grepl(simplify(cell), text, fixed = TRUE), ]
    }
    rownames(tads) <- NULL
    tads
}

gencode_files <- data.frame(
    id = c("gencode:v50", "gencode:v19", "gencode:vM25", "gencode:vM1"),
    genome = c("hg38", "hg19", "mm10", "mm9"),
    path = c(
        "Gencode_human/release_50/gencode.v50.annotation.gtf.gz",
        "Gencode_human/release_19/gencode.v19.annotation.gtf.gz",
        "Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz",
        "Gencode_mouse/release_M1/gencode.vM1.annotation.gtf.gz"
    ),
    stringsAsFactors = FALSE
)

#' List public gene annotations
#'
#' GENCODE is the gene annotation used by ENCODE.
#'
#' @inheritParams listPublicTADs
#' @return A `data.frame` with the dataset `id`, `genome` and `url`.
#' @export
#' @examples
#' listPublicGenes("mm10")
listPublicGenes <- function(genome) {
    check_genome(genome)
    out <- gencode_files[gencode_files$genome == genome, ]
    data.frame(id = out$id, genome = out$genome,
        url = paste0(GENCODE_URL, out$path), stringsAsFactors = FALSE)
}

encode_table <- function(query) {
    # Each query item is one "key=value" pair, already encoded.
    url <- paste0(ENCODE_URL, "/report.tsv?", paste(query, collapse = "&"))
    tmp <- tempfile(fileext = ".tsv")
    on.exit(unlink(tmp))
    download.file(url, tmp, quiet = TRUE, mode = "wb")
    read.delim(tmp, skip = 1L, quote = "", stringsAsFactors = FALSE,
        check.names = FALSE, colClasses = "character", encoding = "UTF-8")
}

query_item <- function(key, value) {
    paste0(key, "=", vapply(value, URLencode, "", reserved = TRUE))
}

#' Search ENCODE for processed peaks
#'
#' Queries the ENCODE portal for called peaks (BED files marked as the preferred
#' file of their experiment). Needs an internet connection.
#'
#' @param genome Genome assembly: `"hg38"`, `"hg19"` or `"mm10"`.
#' @param cell Cell type or tissue, such as `"MCF-7"` or `"liver"`.
#' @param target Protein or histone mark, such as `"CTCF"` or `"H3K27ac"`. Leave
#'   empty for ATAC-seq.
#' @param assay One of `"TF ChIP-seq"`, `"Histone ChIP-seq"`, `"ATAC-seq"` or
#'   `"DNase-seq"`. By default, all of them.
#' @return A `data.frame` with one row per file. Pass its `id` to
#'   [linkTADGenePeak()] or [getPublicData()].
#' @export
#' @examplesIf interactive()
#' searchEncodePeaks("hg38", "MCF-7", target = "CTCF")
#' searchEncodePeaks("mm10", "liver", assay = "ATAC-seq")
searchEncodePeaks <- function(genome, cell, target = NULL, assay = NULL) {
    check_genome(genome, names(encode_assembly))
    assays <- c("TF ChIP-seq", "Histone ChIP-seq", "ATAC-seq", "DNase-seq")
    assay <- if (is.null(assay)) assays else match.arg(assay, assays, TRUE)
    fields <- c("accession", "assay_title", "biosample_ontology.term_name",
        "target.label", "output_type", "dataset")
    base <- c("type=File", "status=released", "file_format=bed",
        "output_category=annotation", "preferred_default=true",
        query_item("assembly", encode_assembly[[genome]]),
        query_item("assay_title", assay),
        if (!is.null(target)) query_item("target.label", target),
        paste0("field=", fields))
    out <- encode_table(c(base, query_item("biosample_ontology.term_name",
        cell)))
    if (!nrow(out)) { # not an exact ENCODE name: use the portal's text search
        out <- encode_table(c(base, query_item("searchTerm", cell)))
    }
    names(out) <- c("id", "assay", "cell", "target", "output_type",
        "experiment")[seq_along(out)]
    out$experiment <- basename(out$experiment)
    out <- out[grepl("peaks$", out$output_type), ]
    rownames(out) <- NULL
    out
}

tcga_cancers <- c("ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "ESCA", "GBM",
    "HNSC", "KIRC", "KIRP", "LGG", "LIHC", "LUAD", "LUSC", "MESO", "PCPG",
    "PRAD", "SKCM", "STAD", "TGCT", "THCA", "UCEC")

#' List TCGA ATAC-seq peak sets
#'
#' Open-access peak calls of 23 cancer types from Corces, Granja et al., Science
#' 2018, on hg38. The first use downloads one 49 MB archive for all types.
#'
#' @return A `data.frame` with the dataset `id`, `genome` and TCGA `cancer` code.
#' @export
#' @examples
#' listTCGAPeaks()
listTCGAPeaks <- function() {
    data.frame(id = paste0("tcga:", tcga_cancers), genome = "hg38",
        cancer = tcga_cancers, stringsAsFactors = FALSE)
}

#' Download a public dataset
#'
#' Files are downloaded once and kept in a local cache. The genome of the dataset
#' is checked against `genome`.
#'
#' @param id Dataset id given by [listPublicTADs()], [listPublicGenes()],
#'   [searchEncodePeaks()] or [listTCGAPeaks()].
#' @param genome Genome assembly.
#' @param geneType Gene types to keep, for gene annotations only.
#' @return A `GRanges` object. Its metadata holds the genome, the dataset id and
#'   the UCSC track to display, if there is one.
#' @export
#' @examplesIf interactive()
#' getPublicData("ucsc:tadsEncode_ENCSR660LPJ", "hg38")
getPublicData <- function(id, genome, geneType = NULL) {
    check_genome(genome)
    if (!is_public_id(id)) stop("Unknown dataset id: ", id, call. = FALSE)
    source <- if (grepl("^ENCFF", id)) "encode" else sub(":.*", "", id)
    check_listed <- function(ids) {
        if (!id %in% ids) {
            stop(id, " is not available for ", genome, ".", call. = FALSE)
        }
    }
    if (source %in% c("ucsc", "rao2014", "tadmap")) {
        tads <- listPublicTADs(genome)
        check_listed(tads$id)
        entry <- tads[tads$id == id, ]
    } else if (source == "gencode") {
        check_listed(listPublicGenes(genome)$id)
    } else if (source == "tcga") {
        check_listed(if (genome == "hg38") listTCGAPeaks()$id)
    }
    gr <- switch(source,
        ucsc = get_ucsc_track(sub("^ucsc:", "", id), genome),
        rao2014 = , tadmap = readRegions(cached(entry$url)),
        gencode = get_gencode(listPublicGenes(genome)$url, geneType),
        tcga = get_tcga(sub("^tcga:", "", id)),
        encode = get_encode(id, genome)
    )
    metadata(gr)$genome <- genome
    metadata(gr)$id <- id
    if (source %in% c("ucsc", "rao2014")) metadata(gr)$cell <- entry$cell
    metadata(gr)$ucsc <- switch(source,
        ucsc = list(tracks = c(entry$parent, sub("^ucsc:", "", id))),
        gencode = list(tracks = "knownGene"),
        tadmap = list(custom = entry$url),
        encode = metadata(gr)$ucsc,
        NULL
    )
    gr
}

get_ucsc_track <- function(track, genome) {
    url <- paste0(UCSC_API, "?genome=", genome, ";track=", track)
    items <- jsonlite::fromJSON(cached(url))[[track]]
    if (!is.data.frame(items) || !nrow(items)) {
        stop("UCSC returned no data for track ", track, call. = FALSE)
    }
    GRanges(items$chrom, IRanges(items$chromStart + 1L, items$chromEnd))
}

# GENCODE files have millions of lines (about one minute to read): keep the gene
# lines next to the cached file for the next runs.
get_gencode <- function(url, geneType) {
    path <- cached(url)
    genes <- paste0(path, ".genes.rds")
    if (!file.exists(genes)) {
        message("Reading the GENCODE annotation (once, about a minute).")
        saveRDS(read_gtf_genes(path), genes)
    }
    format_genes(readRDS(genes), geneType, url)
}

get_tcga <- function(cancer) {
    dir <- tempfile("tcga")
    on.exit(unlink(dir, recursive = TRUE))
    file <- unzip(cached(TCGA_ZIP), paste0(cancer, "_peakCalls.txt"),
        exdir = dir)
    readRegions(file)
}

encode_info <- function(id) {
    tmp <- tempfile(fileext = ".json")
    on.exit(unlink(tmp))
    download.file(paste0(ENCODE_URL, "/files/", id, "/?format=json"), tmp,
        quiet = TRUE, mode = "wb")
    jsonlite::fromJSON(tmp)
}

encode_label <- function(info) {
    paste(info$biosample_ontology$term_name,
        if (is.null(info$target$label)) info$assay_title else info$target$label)
}

get_encode <- function(id, genome) {
    info <- encode_info(id)
    if (!identical(names(encode_assembly)[encode_assembly == info$assembly],
        genome)) {
        stop(id, " is on ", info$assembly, ", not ", genome, ".", call. = FALSE)
    }
    if (info$file_format != "bed" ||
        !grepl("(peaks|contact domains)$", info$output_type)) {
        stop(id, " is not a BED file of peaks or TADs.", call. = FALSE)
    }
    path <- cached(paste0(ENCODE_URL, info$href))
    if (grepl("narrowPeak", info$file_type)) {
        # ENCODE names narrowPeak files .bed.gz: use the name to keep the summit.
        link <- tempfile(fileext = ".narrowPeak.gz")
        file.copy(path, link)
        on.exit(unlink(link))
        path <- link
    }
    gr <- readRegions(path)
    metadata(gr)$ucsc <- encode_track(id, info, encode_label(info))
    metadata(gr)$cell <- info$biosample_ontology$term_name
    metadata(gr)$condition <- paste(info$simple_biosample_summary)
    gr
}

# UCSC reads bigBed and bigWig files directly from ENCODE: find the bigBed made
# from this BED and, for peaks, the signal they were called on.
encode_track <- function(id, info, label, color = "0,90,160", note = "") {
    line <- function(type, name, text, options, url) {
        paste0("track type=", type, " name=\"", label, " ", name,
            "\" description=\"ENCODE ", text, note, "\" ", options,
            " bigDataUrl=", url)
    }
    lines <- character()
    if (grepl("peaks$", info$output_type)) {
        signal <- encode_signal(info)
        if (!is.null(signal)) {
            lines <- line("bigWig", "signal", paste(signal$id, label,
                signal$type), paste0("visibility=full autoScale=on color=",
                color), signal$url)
        }
    }
    big <- encode_table(c("type=File", "status=released", "file_format=bigBed",
        query_item("assembly", info$assembly),
        query_item("derived_from", paste0("/files/", id, "/")),
        "field=accession", "field=cloud_metadata.url"))
    if (nrow(big)) {
        narrow <- grepl("narrowPeak", info$file_type)
        lines <- c(lines, line(if (narrow) "bigNarrowPeak" else "bigBed", id,
            paste(id, label, info$output_type), "visibility=pack",
            big[[2]][1]))
    }
    if (length(lines)) list(custom = lines)
}

# Signal file from the same analysis and, if possible, the same replicates.
encode_signal <- function(info) {
    analysis <- unlist(info$analyses)
    analysis <- grep("^/analyses/", analysis, value = TRUE)
    if (!length(analysis)) return(NULL)
    files <- encode_table(c("type=File", "status=released",
        "file_format=bigWig", query_item("assembly", info$assembly),
        query_item("dataset", info$dataset),
        query_item("analyses.@id", analysis[1]), "field=accession",
        "field=output_type", "field=biological_replicates",
        "field=cloud_metadata.url"))
    if (!nrow(files)) return(NULL)
    names(files) <- c("id", "type", "replicates", "url")
    replicates <- lapply(strsplit(files$replicates, "[^0-9]+"), function(x) {
        sort(as.integer(x[nzchar(x)]))
    })
    same <- vapply(replicates, identical, NA,
        sort(as.integer(info$biological_replicates)))
    files[order(!same, files$type != "fold change over control",
        -lengths(replicates))[1], ]
}

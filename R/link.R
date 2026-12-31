region_label <- function(gr) paste0(seqnames(gr), ":", start(gr), "-", end(gr))

# Uses the name column if it holds unique names, otherwise chr:start-end.
region_ids <- function(gr, candidates) {
    col <- pick_col(mcols(gr), candidates)
    if (is.na(col)) return(region_label(gr))
    id <- mcols(gr)[[col]]
    if (is.numeric(id) || anyNA(id) || anyDuplicated(id)) {
        region_label(gr)
    } else {
        as.character(id)
    }
}

# Renames the chromosomes of `gr` ("1" or "chr1") to match those of the TADs.
match_chr_style <- function(gr, tads) {
    lev <- seqlevels(gr)
    if (any(grepl("^chr", seqlevels(tads)))) {
        new <- ifelse(grepl("^chr", lev), lev,
            paste0("chr", sub("^MT$", "M", lev)))
    } else {
        new <- sub("^M$", "MT", sub("^chr", "", lev))
    }
    if (anyDuplicated(new)) {
        stop("Chromosome names are mixed ('1' and 'chr1') in one file.",
            call. = FALSE)
    }
    seqlevels(gr) <- new
    gr
}

peak_position <- function(peaks) {
    pos <- (start(peaks) + end(peaks)) %/% 2L
    if (is.numeric(peaks$summit)) {
        ok <- !is.na(peaks$summit) & peaks$summit >= 0
        pos[ok] <- as.integer(start(peaks) + peaks$summit)[ok]
    }
    pos
}

# Status of each gene ("up", "down" or "none"), matched by gene_id or
# gene_name, whichever matches best. Ensembl versions (.12) are ignored.
gene_status <- function(genes, deg) {
    no_version <- function(x) sub("^(ENS[A-Z]*[0-9]+)\\.[0-9]+", "\\1", x)
    target <- no_version(deg$gene)
    id <- match(no_version(genes$gene_id), target)
    name <- match(genes$gene_name, target)
    hit <- if (sum(!is.na(id)) >= sum(!is.na(name))) id else name
    message(nrow(deg), " differential genes, ",
        length(unique(hit[!is.na(hit)])), " found among the genes.")
    ifelse(is.na(hit), "none", deg$status[hit])
}

#' Merge overlapping TADs
#'
#' @param tads A `GRanges` object.
#' @param minOverlap Minimum overlap, in bp, for two TADs to be merged.
#' @return A `GRanges` object of merged TADs.
#' @export
#' @examples
#' tads <- GRanges("chr1", IRanges::IRanges(c(1, 51), c(100, 200)))
#' mergeTADs(tads)
mergeTADs <- function(tads, minOverlap = 10L) {
    cut <- pmin(as.integer(minOverlap) - 1L, width(tads) - 1L)
    shrunk <- GRanges(seqnames(tads), IRanges(start(tads), end(tads) - cut))
    merged <- reduce(shrunk, min.gapwidth = 0L)
    hits <- findOverlaps(shrunk, merged, type = "within")
    end(merged) <- as.integer(tapply(end(tads)[queryHits(hits)],
        subjectHits(hits), max))
    metadata(merged) <- metadata(tads)
    merged
}

# Loads an input given as a GRanges, a file path or a public dataset id.
load_input <- function(x, genome, reader) {
    if (!is.character(x)) return(x)
    if (length(x) != 1L) stop("One file or dataset id is expected.",
        call. = FALSE)
    if (file.exists(x)) return(reader(x))
    if (is_public_id(x)) {
        if (is.null(genome)) stop("`genome` is needed to use public data (",
            x, ").", call. = FALSE)
        return(getPublicData(x, genome))
    }
    stop("File not found, and not a public dataset id: ", x, call. = FALSE)
}

# Public data carry their genome: refuse to mix assemblies.
check_same_genome <- function(inputs, genome) {
    known <- unlist(lapply(inputs, function(x) metadata(x)$genome))
    all <- unique(c(genome, known))
    if (length(all) > 1L) {
        stop("The inputs use different genomes: ", paste(all, collapse = ", "),
            call. = FALSE)
    }
    all
}

# All TAD-gene-peak trios, as indices.
pair_by_tad <- function(gene_hits, peak_hits) {
    merge(
        data.frame(tad = subjectHits(gene_hits), gene = queryHits(gene_hits)),
        data.frame(tad = subjectHits(peak_hits), peak = queryHits(peak_hits)),
        by = "tad"
    )
}

summarise_tads <- function(tads, tad_id, genes, gene_hits, peak_hits, status) {
    out <- data.frame(
        tad_id = tad_id, chr = as.character(seqnames(tads)),
        tad_start = start(tads), tad_end = end(tads),
        n_genes = countSubjectHits(gene_hits),
        n_peaks = countSubjectHits(peak_hits), stringsAsFactors = FALSE
    )
    out$peaks_per_kb <- out$n_peaks / (width(tads) / 1000)
    # Unique names of the genes of each TAD, for a subset of genes.
    gene_list <- function(keep) {
        hit <- keep[queryHits(gene_hits)]
        tad <- factor(subjectHits(gene_hits)[hit], levels = seq_along(tads))
        by_tad <- split(genes$gene_name[queryHits(gene_hits)[hit]], tad)
        vapply(by_tad, function(x) paste(unique(x), collapse = ","), "",
            USE.NAMES = FALSE)
    }
    out$genes <- gene_list(rep(TRUE, length(genes)))
    if (!is.null(status)) {
        out$up_genes <- gene_list(status == "up")
        out$down_genes <- gene_list(status == "down")
        up <- out$up_genes != ""
        down <- out$down_genes != ""
        out$deg_status <- ifelse(up & down, "mixed", ifelse(up, "up",
            ifelse(down, "down", ifelse(out$n_genes > 0, "none", "no_gene"))))
    }
    out
}

#' Link genes and peaks that share a TAD
#'
#' A gene belongs to the TAD that holds its transcription start site (TSS). A
#' peak belongs to the TAD that holds its summit (narrowPeak) or its centre.
#' With nested or overlapping TADs, a pair is reported once per TAD.
#'
#' Within each TAD, the genes linked to a peak are ranked: differentially
#' expressed genes first if `deg` is given, then by distance to the TSS. Links
#' are candidates; sharing a TAD does not prove regulation.
#'
#' @param tads,genes,peaks Each can be a file path, a `GRanges` object, or the
#'   id of a public dataset (see [listPublicTADs()], [listPublicGenes()],
#'   [searchEncodePeaks()] and [listTCGAPeaks()]). A `GRanges` of genes needs
#'   columns `gene_id` and `gene_name`.
#' @param genome Genome assembly: `"hg38"`, `"hg19"`, `"mm10"` or `"mm9"`. Needed
#'   for public data and for UCSC links.
#' @param deg Differentially expressed genes: a file path (see [readDEG()]) or a
#'   `data.frame` with columns `gene` and `status` (`up` or `down`).
#' @param maxPadj,minLFC Thresholds passed to [readDEG()].
#' @param maxDistance Maximum distance, in bp, between a peak and a TSS.
#' @param geneType Gene types to keep, such as `"protein_coding"`. Used when
#'   `genes` is a file or a public dataset.
#' @param merge Merge TADs that overlap by at least 10 bp first?
#' @param peakOverlap Assign a peak to every TAD it overlaps, instead of the TAD
#'   that holds its summit or centre?
#' @param nPerm Number of permutations for the test of [testTADs()].
#' @param cell Cell type, to find its CTCF peaks. By default, the cells of the
#'   public TADs or, failing that, of the public peaks.
#' @param ctcf Show the ENCODE CTCF signal and peaks of the same cells in the
#'   UCSC links, and compare them with the TAD boundaries? The same treatment is
#'   used if ENCODE has it, otherwise untreated cells. `TRUE`, `FALSE`, or `NULL`
#'   to be asked (in a script, where nobody can answer, `NULL` means yes).
#' @param showMine Show your own peaks and the differential genes (up in red, down
#'   in blue) in the UCSC links? Opening a link then sends those of the region to
#'   UCSC. `TRUE`, `FALSE`, or `NULL` to be asked (in a script, `NULL` means no).
#' @param trackNames Names of your own tracks in UCSC, for example
#'   `c(peaks = "p53 ChIP", deg = "KO vs WT", tads = "My Hi-C")`. Public tracks
#'   keep their names.
#' @param signal Your bigWig files, for example
#'   `c("p53 ChIP" = "p53.bw", "Input" = "input.bw")`. A local file is not sent:
#'   with `showMine`, only its signal in the region, and a coarser one around it,
#'   is written in the link. A web address (`https://...`) is given to UCSC, which
#'   reads the file at full resolution. See the vignette.
#' @return A list with `links` (one row per TAD-gene-peak trio), `tads` (one row
#'   per TAD), `stats` (if `deg` is given, see [testTADs()]), `genome` and
#'   `ucscTracks` (the public tracks to display in UCSC). With CTCF peaks, `tads`
#'   tells if there is one within 20 kb of each boundary, `boundaries` compares
#'   this with moved boundaries, and `ctcf` names the CTCF dataset.
#' @export
#' @examples
#' ex <- function(f) system.file("extdata", f, package = "TADGenePeak")
#' res <- linkTADGenePeak(ex("tads.bed"), ex("genes.gtf"), ex("dar.csv"),
#'     deg = ex("deg.csv"), nPerm = 100)
#' res$links
linkTADGenePeak <- function(tads, genes, peaks, genome = NULL, deg = NULL,
                            maxPadj = 0.05, minLFC = 0, maxDistance = Inf,
                            geneType = NULL, merge = FALSE,
                            peakOverlap = FALSE, nPerm = 1000L, cell = NULL,
                            ctcf = NULL, showMine = NULL,
                            trackNames = NULL, signal = NULL) {
    if (!is.null(genome)) check_genome(genome)
    trackNames <- track_names(trackNames)
    signal <- check_signal(signal, genome)
    tads <- load_input(tads, genome, readRegions)
    if (is.character(genes) && !file.exists(genes) && is_public_id(genes)) {
        genes <- getPublicData(genes, check_genome(genome), geneType = geneType)
    }
    genes <- load_input(genes, genome, function(p) readGenes(p, geneType))
    peaks <- load_input(peaks, genome, readRegions)
    genome <- check_same_genome(list(tads, genes, peaks), genome)
    tracks <- lapply(list(genes, tads, peaks), function(x) metadata(x)$ucsc)
    if (is.character(deg)) deg <- readDEG(deg, maxPadj, minLFC)
    if (merge) tads <- mergeTADs(tads)
    genes <- match_chr_style(genes, tads)
    peaks <- match_chr_style(peaks, tads)
    tad_id <- region_ids(tads, c("tad_id", "tad", "name", "id"))
    if (any(strand(genes) == "*")) {
        warning("Some genes have no strand: their start is used as the TSS.",
            call. = FALSE)
    }
    tss <- start(resize(genes, 1, fix = "start"))
    pos <- peak_position(peaks)
    in_tad <- function(gr, at) {
        suppressWarnings(findOverlaps(
            GRanges(seqnames(gr), IRanges(at, width = 1)), tads))
    }
    gene_hits <- in_tad(genes, tss)
    peak_hits <- if (peakOverlap) {
        suppressWarnings(findOverlaps(peaks, tads, ignore.strand = TRUE))
    } else {
        in_tad(peaks, pos)
    }
    status <- if (!is.null(deg)) gene_status(genes, deg)
    pairs <- pair_by_tad(gene_hits, peak_hits)
    links <- build_links(pairs, tads, tad_id, genes, tss, peaks, pos, status)
    links <- links[abs(links$distance_to_tss) <= maxDistance, , drop = FALSE]
    rownames(links) <- NULL
    summary <- summarise_tads(tads, tad_id, genes, gene_hits, peak_hits, status)
    message(length(tads), " TADs, ", length(genes), " genes (",
        sum(countQueryHits(gene_hits) == 0), " outside TADs), ", length(peaks),
        " peaks (", sum(countQueryHits(peak_hits) == 0), " outside TADs), ",
        nrow(links), " links.")
    if (mean(countQueryHits(gene_hits) == 0) > 0.5) {
        message("Most genes are outside the TADs. Contact domains (ENCODE, Rao ",
            "et al.) cover only part of the genome: TADs from the 3D Genome ",
            "Browser or Dixon et al. cover more.")
    }
    if (!nrow(links)) {
        warning("No link found: check that all files use the same genome.",
            call. = FALSE)
    }
    res <- list(links = links, tads = summary)
    if (!is.null(deg)) {
        res$stats <- test_status(summary, gene_hits, status, nPerm)
    }
    res$genome <- genome
    if (!isFALSE(ctcf) && !is.null(genome)) {
        found <- get_ctcf(genome, cell, tads, peaks, ctcf)
        if (!is.null(found)) {
            sites <- match_chr_style(found$peaks, tads)
            for (side in c("start", "end")) {
                res$tads[[paste0("ctcf_at_", side)]] <- near_ctcf(summary$chr,
                    summary[[paste0("tad_", side)]], sites, 20000L)
            }
            res$boundaries <- test_boundaries(summary, sites)
            res$ctcf <- found$about
            tracks <- c(tracks[1:2], list(found$track), tracks[3])
        }
    }
    res$own <- get_own(genome, genes, status, peaks, showMine,
        if (!is.null(signal)) signal[!signal$web, ])
    res$trackNames <- trackNames
    res$publicTADs <- !is.null(metadata(tads)$id)
    if (any(signal$web)) {
        color <- rep_len(signal_colors, nrow(signal))
        tracks <- c(tracks[1:2], list(list(custom = paste0(
            "track type=bigWig name=\"", signal$name, "\" description=\"",
            signal$name, "\" visibility=full autoScale=on color=", color,
            " bigDataUrl=", signal$path)[signal$web])), tracks[-(1:2)])
    }
    res$ucscTracks <- Filter(Negate(is.null), tracks)
    res
}

# Quotes and line breaks would end the name in the UCSC track line.
clean_name <- function(x) trimws(gsub("[\"'[:space:][:cntrl:]]+", " ", x))

# Default names of the user's tracks, replaced by those given.
track_names <- function(x) {
    names <- c(peaks = "My peaks", deg = "DEG", tads = "TADs")
    if (is.null(x)) return(names)
    if (is.null(names(x)) || !all(names(x) %in% names(names))) {
        stop("`trackNames` takes the names peaks, deg and tads.", call. = FALSE)
    }
    x <- clean_name(unlist(x))
    x <- x[!is.na(x) & nzchar(x)]
    names[names(x)] <- x
    if (anyDuplicated(names)) { # UCSC keeps one track per name
        stop("Give different names to your tracks.", call. = FALSE)
    }
    names
}

# The user's peaks and differential genes, if they agree to show them in UCSC.
get_own <- function(genome, genes, status, peaks, show = NULL, signal = NULL) {
    mine <- is.null(metadata(peaks)$id)
    files <- !is.null(signal) && nrow(signal) > 0
    if (is.null(genome) || (!mine && is.null(status) && !files)) return(NULL)
    if (is.null(show)) {
        show <- ask(paste0("Show ", paste(c(if (mine) "your peaks",
            if (files) "your signal",
            if (!is.null(status)) "the differential genes"), collapse = " and "),
            " in UCSC? Opening a link then sends those of the region to UCSC. ",
            "[y/N] "), default = FALSE)
    }
    if (!show) return(NULL)
    table <- function(gr) data.frame(chr = as.character(seqnames(gr)),
        start = start(gr), end = end(gr))
    own <- list()
    if (files) own$signal <- signal
    if (mine) {
        own$peaks <- table(peaks)
        score <- mcols(peaks)$score
        if (is.numeric(score) && !anyNA(score)) own$peaks$score <- score
    }
    if (!is.null(status)) {
        deg <- status != "none"
        own$genes <- cbind(table(genes[deg]), name = genes$gene_name[deg],
            strand = sub("*", ".", as.character(strand(genes[deg])),
                fixed = TRUE), status = status[deg])
    }
    own
}

# Table of links, ordered by TAD, peak and gene rank.
build_links <- function(pairs, tads, tad_id, genes, tss, peaks, pos, status) {
    # Signed distance: negative when the peak is upstream of the TSS.
    dist <- pos[pairs$peak] - tss[pairs$gene]
    minus <- as.character(strand(genes))[pairs$gene] == "-"
    dist[minus] <- -dist[minus]
    is_deg <- if (is.null(status)) {
        logical(nrow(pairs))
    } else {
        status[pairs$gene] != "none"
    }
    ord <- order(pairs$tad, pairs$peak, !is_deg, abs(dist))
    pairs <- pairs[ord, , drop = FALSE]
    dist <- dist[ord]
    key <- paste(pairs$tad, pairs$peak)
    links <- data.frame(
        tad_id = tad_id[pairs$tad],
        chr = as.character(seqnames(tads))[pairs$tad],
        tad_start = start(tads)[pairs$tad],
        tad_end = end(tads)[pairs$tad],
        gene_id = genes$gene_id[pairs$gene],
        gene_name = genes$gene_name[pairs$gene],
        gene_strand = as.character(strand(genes))[pairs$gene],
        tss = tss[pairs$gene],
        peak_id = region_ids(peaks, c("peak_id", "peak", "name", "id"))[
            pairs$peak],
        peak_start = start(peaks)[pairs$peak],
        peak_end = end(peaks)[pairs$peak],
        distance_to_tss = dist,
        nearest_gene = if (nrow(pairs)) {
            abs(dist) == ave(abs(dist), key, FUN = min)
        } else {
            logical(0)
        },
        gene_rank = if (nrow(pairs)) {
            as.integer(ave(dist, key, FUN = seq_along))
        } else {
            integer(0)
        },
        stringsAsFactors = FALSE
    )
    if (!is.null(status)) links$gene_status <- status[pairs$gene]
    # Original peak columns (log2FC, FDR, score...), with a prefix.
    extra <- as.data.frame(mcols(peaks), optional = TRUE)
    extra <- extra[setdiff(names(extra), c("name", "peak_id"))]
    if (ncol(extra)) {
        names(extra) <- paste0("peak_", names(extra))
        extra <- extra[!names(extra) %in% names(links)]
        links <- cbind(links, extra[pairs$peak, , drop = FALSE])
    }
    links
}

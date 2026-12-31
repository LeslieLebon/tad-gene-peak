#' Build UCSC Genome Browser links
#'
#' The link opens a region with the selected public tracks displayed. It holds
#' only the coordinates given here (region, highlight, arcs) and the names of
#' public tracks: no user file is sent to UCSC. Opening a link hides the other tracks of the current
#' UCSC session.
#'
#' @param regions A `data.frame` with columns `chr`, `start` and `end`
#'   (1-based).
#' @param genome Genome assembly.
#' @param highlight Optional `data.frame` like `regions`, with one region to
#'   highlight per row.
#' @param tracks List of public tracks, as returned in the `ucscTracks` element
#'   of [linkTADGenePeak()].
#' @param arcs Optional list with one `data.frame` per region (columns `chr`,
#'   `start`, `end` and `name`). Each row is drawn as an arc from `start` to
#'   `end`.
#' @param arcTitle Title of the arc track.
#' @param extra Optional character vector with one text per region: custom track
#'   lines to add. Their content is sent to UCSC when the link is opened.
#' @return A character vector of URLs.
#' @export
#' @examples
#' ucscLink(data.frame(chr = "chr17", start = 7600000, end = 7800000), "hg38")
ucscLink <- function(regions, genome, highlight = NULL, tracks = list(),
                     arcs = NULL, arcTitle = "TADs", extra = NULL) {
    check_genome(genome)
    enc <- function(x) vapply(x, URLencode, "", reserved = TRUE,
        USE.NAMES = FALSE)
    chrom <- ucsc_chrom
    span <- function(df) {
        num <- function(x) format(x, scientific = FALSE, trim = TRUE)
        paste0(chrom(df$chr), ":", num(df$start), "-", num(df$end))
    }
    url <- paste0("https://genome.ucsc.edu/cgi-bin/hgTracks?db=", genome,
        "&position=", enc(span(regions)))
    native <- unique(c("knownGene", unlist(lapply(tracks, `[[`, "tracks"))))
    # A selected subtrack needs "_sel=1"; "_hideKids=1" on its parent hides the
    # other ones.
    settings <- paste0(native, "=pack")
    sub <- unlist(lapply(tracks, function(x) x$tracks[-1]))
    if (length(sub)) {
        parent <- unlist(lapply(tracks, function(x) {
            if (length(x$tracks) > 1) x$tracks[1]
        }))
        settings <- c(settings, "tads=show",
            paste0(unique(parent), "_hideKids=1"), paste0(sub, "_sel=1"))
    }
    url <- paste0(url, "&", paste(settings, collapse = "&"))
    if (!is.null(highlight)) {
        url <- paste0(url, "&highlight=", enc(paste0(genome, ".",
            span(highlight), "#fff3b0")))
    }
    custom <- unlist(lapply(tracks, `[[`, "custom"))
    if (!length(custom) && is.null(arcs) && is.null(extra)) {
        # "tads" also opens other TAD tracks that are on by default.
        return(paste0(url, if (length(sub)) "&tads_hideKids=1",
            "&hideTracks=1"))
    }
    # "hideTracks=1" also hides the custom tracks loaded by the same link.
    # "browser" lines are applied before these tracks are added.
    top <- unique(c("knownGene", unlist(lapply(tracks, function(x) {
        x$tracks[1]
    }))))
    head <- c("browser hide all", paste("browser pack", top))
    text <- vapply(seq_len(nrow(regions)), function(i) {
        x <- arcs[[i]]
        if (!is.null(x)) {
            x$chr <- chrom(x$chr)
            x <- arc_track(x, arcTitle)
        }
        more <- extra[i]
        paste(c(head, x, more[nzchar(more)], custom), collapse = "\n")
    }, "")
    paste0(url, "&hgct_customText=", enc(text))
}

# UCSC "interact" track (the equivalent of BEDPE), written inside the link.
arc_track <- function(x, title) {
    if (!nrow(x)) return(character())
    num <- function(v) format(v, scientific = FALSE, trim = TRUE)
    first <- pmin(x$start, x$end)
    last <- pmax(x$start, x$end)
    c(paste0("track type=interact name=\"", title, "\" description=\"", title,
        "\" visibility=full interactUp=true maxHeightPixels=200:80:30"),
        paste(x$chr, num(first - 1), num(last), gsub("\\s+", "_", x$name),
            "0 1 . 200,60,0", x$chr, num(first - 1), num(first), ". .",
            x$chr, num(last - 1), num(last), ". ."))
}

# TADs to draw in each region: the TAD of the row and, for public TADs, up to
# `max` TADs of the region. A user's other TADs are never put in a link.
tad_arcs <- function(res, region, rows, max = 10L) {
    all <- res$tads
    own <- match(rows$tad_id, all$tad_id)
    found <- as.list(own)
    if (isTRUE(res$publicTADs)) {
        hits <- suppressWarnings(findOverlaps(
            GRanges(region$chr, IRanges(region$start, region$end)),
            GRanges(all$chr, IRanges(all$tad_start, all$tad_end))))
        near <- split(subjectHits(hits), factor(queryHits(hits),
            levels = seq_len(nrow(region))))
        found <- Map(function(o, n) utils::head(unique(c(o, n)), max), own,
            near)
    }
    lapply(found, function(i) data.frame(chr = all$chr[i],
        start = all$tad_start[i], end = all$tad_end[i], name = all$tad_id[i]))
}

# Custom tracks with the user's differential genes (red: up, blue: down) and
# peaks in each region. Web servers refuse links above about 8,000 characters, so
# the best peaks are kept when there are too many.
own_tracks <- function(own, region, names = track_names(NULL), maxGenes = 20L,
                       maxPeaks = 80L, bins = 300L) {
    if (is.null(own)) return(NULL)
    signal <- if (!is.null(own$signal)) {
        signal_tracks(own$signal, region, min(150L, bins %/% nrow(own$signal)))
    }
    view <- region
    region <- wide_region(region)
    # Those of the region first, then the closest ones.
    away <- function(x, i) {
        pmax(0, view$start[i] - x$end, x$start - view$end[i])
    }
    chrom <- ucsc_chrom
    num <- function(v) format(v, scientific = FALSE, trim = TRUE)
    hits <- function(x) {
        if (is.null(x)) return(vector("list", nrow(region)))
        h <- suppressWarnings(findOverlaps(
            GRanges(region$chr, IRanges(region$start, region$end)),
            GRanges(x$chr, IRanges(x$start, x$end))))
        split(subjectHits(h), factor(queryHits(h),
            levels = seq_len(nrow(region))))
    }
    count <- function(shown, all) {
        if (shown < all) paste0(" (", shown, " of ", all, " shown)") else ""
    }
    in_genes <- hits(own$genes)
    in_peaks <- hits(own$peaks)
    vapply(seq_len(nrow(region)), function(i) {
        text <- character()
        all <- in_genes[[i]]
        if (length(all)) {
            x <- own$genes[utils::head(
                all[order(away(own$genes[all, ], i))], maxGenes), ]
            text <- c(paste0("track name=\"", names[["deg"]],
                "\" description=\"", names[["deg"]],
                " (differential genes: up red, down blue)", count(nrow(x), length(all)),
                "\" visibility=pack itemRgb=On"),
                paste(chrom(x$chr), num(x$start - 1), num(x$end),
                    gsub("\\s+", "_", x$name), 0, x$strand, num(x$start - 1),
                    num(x$end), ifelse(x$status == "up", "210,0,0", "0,70,220")))
        }
        all <- in_peaks[[i]]
        if (length(all)) {
            far <- away(own$peaks[all, ], i)
            best <- all[if (is.null(own$peaks$score)) order(far) else
                order(far > 0, -own$peaks$score[all])]
            x <- own$peaks[sort(utils::head(best, maxPeaks)), ]
            text <- c(text, paste0("track name=\"", names[["peaks"]],
                "\" description=\"", names[["peaks"]], count(nrow(x), length(all)),
                "\" visibility=dense color=0,110,50"),
                paste(chrom(x$chr), num(x$start - 1), num(x$end)))
        }
        if (length(signal) && nzchar(signal[i])) text <- c(text, signal[i])
        paste(text, collapse = "\n")
    }, "")
}

ucsc_chrom <- function(x) {
    ifelse(grepl("^chr", x), x, paste0("chr", sub("^MT$", "M", x)))
}

#' Write the results
#'
#' Writes the tables as TSV files and, if the genome is known, a web page with a
#' UCSC link for each TAD and each link. The page and the tables stay on the
#' user's computer.
#'
#' @param res Result of [linkTADGenePeak()].
#' @param prefix Prefix of the output files.
#' @param maxRows Maximum number of rows of each table in the web page. The TSV
#'   files are always complete.
#' @return The paths of the files, invisibly.
#' @export
#' @examples
#' ex <- function(f) system.file("extdata", f, package = "TADGenePeak")
#' res <- linkTADGenePeak(ex("tads.bed"), ex("genes.gtf"), ex("dar.csv"),
#'     genome = "hg38")
#' writeResults(res, file.path(tempdir(), "demo"))
writeResults <- function(res, prefix, maxRows = 1000L) {
    files <- character()
    for (part in intersect(c("links", "tads", "stats", "boundaries"),
        names(res))) {
        file <- paste0(prefix, "_", part, ".tsv")
        write.table(res[[part]], file, sep = "\t", quote = FALSE,
            row.names = FALSE)
        files <- c(files, file)
    }
    if (is.null(res$genome)) {
        message("No web page: give `genome` to get UCSC links.")
    } else {
        file <- paste0(prefix, "_report.html")
        writeLines(report_html(res, maxRows), file, useBytes = TRUE)
        files <- c(files, file)
    }
    message("Written: ", paste(files, collapse = ", "))
    invisible(files)
}

html_escape <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub("\"", "&quot;", x, fixed = TRUE)
}

html_table <- function(df, url) {
    cells <- vapply(df, function(x) {
        if (is.numeric(x)) x <- format(x, big.mark = ",", trim = TRUE,
            scientific = FALSE, digits = 3)
        paste0("<td>", html_escape(x), "</td>")
    }, character(nrow(df)))
    cells <- matrix(cells, nrow = nrow(df))
    link <- paste0("<td><a target=\"_blank\" rel=\"noopener\" href=\"",
        html_escape(url), "\">UCSC</a></td>")
    rows <- paste0("<tr>", link, apply(cells, 1, paste, collapse = ""), "</tr>")
    c("<table><thead><tr><th>View</th>",
        paste0("<th>", html_escape(names(df)), "</th>", collapse = ""),
        "</tr></thead><tbody>", rows, "</tbody></table>")
}

# Region with a 5% margin on each side.
with_margin <- function(chr, start, end) {
    pad <- ceiling((end - start) * 0.05) + 500
    data.frame(chr = chr, start = pmax(1, start - pad), end = end + pad)
}

ctcf_note <- function(res) {
    b <- res$boundaries
    if (is.null(b)) return(NULL)
    percent <- function(x) paste0(round(100 * x), "%")
    paste0("<p><b>TAD boundaries and CTCF.</b> ", html_escape(res$ctcf), ". ",
        percent(b$with_ctcf), " of the ", format(b$boundaries, big.mark = ","),
        " boundaries have a CTCF peak within ", b$window / 1000, " kb, against ",
        percent(b$with_ctcf_moved), " after moving them by 100 to 300 kb.</p>")
}

report_html <- function(res, max_rows) {
    section <- function(title, df, columns, region, highlight, arcs, arc_title) {
        shown <- utils::head(df, max_rows)
        note <- paste0("<p>", nrow(shown), " of ", nrow(df), " rows shown.</p>")
        if (!nrow(shown)) return(c(paste0("<h2>", title, "</h2>"), note))
        link <- function(d, k = 1) ucscLink(region(d), res$genome, highlight(d),
            res$ucscTracks, arcs(d), arc_title, own_tracks(res$own, region(d),
                names, 20 %/% k, 80 %/% k, 300 %/% k))
        url <- link(shown)
        for (k in c(2, 4)) { # shorten the links that are too long
            long <- nchar(url) > 7800
            if (any(long)) url[long] <- link(shown[long, ], k)
        }
        c(paste0("<h2>", title, "</h2>"), note,
            html_table(shown[intersect(columns, names(shown))], url))
    }
    # TADs with genes and peaks; those with differential genes come first.
    tads <- res$tads[res$tads$n_genes > 0 & res$tads$n_peaks > 0, ]
    links <- res$links
    if (!is.null(tads$deg_status)) {
        tads <- tads[order(tads$deg_status == "none"), ]
        links <- links[order(links$gene_status == "none", links$gene_rank,
            abs(links$distance_to_tss)), ]
    } else {
        links <- links[order(links$gene_rank, abs(links$distance_to_tss)), ]
    }
    tad_region <- function(d) {
        data.frame(chr = d$chr, start = d$tad_start, end = d$tad_end)
    }
    names <- if (is.null(res$trackNames)) track_names(NULL) else res$trackNames
    tad_view <- function(d) with_margin(d$chr, d$tad_start, d$tad_end)
    hidden <- if (!length(res$ucscTracks)) {
        "<p>No public track was selected: UCSC shows the genes and arcs only.</p>"
    }
    c("<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\">",
        "<title>TAD-gene-peak links</title><style>",
        "body{font:14px sans-serif;margin:2em}table{border-collapse:collapse}",
        "td,th{border-bottom:1px solid #ddd;padding:4px 8px;text-align:left;",
        "max-width:320px;overflow-wrap:anywhere}thead{background:#f3f3f3}",
        "</style></head><body>",
        paste0("<h1>TAD-gene-peak links (", res$genome, ")</h1>"),
        "<p>Links open the UCSC Genome Browser. The TAD (first table) or the",
        "peak (second table) is highlighted. Arcs join the two ends of each",
        "TAD (first table), or the peak and the gene (second table).</p>",
        if (is.null(res$own)) {
            c("<p>A link holds the coordinates of its row and public data only.",
                "Your own peaks and differential genes are not displayed: use",
                "<code>showMine = TRUE</code> to see them.</p>")
        } else {
            c("<p>Your peaks (green), signal and differential genes (up in red, down in",
                "blue) are in the links: opening one sends those of the region",
                "to UCSC.</p>")
        },
        hidden, ctcf_note(res),
        section("TADs with genes and peaks", tads,
            c("tad_id", "n_genes", "n_peaks", "ctcf_at_start", "ctcf_at_end",
                "deg_status", "up_genes", "down_genes", "genes"),
            tad_view, tad_region,
            function(d) tad_arcs(res, tad_view(d), d),
            if (isTRUE(res$publicTADs)) "TADs" else names[["tads"]]),
        section("Gene-peak links", links,
            c("gene_name", "peak_id", "distance_to_tss", "gene_rank",
                "gene_status", "tad_id"),
            function(d) with_margin(d$chr, pmin(d$tss, d$peak_start),
                pmax(d$tss, d$peak_end)),
            function(d) data.frame(chr = d$chr, start = d$peak_start,
                end = d$peak_end),
            function(d) lapply(seq_len(nrow(d)), function(i) data.frame(
                chr = d$chr[i], start = d$tss[i],
                end = (d$peak_start[i] + d$peak_end[i]) %/% 2,
                name = d$gene_name[i])), "Peak-gene link"),
        "</body></html>")
}

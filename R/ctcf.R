# CTCF binds most TAD boundaries: the CTCF peaks of the same cells help to judge
# the boundaries.

simple_name <- function(x) gsub("[^a-z0-9]", "", tolower(x))

# Rows of `files` for a cell. Catalogue names can be longer than ENCODE names
# ("IMR90 fetal lung fibroblasts"): for cell lines, the first word is enough.
match_cell <- function(files, cell) {
    if (!length(cell) || is.na(cell) || !nzchar(cell)) return(files[0, ])
    name <- simple_name(files$cell)
    hit <- name == simple_name(cell)
    if (!any(hit)) {
        first <- simple_name(sub(" .*", "", cell))
        first <- sub("^h1h?esc$", "h1", first)
        if (grepl("^(mouse embryonic stem|mESC|ES-E14)", cell)) {
            first <- "e14tg2a4" # the mouse ES line most used in ENCODE
        }
        hit <- files$class == "cell line" & name == first
    }
    files[hit, ]
}

# Best CTCF file: same condition first, then cells without treatment or genetic
# change. ENCODE describes them in the biosample summary, which is empty for
# unmodified cell lines and gives the donor for tissues.
pick_ctcf <- function(files, conditions) {
    changed <- grepl("treat|modif|express|deplet|insert|delet|CRISPR|transfect",
        files$condition, ignore.case = TRUE)
    rank <- match(files$condition, unique(conditions))
    rank[is.na(rank)] <- ifelse(changed[is.na(rank)], NA, 100L)
    keep <- !is.na(rank)
    files <- files[keep, ]
    if (!nrow(files)) return(NULL)
    type <- match(files$output_type, c("optimal IDR thresholded peaks",
        "IDR thresholded peaks", "conservative IDR thresholded peaks"))
    best <- order(rank[keep], type, files$id)[1]
    out <- files[best, ]
    out$match <- if (rank[keep][best] < 100L) "same condition" else
        "reference: untreated cells"
    out
}

# `sources` is a list of list(cell, condition, what), by order of preference.
find_ctcf <- function(genome, sources) {
    sources <- Filter(function(x) length(x$cell) == 1L, sources)
    if (!length(sources) || !genome %in% names(encode_assembly)) return(NULL)
    files <- encode_table(c("type=File", "status=released", "file_format=bed",
        "assay_title=TF%20ChIP-seq", "target.label=CTCF",
        "output_category=annotation", "preferred_default=true",
        query_item("assembly", encode_assembly[[genome]]), "field=accession",
        "field=biosample_ontology.term_name",
        "field=biosample_ontology.classification",
        "field=simple_biosample_summary", "field=output_type"))
    names(files) <- c("id", "cell", "class", "condition", "output_type")
    files <- files[grepl("peaks$", files$output_type), ]
    for (x in sources) {
        found <- match_cell(files, x$cell)
        # The condition of the peaks counts if they come from the same cells.
        same <- Filter(function(y) {
            nrow(match_cell(found, y$cell)) > 0
        }, sources)
        conditions <- unlist(lapply(rev(same), `[[`, "condition"))
        best <- pick_ctcf(found, conditions)
        if (!is.null(best)) {
            best$from <- x$what
            return(best)
        }
    }
    NULL
}

# The connection stays open, so that a second question reads the next line.
terminal <- new.env()
read_answer <- function() {
    if (is.null(terminal$input)) terminal$input <- file("stdin", "r")
    readLines(terminal$input, 1L)
}

# Yes/no question in an R session or, for the command line, in a terminal. The
# default answer is used when there is nobody to ask.
ask <- function(question, answer = NULL, default = TRUE) {
    if (is.null(answer)) {
        answer <- if (interactive()) {
            readline(question)
        } else if (isTRUE(getOption("TADGenePeak.terminal"))) {
            cat(question, file = stderr())
            read_answer()
        } else {
            ""
        }
    }
    if (!length(answer) || !grepl("^\\s*[yn]", answer, ignore.case = TRUE)) {
        return(default)
    }
    grepl("^\\s*y", answer, ignore.case = TRUE)
}

# CTCF peaks and UCSC tracks for the cells of the TADs or, failing that, of the
# peaks. Never stops the analysis.
get_ctcf <- function(genome, cell, tads, peaks, add = NULL) {
    source <- function(gr, what) list(cell = metadata(gr)$cell,
        condition = metadata(gr)$condition, what = what)
    sources <- if (is.null(cell)) {
        list(source(tads, "TADs"), source(peaks, "peaks"))
    } else {
        list(list(cell = cell, condition = NULL, what = "cell"))
    }
    cells <- unique(unlist(lapply(sources, `[[`, "cell")))
    if (!length(cells) || !genome %in% names(encode_assembly)) return(NULL)
    if (is.null(add)) {
        add <- ask(paste0("Show the CTCF ChIP-seq of the same cells (",
            paste(cells, collapse = " or "), ") in UCSC, and compare it with ",
            "the TAD boundaries? [Y/n] "))
    }
    if (!add) return(NULL)
    tryCatch({
        best <- find_ctcf(genome, sources)
        if (is.null(best)) {
            message("No ENCODE CTCF peaks for these cells on ", genome, ".")
            return(NULL)
        }
        info <- encode_info(best$id)
        gr <- readRegions(cached(paste0(ENCODE_URL, info$href)))
        about <- paste0(best$cell, " CTCF (", best$id, "), ", best$match,
            if (best$from == "peaks") ", from the cells of the peaks: none for the TADs"
        )
        message("CTCF: ", about, ".")
        # Already displayed if CTCF is the peak set of the user.
        track <- if (!identical(metadata(peaks)$id, best$id)) {
            encode_track(best$id, info, encode_label(info), "120,40,140",
                paste0(" (", best$match, if (best$from == "peaks")
                    ", cells of the peaks", ")"))
        }
        list(peaks = gr, track = track, about = about)
    }, error = function(e) {
        message("CTCF peaks not added: ", conditionMessage(e))
        NULL
    })
}

# Is there a CTCF peak within `window` bp of each position?
near_ctcf <- function(chr, pos, ctcf, window) {
    at <- GRanges(chr, IRanges(pmax(1, pos - window), pmax(1, pos + window)))
    suppressWarnings(overlapsAny(at, ctcf, ignore.strand = TRUE))
}

# Share of TAD boundaries with CTCF, and the same share for the boundaries moved
# by 100 to 300 kb, as a reference.
test_boundaries <- function(tads, ctcf, window = 20000L) {
    # Neighbours share a boundary, sometimes written with a shift of 1 or 2 bp.
    ends <- data.frame(chr = rep(tads$chr, 2),
        pos = round(c(tads$tad_start, tads$tad_end), -2))
    ends <- unique(ends)
    ends <- ends[ends$pos > window, ]
    share <- function(shift) {
        pos <- ends$pos + shift
        ok <- pos > window
        mean(near_ctcf(ends$chr[ok], pos[ok], ctcf, window))
    }
    data.frame(boundaries = nrow(ends), window = window,
        with_ctcf = share(0),
        with_ctcf_moved = mean(vapply(c(-3:-1, 1:3) * 1e5, share, 0)))
}

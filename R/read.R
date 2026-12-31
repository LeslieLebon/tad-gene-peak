BED_EXT <- "\\.(bed|bedpe|narrowpeak|broadpeak)(\\.gz)?$"
GTF_EXT <- "\\.(gtf|gff|gff3)(\\.gz)?$"

# First column of `df` whose name is in `candidates` (case-insensitive).
pick_col <- function(df, candidates) {
    i <- match(candidates, tolower(names(df)))
    i <- i[!is.na(i)]
    if (length(i)) names(df)[i[1]] else NA_character_
}

# Reads a text table, guessing the separator. `has_header` receives the fields
# of the first line. Semicolon-separated files use decimal commas.
read_text_table <- function(path, has_header) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[!grepl("^(#|track|browser)|^\\s*$", lines)]
    if (!length(lines)) stop("Empty file: ", path, call. = FALSE)
    seps <- c("\t", ";", ",")
    found <- seps[vapply(seps, grepl, logical(1), x = lines[1], fixed = TRUE)]
    sep <- if (length(found)) found[1] else ""
    fields <- scan(text = lines[1], what = "", sep = sep, quiet = TRUE)
    header <- has_header(fields)
    df <- read.table(
        text = lines, sep = sep, header = header, quote = "\"",
        dec = if (sep == ";") "," else ".", comment.char = "",
        stringsAsFactors = FALSE, check.names = FALSE
    )
    list(df = df, header = header)
}

# Names the columns of a headerless BED-like table.
name_bed_columns <- function(df, path) {
    bed_names <- c("chr", "start", "end", "name", "score", "strand")
    if (grepl("\\.bedpe(\\.gz)?$", path, ignore.case = TRUE)) {
        # Contact domains: both anchors are the domain itself.
        df <- df[seq_len(3)]
    } else if (grepl("(narrow|broad)peak(\\.gz)?$", path, ignore.case = TRUE)) {
        bed_names <- c(bed_names, "signalValue", "pValue", "qValue", "summit")
    }
    n <- min(ncol(df), length(bed_names))
    names(df)[seq_len(n)] <- bed_names[seq_len(n)]
    df
}

#' Read genomic regions from a file
#'
#' Reads BED, narrowPeak, broadPeak and BEDPE files, and CSV or TSV tables with
#' a header, such as DiffBind or DESeq2 output. BED-like files are read as
#' 0-based and tables with a header as 1-based. Extra columns are kept.
#'
#' @param path Path to the file, which can be gzipped.
#' @return A `GRanges` object.
#' @export
#' @examples
#' readRegions(system.file("extdata", "tads.bed", package = "TADGenePeak"))
readRegions <- function(path) {
    tab <- read_text_table(path, function(fields) {
        if (length(fields) < 3) {
            stop("At least 3 columns (chr, start, end) are needed: ", path,
                call. = FALSE)
        }
        is.na(suppressWarnings(as.numeric(fields[2])))
    })
    df <- if (tab$header) tab$df else name_bed_columns(tab$df, path)
    cols <- c(
        chr = pick_col(df, c("seqnames", "chr", "chrom", "chromosome", "chr1")),
        start = pick_col(df, c("start", "chromstart", "start_position", "x1")),
        end = pick_col(df, c("end", "chromend", "stop", "end_position", "x2"))
    )
    if (anyNA(cols)) {
        stop("Column(s) not found in ", path, ": ",
            paste(names(cols)[is.na(cols)], collapse = ", "), call. = FALSE)
    }
    zero_based <- !tab$header || grepl(BED_EXT, path, ignore.case = TRUE) ||
        cols[["start"]] %in% c("x1", "chromStart")
    strand_col <- pick_col(df, "strand")
    strand <- if (is.na(strand_col)) "*" else as.character(df[[strand_col]])
    strand[!strand %in% c("+", "-")] <- "*"
    gr <- GRanges(
        as.character(df[[cols["chr"]]]),
        IRanges(as.integer(df[[cols["start"]]]) + as.integer(zero_based),
            as.integer(df[[cols["end"]]])),
        strand = strand
    )
    extra <- setdiff(names(df), c(cols, strand_col, "width", ""))
    mcols(gr) <- DataFrame(df[extra], check.names = FALSE)
    gr
}

# Value of attribute `key` in GTF (key "value") or GFF3 (key=value) attributes.
gtf_attribute <- function(attributes, key) {
    pattern <- paste0("(^|.*[; ])", key, "[ =]\"?([^\";]+).*")
    ifelse(grepl(pattern, attributes), sub(pattern, "\\2", attributes),
        NA_character_)
}

# Reads only the gene lines of a GTF/GFF file, by chunks to save memory.
read_gtf_genes <- function(path) {
    con <- gzfile(path, "r")
    on.exit(close(con))
    kept <- list()
    while (length(lines <- readLines(con, n = 500000L))) {
        # Fixed patterns are much faster than one regular expression.
        is_gene <- Reduce(`|`, lapply(
            c("\tgene\t", "\tncRNA_gene\t", "\tpseudogene\t"),
            function(type) grepl(type, lines, fixed = TRUE)))
        kept[[length(kept) + 1L]] <- lines[is_gene & !startsWith(lines, "#")]
    }
    kept <- unlist(kept)
    if (!length(kept)) stop("No 'gene' line in ", path, call. = FALSE)
    f <- do.call(rbind, strsplit(kept, "\t", fixed = TRUE))
    first_known <- function(keys) {
        Reduce(function(a, b) ifelse(is.na(a), b, a),
            lapply(keys, function(k) gtf_attribute(f[, 9], k)))
    }
    GRanges(f[, 1], IRanges(as.integer(f[, 4]), as.integer(f[, 5])),
        strand = ifelse(f[, 7] %in% c("+", "-"), f[, 7], "*"),
        gene_id = sub("^gene:", "", first_known(c("gene_id", "ID"))),
        gene_name = first_known(c("gene_name", "Name")),
        gene_type = first_known(c("gene_type", "gene_biotype", "biotype")))
}

#' Read genes from a file
#'
#' @param path Path to a GTF or GFF file, a BED6 file or a table with a header.
#' @param geneType Gene types to keep, such as `"protein_coding"`.
#' @return A `GRanges` object with columns `gene_id` and `gene_name`.
#' @export
#' @examples
#' readGenes(system.file("extdata", "genes.gtf", package = "TADGenePeak"))
readGenes <- function(path, geneType = NULL) {
    gr <- if (grepl(GTF_EXT, path, ignore.case = TRUE)) {
        read_gtf_genes(path)
    } else {
        readRegions(path)
    }
    format_genes(gr, geneType, path)
}

# Filters genes by type and keeps two columns: gene_id and gene_name.
format_genes <- function(gr, geneType, path) {
    if (!is.null(geneType)) {
        type_col <- pick_col(mcols(gr), c("gene_type", "gene_biotype", "biotype"))
        if (is.na(type_col)) {
            stop("No gene_type or gene_biotype column in ", path, call. = FALSE)
        }
        gr <- gr[mcols(gr)[[type_col]] %in% geneType]
        if (!length(gr)) {
            stop("No gene of type: ", paste(geneType, collapse = ", "),
                call. = FALSE)
        }
    }
    id_col <- pick_col(mcols(gr), c("gene_id", "ensembl_gene_id", "id"))
    name_col <- pick_col(mcols(gr), c("gene_name", "symbol", "gene_symbol",
        "external_gene_name", "gene", "name"))
    if (is.na(id_col) && is.na(name_col)) {
        stop("No gene name column in ", path, call. = FALSE)
    }
    id <- as.character(mcols(gr)[[if (is.na(id_col)) name_col else id_col]])
    name <- as.character(mcols(gr)[[if (is.na(name_col)) id_col else name_col]])
    missing <- is.na(name) | name == ""
    name[missing] <- id[missing]
    mcols(gr) <- DataFrame(gene_id = id, gene_name = name)
    gr
}

#' Read differentially expressed genes
#'
#' The status comes from a column named `status`, `deg`, `direction` or
#' `regulation` (values `up` and `down`) if there is one. Otherwise it is
#' computed from the log2 fold change and the adjusted p-value.
#'
#' @param path Path to a CSV or TSV table with a header.
#' @param maxPadj,minLFC Thresholds on the adjusted p-value and on the absolute
#'   log2 fold change, used when the table has no status column.
#' @return A `data.frame` with columns `gene` and `status` (`up` or `down`).
#' @export
#' @examples
#' readDEG(system.file("extdata", "deg.csv", package = "TADGenePeak"))
readDEG <- function(path, maxPadj = 0.05, minLFC = 0) {
    df <- read_text_table(path, function(fields) TRUE)$df
    gene_col <- pick_col(df, c("gene_id", "ensembl_gene_id", "gene_name",
        "symbol", "gene_symbol", "gene", "name", "id"))
    gene <- if (!is.na(gene_col)) {
        df[[gene_col]]
    } else if (is.character(attr(df, "row.names"))) {
        rownames(df) # write.table() stores the genes as row names
    } else {
        df[[1]]
    }
    status_col <- pick_col(df, c("status", "deg", "direction", "regulation",
        "iddeg"))
    if (!is.na(status_col)) {
        status <- tolower(as.character(df[[status_col]]))
    } else {
        lfc_col <- pick_col(df, c("log2foldchange", "log2fc", "logfc", "lfc"))
        padj_col <- pick_col(df, c("padj", "fdr", "adj.p.val", "qvalue"))
        if (is.na(lfc_col) || is.na(padj_col)) {
            stop("A status column (up/down), or log2FoldChange and padj, is ",
                "needed in ", path, call. = FALSE)
        }
        lfc <- df[[lfc_col]]
        signif <- !is.na(df[[padj_col]]) & df[[padj_col]] <= maxPadj &
            abs(lfc) >= minLFC
        status <- ifelse(signif & lfc > 0, "up",
            ifelse(signif & lfc < 0, "down", ""))
    }
    keep <- status %in% c("up", "down")
    deg <- unique(data.frame(gene = as.character(gene)[keep],
        status = status[keep], stringsAsFactors = FALSE))
    if (anyDuplicated(deg$gene)) {
        stop("Some genes are both 'up' and 'down' in ", path, call. = FALSE)
    }
    deg
}

# Minimal bigWig reader. rtracklayer does not read bigWig files on Windows, and
# only the maximum signal in a few bins is needed here. The format is described
# in Kent et al., Bioinformatics 2010 (supplementary data).

u32 <- function(con, n, endian) {
    x <- as.numeric(readBin(con, "integer", n, 4L, endian = endian))
    ifelse(is.na(x), 2^31, ifelse(x < 0, x + 2^32, x))
}

u16 <- function(con, n, endian) {
    readBin(con, "integer", n, 2L, signed = FALSE, endian = endian)
}

# 64-bit integers, from two 32-bit words.
to_u64 <- function(a, b, endian) {
    if (endian == "little") a + b * 2^32 else a * 2^32 + b
}

u64 <- function(con, n, endian) {
    x <- matrix(u32(con, 2 * n, endian), nrow = 2)
    to_u64(x[1, ], x[2, ], endian)
}

open_bigwig <- function(path) {
    con <- file(path, "rb")
    ok <- FALSE
    on.exit(if (!ok) close(con))
    magic <- readBin(con, "raw", 4L)
    endian <- if (identical(magic, as.raw(c(0x26, 0xfc, 0x8f, 0x88)))) {
        "little"
    } else if (identical(magic, rev(as.raw(c(0x26, 0xfc, 0x8f, 0x88))))) {
        "big"
    } else {
        stop("Not a bigWig file: ", path, call. = FALSE)
    }
    n_zoom <- u16(con, 2L, endian)[2]
    offsets <- u64(con, 3L, endian) # chromosome tree, data, index
    u16(con, 2L, endian)
    u64(con, 2L, endian)
    compressed <- u32(con, 1L, endian) > 0
    seek(con, 64)
    levels <- data.frame(size = 0, index = offsets[3])
    for (i in seq_len(n_zoom)) {
        size <- u32(con, 2L, endian)[1]
        levels <- rbind(levels, data.frame(size = size,
            index = u64(con, 2L, endian)[2]))
    }
    bw <- list(con = con, path = path, endian = endian, levels = levels,
        compressed = compressed, blocks = new.env())
    bw$chroms <- read_chroms(bw, offsets[1])
    ok <- TRUE
    bw
}

read_chroms <- function(bw, offset) {
    con <- bw$con
    seek(con, offset + 8)
    key <- u32(con, 2L, bw$endian)[1]
    node <- function(at) {
        seek(con, at)
        leaf <- readBin(con, "integer", 2L, 1L)[1] == 1L
        n <- u16(con, 1L, bw$endian)
        items <- lapply(seq_len(n), function(i) {
            name <- readBin(con, "raw", key)
            list(name = rawToChar(name[name != 0]), v = u32(con, 2L, bw$endian))
        })
        if (leaf) {
            return(data.frame(chr = vapply(items, `[[`, "", "name"),
                id = vapply(items, function(x) x$v[1], 0),
                size = vapply(items, function(x) x$v[2], 0)))
        }
        do.call(rbind, lapply(items, function(x) {
            node(to_u64(x$v[1], x$v[2], bw$endian))
        }))
    }
    node(offset + 32)
}

# All data blocks of a zoom level: chromosomes, positions, offset and size.
bigwig_blocks <- function(bw, level) {
    name <- as.character(level)
    if (is.null(bw$blocks[[name]])) {
        con <- bw$con
        node <- function(at) {
            seek(con, at)
            leaf <- readBin(con, "integer", 2L, 1L)[1] == 1L
            n <- u16(con, 1L, bw$endian)
            words <- if (leaf) 8L else 6L
            x <- matrix(u32(con, n * words, bw$endian), nrow = words)
            offset <- to_u64(x[5, ], x[6, ], bw$endian)
            if (!leaf) return(do.call(rbind, lapply(offset, node)))
            cbind(x[1, ], x[2, ], x[3, ], x[4, ], offset,
                to_u64(x[7, ], x[8, ], bw$endian))
        }
        bw$blocks[[name]] <- node(bw$levels$index[level] + 48)
    }
    bw$blocks[[name]]
}

# start (0-based), end and value of the items of one block.
read_block <- function(bw, offset, size, zoom) {
    seek(bw$con, offset)
    raw <- readBin(bw$con, "raw", size)
    if (bw$compressed) raw <- memDecompress(raw, "gzip")
    con <- rawConnection(raw)
    on.exit(close(con))
    float <- function(bytes, skip, n, by) {
        i <- rep(seq_len(n) - 1L, each = 4L) * by + skip + rep(1:4, n)
        readBin(bytes[i], "numeric", n, 4L, endian = bw$endian)
    }
    if (zoom) { # 32 bytes: chr, start, end, n, min, max, sum, sum of squares
        n <- length(raw) %/% 32L
        x <- matrix(u32(con, n * 8L, bw$endian), nrow = 8L)
        return(cbind(x[2, ], x[3, ], float(raw, 20L, n, 32L)))
    }
    head <- u32(con, 5L, bw$endian)
    type <- readBin(con, "integer", 2L, 1L)[1]
    n <- u16(con, 1L, bw$endian)
    words <- c(3L, 2L, 1L)[type] # bedGraph, variableStep, fixedStep
    x <- matrix(u32(con, n * words, bw$endian), nrow = words)
    value <- float(raw[-(1:24)], (words - 1L) * 4L, n, words * 4L)
    start <- if (type == 3L) head[2] + (seq_len(n) - 1) * head[4] else x[1, ]
    end <- if (type == 1L) x[2, ] else start + head[5]
    cbind(start, end, value)
}

# Id of a chromosome in the file, with or without "chr"; `NA` if absent.
bigwig_chrom <- function(bw, chr) {
    names <- c(chr, sub("^chr", "", chr), paste0("chr", chr),
        if (chr %in% c("chrM", "M")) "MT")
    id <- bw$chroms$id[match(names, bw$chroms$chr)]
    id[!is.na(id)][1]
}

# Maximum signal in `bins` bins of a region (1-based); `NA` where there is none.
bigwig_max <- function(bw, chr, start, end, bins) {
    out <- rep(NA_real_, bins)
    id <- bigwig_chrom(bw, chr)
    if (is.na(id)) return(out)
    step <- (end - start + 1) / bins
    level <- which(bw$levels$size <= step / 4) # summaries finer than the bins
    level <- level[which.max(bw$levels$size[level])]
    b <- bigwig_blocks(bw, level)
    after <- b[, 1] < id | (b[, 1] == id & b[, 2] < end)
    before <- b[, 3] > id | (b[, 3] == id & b[, 4] > start - 1)
    for (i in which(after & before)) {
        x <- read_block(bw, b[i, 5], b[i, 6], level > 1L)
        if (level > 1L) { # each summary counts once, at its middle
            x[, 1] <- floor((x[, 1] + x[, 2]) / 2)
            x[, 2] <- x[, 1] + 1
        }
        x <- x[x[, 2] > start - 1 & x[, 1] < end, , drop = FALSE]
        if (!nrow(x)) next
        first <- pmax(floor((x[, 1] - start + 1) / step), 0) + 1
        last <- pmin(ceiling((x[, 2] - start + 1) / step), bins)
        n <- pmax(last - first + 1, 0)
        bin <- sequence(n, first)
        best <- tapply(rep(x[, 3], n), bin, max)
        at <- as.integer(names(best))
        out[at] <- pmax(out[at], best, na.rm = TRUE)
    }
    out
}

chr1_size <- c(hg38 = 248956422, hg19 = 249250621, mm10 = 195471971,
    mm9 = 197195432)

# Checks the user's bigWig files: name, and local path or web address.
check_signal <- function(signal, genome) {
    if (is.null(signal)) return(NULL)
    signal <- unlist(signal)
    label <- if (is.null(names(signal))) rep("", length(signal)) else
        names(signal)
    label[label == ""] <- sub("\\.(bw|bigwig)$", "",
        basename(signal[label == ""]), ignore.case = TRUE)
    label <- clean_name(label)
    if (anyDuplicated(label)) {
        stop("Give different names to your tracks.", call. = FALSE)
    }
    web <- grepl("^https?://", signal)
    for (path in signal[!web]) {
        if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
        bw <- open_bigwig(path)
        size <- bw$chroms$size[bw$chroms$chr %in% c("chr1", "1")]
        close(bw$con)
        if (!is.null(genome) && length(size) == 1L &&
            size != chr1_size[[genome]]) {
            found <- names(chr1_size)[chr1_size == size]
            stop(path, " is not on ", genome, if (length(found))
                paste0(" but on ", found), ".", call. = FALSE)
        }
    }
    data.frame(name = label, path = unname(signal), web = web)
}

signal_colors <- c("0,110,50", "190,90,0", "90,60,160", "0,120,140")

# The region and what is around it, for zooming out 10 times in UCSC.
wide_region <- function(region) {
    pad <- ceiling((region$end - region$start) * 4.5)
    data.frame(chr = region$chr, start = pmax(1, region$start - pad),
        end = region$end + pad)
}

# Two small tracks per file, with the signal written in the link: the region, and
# a coarser one for zooming out. UCSC does not take two resolutions in one track.
signal_tracks <- function(signal, region, bins) {
    bws <- lapply(signal$path, open_bigwig)
    on.exit(for (bw in bws) close(bw$con))
    num <- function(v) format(v, scientific = FALSE, trim = TRUE)
    wide <- wide_region(region)
    curve <- function(k, region, suffix, height) {
        size <- bws[[k]]$chroms$size[match(
            bigwig_chrom(bws[[k]], region$chr), bws[[k]]$chroms$id)]
        # Whole steps, as UCSC wants, within the chromosome.
        end <- min(region$end, size)
        step <- max(1, ceiling((end - region$start + 1) / bins))
        n <- floor((end - region$start + 1) / step)
        if (n < 1) return(NULL)
        x <- bigwig_max(bws[[k]], region$chr, region$start,
            region$start + n * step - 1, n)
        x[is.na(x)] <- 0
        color <- signal_colors[(k - 1) %% length(signal_colors) + 1]
        name <- paste0(signal$name[k], suffix)
        c(paste0("track type=wiggle_0 name=\"", name, "\" description=\"",
            name, " (maximum per ", num(step), " bp)\" visibility=full ",
            "autoScale=on maxHeightPixels=", height, " color=", color),
            paste0("fixedStep chrom=", ucsc_chrom(region$chr), " start=",
                num(region$start), " step=", num(step), " span=", num(step)),
            formatC(x, digits = 3, format = "fg", width = 1))
    }
    vapply(seq_len(nrow(region)), function(i) {
        # No flat track for a chromosome that the file does not hold.
        has <- vapply(bws, function(bw) {
            !is.na(bigwig_chrom(bw, region$chr[i]))
        }, NA)
        text <- lapply(which(has), function(k) {
            c(curve(k, region[i, ], "", "100:80:16"),
                curve(k, wide[i, ], " - zoom out", "100:40:16"))
        })
        paste(unlist(text), collapse = "\n")
    }, "")
}

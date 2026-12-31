# Builds inst/extdata/tad_catalog.tsv, from the package root:
#   Rscript inst/scripts/make_tad_catalog.R
# UCSC tracks are listed with the UCSC API. Tracks that hold TAD boundaries rather
# than TADs (tadsSchmitt, tadsMcArthur) are left out.
list_tracks <- function(genome) {
    url <- paste0("https://api.genome.ucsc.edu/list/tracks?genome=", genome,
        ";trackLeavesOnly=0")
    jsonlite::fromJSON(url, simplifyVector = FALSE)[[genome]]
}
parse_label <- function(parent, label) {
    inside <- sub(".*\\(([^()]*)\\)$", "\\1", label)
    if (parent == "tads3dgb") { # "<cell> TAD domains (<tissue>, <assay>, <ref>)"
        parts <- strsplit(inside, ", ", fixed = TRUE)[[1]]
        n <- length(parts)
        return(c(sub(" TAD domains \\(.*", "", label),
            paste(parts[seq_len(n - 2)], collapse = ", "), parts[n - 1],
            parts[n], "3D Genome Browser 2.0"))
    }
    if (parent == "tadsEncode") { # "ENCODE TADs in <cell> (<experiment>)"
        return(c(sub("^ENCODE TADs in (.*) \\([^()]*\\)$", "\\1", label), "",
            "Hi-C", inside, "ENCODE contact domains"))
    }
    c(sub("^TAD domains in (.*) \\([^()]*\\)$", "\\1", label), "", "Hi-C",
        "GSE35156", "Dixon et al. 2012")
}
ucsc_rows <- function(genome) {
    all <- list_tracks(genome)
    parents <- intersect(c("tadsDixon", "tadsEncode", "tads3dgb"), names(all))
    do.call(rbind, lapply(parents, function(parent) {
        subs <- Filter(is.list, all[[parent]])
        do.call(rbind, lapply(names(subs), function(track) {
            p <- parse_label(parent, subs[[track]]$longLabel)
            data.frame(id = paste0("ucsc:", track), genome = genome,
                cell = p[1], tissue = p[2], assay = p[3], reference = p[4],
                source = p[5], parent = parent, url = "")
        }))
    }))
}
rao <- c("GM12878_primary+replicate", "HMEC", "HUVEC", "HeLa", "IMR90", "K562",
    "KBM7", "NHEK", "CH12-LX")
rao_cell <- sub("_.*", "", rao)
rao_rows <- data.frame(
    id = paste0("rao2014:", rao_cell),
    genome = ifelse(rao_cell == "CH12-LX", "mm9", "hg19"), cell = rao_cell,
    tissue = "", assay = "Hi-C", reference = "GSE63525",
    source = "Rao et al. 2014 contact domains", parent = "",
    url = paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/",
        "suppl/GSE63525_", rao, "_Arrowhead_domainlist.txt.gz")
)
tadmap_rows <- data.frame(
    id = "tadmap:consensus", genome = c("hg38", "mm10"),
    cell = "consensus across cell types", tissue = "", assay = "Hi-C",
    reference = "doi:10.1101/2021.10.28.466333",
    source = "TAD Map (Singh and Berger)", parent = "",
    url = paste0("https://cb.csail.mit.edu/tadmap/TADMap_scaffold_",
        c("hs", "mm"), ".bed")
)
# ENCODE TADs in BED format (40 kb bins), which are not among the UCSC tracks.
encode <- read.delim(paste0("https://www.encodeproject.org/report.tsv?type=File",
    "&status=released&file_format=bed&output_type=contact%20domains",
    "&assembly=hg19&assembly=GRCh38&field=accession&field=assembly",
    "&field=biosample_ontology.term_name&field=dataset"), skip = 1, quote = "",
    header = TRUE, stringsAsFactors = FALSE)
encode_rows <- data.frame(id = encode[[1]],
    genome = ifelse(encode[[2]] == "GRCh38", "hg38", "hg19"),
    cell = encode[[3]], tissue = "", assay = "Hi-C",
    reference = basename(encode[[4]]), source = "ENCODE TADs (BED)",
    parent = "", url = "")
catalog <- rbind(do.call(rbind, lapply(c("hg38", "hg19", "mm10"), ucsc_rows)),
    encode_rows, rao_rows, tadmap_rows)
stopifnot(!anyDuplicated(catalog[c("id", "genome")]))
write.table(catalog, "inst/extdata/tad_catalog.tsv", sep = "\t", quote = FALSE,
    row.names = FALSE)

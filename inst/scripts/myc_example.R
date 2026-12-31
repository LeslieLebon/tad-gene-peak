# Public-data example: the colorectal cancer risk variant rs6983267 and MYC.
#   Rscript inst/scripts/myc_example.R
library(TADGenePeak)
res <- linkTADGenePeak(
    tads = "ENCFF569KNS", # TADs, DLD-1 colorectal cells
    genes = "gencode:v19",
    peaks = "ENCFF590YIB", # H3K27ac peaks, HCT116 colorectal cells
    genome = "hg19", geneType = "protein_coding"
)
snp <- 128413305 # rs6983267, chr8, hg19
hit <- subset(res$links, chr == "chr8" & peak_start <= snp & peak_end >= snp)
print(hit[c("gene_name", "distance_to_tss", "nearest_gene", "gene_rank")],
    row.names = FALSE)
cat("Genes per linked peak:\n")
print(quantile(table(res$links$peak_id)))
writeResults(res, "myc_example")

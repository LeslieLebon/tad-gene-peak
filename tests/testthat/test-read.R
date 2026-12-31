test_that("tables written with decimal commas or row names are read", {
    f <- tmp(c("chr;start;end;log2FC", "chr1;18901;19101;1,5"), ".csv")
    expect_equal(readRegions(f)$log2FC, 1.5)
    df <- data.frame(seqnames = "chr1", start = 5L, end = 9L, strand = "*",
        FDR = 0.01)
    f <- tempfile(fileext = ".csv"); write.csv(df, f)
    g <- tempfile(fileext = ".txt"); write.table(df, g, sep = "\t")
    expect_equal(start(readRegions(f)), 5)
    expect_equal(readRegions(g)$FDR, 0.01)
})

test_that("BED is 0-based, and narrowPeak summits are used", {
    f <- tmp("chr1\t1000\t2000\tp\t0\t.\t1\t2\t3\t100", ".narrowPeak")
    gr <- readRegions(f)
    expect_equal(start(gr), 1001)
    expect_equal(TADGenePeak:::peak_position(gr), 1101)
})

test_that("contact domain files from ENCODE and GEO are read", {
    encode <- tmp(c("#chr1\tx1\tx2\tchr2\ty1\ty2\tname",
        "chr10\t100\t200\tchr10\t100\t200\t."), ".bedpe")
    geo <- tmp(c("chr1\tx1\tx2\tchr2\ty1\ty2\tcolor",
        "10\t100\t200\t10\t100\t200\t255,255,0"), ".txt")
    expect_equal(c(start(readRegions(encode)), end(readRegions(encode))),
        c(101, 200))
    expect_equal(c(start(readRegions(geo)), end(readRegions(geo))), c(101, 200))
})

test_that("genes are read from GTF and GFF3", {
    gff <- tmp(c("##gff-version 3", paste0("1\tens\tgene\t10\t20\t.\t-\t.\t",
        "ID=gene:ENSG01;Name=AAA;biotype=protein_coding"),
        "1\tens\tmRNA\t10\t20\t.\t-\t.\tID=transcript:T1;Name=AAA-1"), ".gff3")
    g <- readGenes(gff)
    expect_equal(c(g$gene_id, g$gene_name), c("ENSG01", "AAA"))
    expect_equal(as.character(strand(g)), "-")
    expect_equal(readGenes(ex("genes.gtf"))$gene_name[1:2], c("GeneA", "GeneB"))
    expect_false("GeneC" %in%
        readGenes(ex("genes.gtf"), "protein_coding")$gene_name)
})

test_that("DEG tables are recognised", {
    want <- data.frame(gene = c("A", "B"), status = c("up", "down"))
    f <- tmp(c("gene\tidDEG", "A\tup", "B\tdown", "C\texpressed"), ".txt")
    expect_equal(readDEG(f), want)
    d <- data.frame(log2FoldChange = c(2, -2, 0.1), padj = 0.01,
        row.names = c("A", "B", "C"))
    f <- tempfile(fileext = ".csv"); write.csv(d, f)
    g <- tempfile(fileext = ".txt"); write.table(d, g, sep = "\t")
    expect_equal(readDEG(f, minLFC = 1), want)
    expect_equal(readDEG(g, minLFC = 1), want)
})

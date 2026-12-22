locus <- S4Vectors::metadata(makeDemoSE())$locus
tracks <- function(w) w$x$data$tracks

test_that("cxlocuszoom draws one point per variant over the gene track", {
    w <- cxlocuszoom(locus$gwas, genes = locus$genes, exons = locus$exons,
        recomb = locus$recomb, id = "rsid", ld = "r2")
    expect_s3_class(w, "canvasXpress")
    expect_equal(w$x$config$graphType, "Genome")
    tr <- tracks(w)
    expect_length(tr, 2)
    expect_length(tr[[1]]$dataframe$pos, length(locus$gwas))
    expect_equal(unlist(tr[[1]]$dataframe$logp), -log10(locus$gwas$p))
    ids <- vapply(tr[[2]]$data, `[[`, character(1), "id")
    expect_setequal(ids, locus$genes$gene)
    expect_true(all(lengths(lapply(tr[[2]]$data, `[[`, "data")) == 5))
})

test_that("region restricts the variants and clips the genes", {
    w <- cxlocuszoom(locus$gwas, region = "7:1050000-1350000",
        genes = locus$genes)
    tr <- tracks(w)
    pos <- unlist(tr[[1]]$dataframe$pos)
    expect_true(all(pos >= 1050000 & pos <= 1350000))
    spans <- unlist(lapply(tr[[2]]$data, `[[`, "data"))
    expect_true(all(spans >= 1050000 & spans <= 1350000))
})

test_that("a RangedSummarizedExperiment gives the same plot", {
    gr <- locus$gwas
    rse <- SummarizedExperiment::SummarizedExperiment(
        assays = list(x = matrix(0, length(gr), 1)), rowRanges = gr)
    expect_equal(tracks(cxlocuszoom(rse, id = "rsid")),
        tracks(cxlocuszoom(gr, id = "rsid")))
})

test_that("cxlocuszoom rejects unusable input", {
    gr <- locus$gwas
    expect_error(cxlocuszoom(data.frame(p = 1)), "must be a GRanges")
    expect_error(cxlocuszoom(gr, p = "nope"), "missing")
    expect_error(cxlocuszoom(gr, region = "chr1:1-10"), "No variants")
    expect_error(cxlocuszoom(gr, genes = locus$genes, gene_id = "symbol"),
        "missing from 'genes'")
    two <- suppressWarnings(c(gr, GenomicRanges::GRanges("chr8:5", p = 0.5,
        rsid = "z", r2 = 0)))
    expect_error(cxlocuszoom(two), "one chromosome")
})

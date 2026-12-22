brackets <- function(w) w$x$config$statInference$comparisons

test_that("cxboxplot draws no brackets by default", {
    w <- cxboxplot(makeDemoSE(), feature = "ALB", group = "Condition")
    expect_null(w$x$config$showStatInference)
    expect_null(w$x$config$statInference)
})

test_that("faceted paired comparisons match stats::t.test in each panel", {
    se <- makeDemoSE()
    w <- cxboxplot(se, feature = "ALB", group = "Condition",
        segregate = "Cohort", connect = "Patient", comparisons = TRUE)
    b <- brackets(w)
    expect_true(w$x$config$showStatInference)
    expect_length(b, 2)
    p <- vapply(b, `[[`, numeric(1), "p")
    names(p) <- vapply(b, `[[`, character(1), "scope")
    expect_equal(p, S4Vectors::metadata(se)$albPaired)
    expect_equal(vapply(b, `[[`, numeric(1), "padj"),
        p.adjust(unname(p), "BH"))
})

test_that("unpaired tests cover every pair and honour test and correction", {
    bse <- makeBeeswarmDemo(n_per_group = 20)
    x <- SummarizedExperiment::assay(bse)[1, ]
    g <- bse$Group
    w <- cxboxplot(bse, feature = "Expression", group = "Group",
        comparisons = TRUE, test = "wilcox.test", correction = "none",
        annotate = "stars")
    b <- brackets(w)
    expect_length(b, 10)
    expect_equal(b[[1]]$p, wilcox.test(x[g == b[[1]]$groups[[1]]],
        x[g == b[[1]]$groups[[2]]])$p.value)
    expect_null(b[[1]]$padj)
    expect_equal(w$x$config$statInference$annotate, "stars")
})

test_that("a paired test matches subjects rather than sample order", {
    before <- c(5, 7, 6, 9)
    after  <- c(6, 9, 6.5, 12)
    shuffle <- c(3, 1, 4, 2)
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(e = matrix(c(before, after[shuffle], 40), nrow = 1,
            dimnames = list("g", paste0("s", 1:9)))),
        colData = S4Vectors::DataFrame(
            t = c(rep("a", 4), rep("b", 5)),
            id = c(paste0("P", 1:4), paste0("P", shuffle), "P9")))
    w <- cxboxplot(se, "g", group = "t", connect = "id", comparisons = TRUE)
    expect_equal(brackets(w)[[1]]$p,
        t.test(before, after, paired = TRUE)$p.value)
})

test_that("supplied p-values are used as given", {
    tab <- data.frame(group1 = "Baseline", group2 = "Week 12", p = 0.01,
        padj = 0.04, Cohort = "Cohort B")
    w <- cxboxplot(makeDemoSE(), feature = "ALB", group = "Condition",
        segregate = "Cohort", comparisons = tab)
    b <- brackets(w)[[1]]
    expect_equal(b$p, 0.01)
    expect_equal(b$padj, 0.04)
    expect_equal(b$scope, "Cohort B")
})

test_that("invalid comparisons are rejected", {
    se <- makeDemoSE()
    box <- function(...) cxboxplot(se, "ALB", group = "Condition", ...)
    expect_error(box(comparisons = list(c("Baseline", "Week 99"))), "Unknown")
    expect_error(box(comparisons = list("Baseline")), "exactly two")
    expect_error(box(comparisons = data.frame(a = 1)), "group1, group2 and p")
    expect_error(box(comparisons = TRUE, paired = TRUE), "needs 'connect'")
    expect_error(box(comparisons = TRUE, connect = "Cohort"),
        "one observation per subject")
})

test_that("comparisons that cannot be tested are dropped with a warning", {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(e = matrix(c(1, 2, 3), nrow = 1,
            dimnames = list("g", paste0("s", 1:3)))),
        colData = S4Vectors::DataFrame(t = c("a", "a", "b")))
    expect_warning(w <- cxboxplot(se, "g", group = "t", comparisons = TRUE),
        "dropped")
    expect_null(w$x$config$statInference)
})

# Flatten a GRanges (or the rowRanges of a RangedSummarizedExperiment) to a
# plain data frame: chrom, start, end, strand, then the metadata columns with
# their names untouched. `what` names the argument in the error message.
.cxRangeFrame <- function(x, what) {
    if (methods::is(x, "RangedSummarizedExperiment")) {
        x <- SummarizedExperiment::rowRanges(x)
    }
    if (!methods::is(x, "GenomicRanges")) {
        stop("'", what, "' must be a GRanges.", call. = FALSE)
    }
    core <- as.data.frame(GenomicRanges::granges(x), row.names = NULL)
    out <- data.frame(
        chrom = as.character(core$seqnames), start = core$start,
        end = core$end, strand = as.character(core$strand),
        stringsAsFactors = FALSE)
    meta <- S4Vectors::mcols(x)
    for (col in setdiff(colnames(meta), colnames(out))) {
        out[[col]] <- meta[[col]]
    }
    if (!is.null(names(x)) && !"name" %in% colnames(out)) out$name <- names(x)
    out
}


# The window to draw. Chromosome names are compared without a "chr" prefix, so
# UCSC- and Ensembl-style objects can be combined.
.cxLocusRegion <- function(region, gwas) {
    if (is.null(region)) {
        chrom <- unique(gwas$chrom)
        if (length(chrom) != 1L) {
            stop("'object' must cover one chromosome; use 'region' to choose ",
                "a window.", call. = FALSE)
        }
        return(list(chrom = chrom, start = min(gwas$start),
            end = max(gwas$start)))
    }
    if (is.character(region)) region <- methods::as(region, "GRanges")
    region <- .cxRangeFrame(region, "region")
    if (nrow(region) != 1L) {
        stop("'region' must be a single range.", call. = FALSE)
    }
    as.list(region[c("chrom", "start", "end")])
}


# Rows of a flattened range table that overlap the window.
.cxInRegion <- function(df, win) {
    bare <- function(x) sub("^chr", "", x, ignore.case = TRUE)
    keep <- bare(df$chrom) == bare(win$chrom) &
        df$end >= win$start & df$start <= win$end
    df[keep, , drop = FALSE]
}


# Gene models for the lower track, clipped to the window so a long gene cannot
# stretch the axis past the region asked for.
.cxLocusGenes <- function(genes, exons, gene_id, win) {
    if (is.null(genes)) return(NULL)
    clip <- function(df) {
        df$start <- pmax(df$start, win$start)
        df$end <- pmin(df$end, win$end)
        df
    }
    need <- function(df, what) {
        if (!gene_id %in% colnames(df)) {
            stop("Column ", sQuote(gene_id), " is missing from '", what, "'.",
                call. = FALSE)
        }
    }
    g <- .cxRangeFrame(genes, "genes")
    need(g, "genes")
    g <- clip(.cxInRegion(g, win))
    if (!nrow(g)) return(NULL)
    g$gene <- as.character(g[[gene_id]])
    if (!is.null(exons)) {
        e <- .cxRangeFrame(exons, "exons")
        need(e, "exons")
        e <- clip(.cxInRegion(e, win))
        e <- e[order(e$start), , drop = FALSE]
        g$exons <- lapply(g$gene, function(id) {
            hit <- e[e[[gene_id]] %in% id, c("start", "end"), drop = FALSE]
            if (nrow(hit)) hit else NULL
        })
    }
    g[intersect(c("gene", "start", "end", "strand", "biotype", "exons"),
        colnames(g))]
}


# Recombination rate as pos / rate, from a GRanges or a data frame.
.cxLocusRecomb <- function(recomb, win) {
    if (is.null(recomb)) return(NULL)
    if (methods::is(recomb, "GenomicRanges")) {
        recomb <- .cxInRegion(.cxRangeFrame(recomb, "recomb"), win)
        recomb$pos <- recomb$start
    }
    recomb <- as.data.frame(recomb)
    if (!all(c("pos", "rate") %in% colnames(recomb))) {
        stop("'recomb' needs a position and a 'rate' column.", call. = FALSE)
    }
    keep <- recomb$pos >= win$start & recomb$pos <= win$end
    recomb[keep, c("pos", "rate"), drop = FALSE]
}


#' LocusZoom regional association plot with CanvasXpress
#'
#' Draws an interactive regional association plot from Bioconductor ranges: the
#' association p-values of the variants in a window as a scatter of
#' \eqn{-\log_{10}(p)} against genomic position, over a track of the gene models
#' in the same window. Points can be coloured by linkage disequilibrium with the
#' lead variant and a recombination-rate line can be added on the right-hand
#' axis. The figure is built by [canvasXpress::cx_locus()].
#'
#' @param object Association results, one range per variant: a
#'   [GenomicRanges::GRanges] with the statistics in its metadata columns, or a
#'   `RangedSummarizedExperiment` with them in its `rowRanges`. The start of
#'   each range is used as the variant's position.
#' @param region Window to draw, as a single-range `GRanges` or a string such
#'   as `"chr7:1000000-1400000"`. `NULL` (the default) draws every variant,
#'   which must then lie on one chromosome.
#' @param genes Optional `GRanges` of genes, one range per gene. A `biotype`
#'   metadata column, when present, gives protein-coding genes the first rows.
#' @param exons Optional `GRanges` of exons, matched to `genes` by `gene_id`.
#'   Genes without exons are drawn as a single box.
#' @param recomb Optional recombination rate: a `GRanges` with a `rate` metadata
#'   column, or a data frame with columns `pos` and `rate`.
#' @param p Metadata column holding the raw p-value.
#' @param id Metadata column holding the variant identifier. `NULL` (the
#'   default) uses the names of `object`, or numbers the variants.
#' @param ld Optional metadata column holding the \eqn{r^2} with the lead
#'   variant. When `NULL` the points are coloured by genome-wide significance.
#' @param index Identifier of the lead variant. `NULL` (the default) uses the
#'   smallest p-value in the window.
#' @param gene_id Metadata column of `genes` and `exons` holding the gene name.
#' @param highlight Optional gene names to draw in the highlight colour.
#' @param pcutoff Genome-wide significance threshold, drawn as a dashed line.
#' @param ... Additional arguments passed to [canvasXpress::cx_locus()], which
#'   forwards CanvasXpress configuration (for example `title`).
#'
#' @return A `canvasXpress` htmlwidget.
#'
#' @examples
#' locus <- S4Vectors::metadata(makeDemoSE())$locus
#' cxlocuszoom(locus$gwas, genes = locus$genes, exons = locus$exons,
#'     recomb = locus$recomb, id = "rsid", ld = "r2", highlight = "IL6")
#'
#' @importFrom canvasXpress cx_locus
#' @importFrom GenomicRanges GRanges granges
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors mcols
#' @importFrom SummarizedExperiment rowRanges
#' @export
cxlocuszoom <- function(object, region = NULL, genes = NULL, exons = NULL,
    recomb = NULL, p = "p", id = NULL, ld = NULL, index = NULL,
    gene_id = "gene", highlight = NULL, pcutoff = 5e-08, ...) {
    gwas <- .cxRangeFrame(object, "object")
    if (is.null(id) && "name" %in% colnames(gwas)) id <- "name"
    missing <- setdiff(c(p, id, ld), colnames(gwas))
    if (length(missing)) {
        stop("Columns ", paste(sQuote(missing), collapse = ", "),
            " are missing from the metadata columns.", call. = FALSE)
    }
    win <- .cxLocusRegion(region, gwas)
    gwas <- .cxInRegion(gwas, win)
    if (!any(is.finite(gwas[[p]]))) {
        stop("No variants with a p-value in the region.", call. = FALSE)
    }
    if (is.null(id)) {
        gwas$name <- paste0("variant", seq_len(nrow(gwas)))
        id <- "name"
    }

    canvasXpress::cx_locus(gwas,
        genes = .cxLocusGenes(genes, exons, gene_id, win),
        recomb = .cxLocusRecomb(recomb, win),
        chrom = "chrom", pos = "start", p = p, labs = id, ld = ld,
        index_snp = index, highlight = highlight, pcutoff = pcutoff, ...)
}


# Simulated association locus for [makeDemoSE()]. Every coordinate, variant
# and gene model here is made up. Run under a fixed seed by the caller.
.demoLocus <- function() {
    from <- 1000000
    to   <- 1400000
    lead <- 1205000
    pos  <- sort(c(lead, sample(setdiff(seq(from, to), lead), 399)))
    r2   <- exp(-abs(pos - lead) / 30000) * runif(length(pos), 0.3, 1)
    r2[pos == lead] <- 1
    logp <- 11 * r2 + rexp(length(pos), 2)
    logp[pos == lead] <- 13
    gwas <- GenomicRanges::GRanges("chr7", IRanges::IRanges(pos, width = 1),
        rsid = sprintf("snp%03d", seq_along(pos)), p = 10^(-logp), r2 = r2)

    gene  <- c("GENE1", "IL6", "GENE2", "GENE3")
    start <- c(1030000, 1190000, 1255000, 1330000)
    width <- c(70000, 28000, 45000, 50000)
    strand <- c("+", "+", "-", "+")
    genes <- GenomicRanges::GRanges("chr7",
        IRanges::IRanges(start, width = width), strand = strand, gene = gene,
        biotype = "protein_coding")
    # Five evenly spaced exons per gene.
    offset <- rep(seq(0, 0.9, length.out = 5), times = length(gene))
    exons <- GenomicRanges::GRanges("chr7",
        IRanges::IRanges(round(rep(start, each = 5) +
            offset * rep(width, each = 5)), width = rep(width / 10, each = 5)),
        strand = rep(strand, each = 5), gene = rep(gene, each = 5))

    at <- seq(from, to, by = 4000)
    rate <- 2 + 45 * exp(-((at - 1130000) / 8000)^2) +
        60 * exp(-((at - 1290000) / 7000)^2)
    list(gwas = gwas, genes = genes, exons = exons,
        recomb = data.frame(pos = at, rate = rate))
}

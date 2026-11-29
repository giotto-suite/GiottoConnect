# Tools run their own code in memory; on a GiottoDisk-backed object they read
# the values they need into memory (.tool_expr) and give the same results.

.disk_pair <- function(envir = parent.frame()) {
    withr::local_options(giotto.check_valid = FALSE, giotto.verbose = FALSE,
        giotto.no_python_warn = TRUE, giotto.cite = FALSE, .local_envir = envir)
    set.seed(3)
    n <- 150L
    x <- runif(n, 0, 10); y <- runif(n, 0, 10)
    m <- rbind(t(matrix(rpois(n * 8, 2), n)),
        rpois(n, 1 + 4 * (x < 5)), rpois(n, 1 + 4 * (y < 4)))
    dimnames(m) <- list(paste0("g", seq_len(nrow(m))), paste0("c", seq_len(n)))
    locs <- data.frame(sdimx = x, sdimy = y, cell_ID = colnames(m))
    mk <- function(backend = NULL) {
        g <- GiottoClass::createGiottoObject(expression = m,
            spatial_locs = locs, backend = backend, verbose = FALSE)
        Giotto::normalizeGiotto(g, scale_feats = FALSE, scale_cells = FALSE,
            verbose = FALSE)
    }
    list(mem = mk(),
        disk = mk(file.path(withr::local_tempdir(.local_envir = envir), "p")))
}

test_that(".tool_expr reads a disk-backed matrix into memory", {
    skip_if_not_installed("GiottoDisk")
    skip_if_not_installed("Giotto")
    o <- .disk_pair()
    expect_true(inherits(GiottoClass::getExpression(o$disk, values = "raw",
        output = "exprObj")[], "dataStore"))
    a <- .tool_expr(o$mem, "cell", "rna", "raw")
    b <- .tool_expr(o$disk, "cell", "rna", "raw", feats = c("g9", "g10"))
    expect_true(inherits(b, "dgCMatrix"))
    expect_equal(as.matrix(b), as.matrix(a[c("g9", "g10"), colnames(b)]))
})

test_that("SPARK-X and nnSVG give the same results on a disk-backed object", {
    skip_if_not_installed("GiottoDisk")
    skip_if_not_installed("Giotto")
    o <- .disk_pair()
    if (requireNamespace("SPARK", quietly = TRUE)) {
        res <- lapply(o, function(g) GiottoClass::fDataDT(
            runSparkX(g, expression_values = "raw", verbose = FALSE)))
        expect_equal(res$disk$sparkx_pval[match(res$mem$feat_ID,
            res$disk$feat_ID)], res$mem$sparkx_pval, tolerance = 1e-10)
    }
    if (requireNamespace("nnSVG", quietly = TRUE)) {
        res <- lapply(o, function(g) GiottoClass::fDataDT(
            runNnSVG(g, feats_to_use = c("g9", "g10"), verbose = FALSE)))
        expect_equal(res$disk$nnSVG_LR_stat[match(res$mem$feat_ID,
            res$disk$feat_ID)], res$mem$nnSVG_LR_stat, tolerance = 1e-6)
    }
})

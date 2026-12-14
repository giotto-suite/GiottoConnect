# MISTy connection. The offline tests cover the param and the citation; the
# mistyR runs are opt-in (GIOTTOCONNECT_TOOL_TESTS).

# cells in a square with three planted dependences:
#   jx = sum of `a` over the neighbours within 15 (juxtaview)
#   px = gaussian (l = 20) sum of `b` over the other cells (paraview)
#   inn = `cc` of the same cell (intraview)
.misty_sim <- function(n = 300L, side = 190, seed = 11L) {
    GiottoUtils::local_seed(seed)
    xy <- matrix(stats::runif(2L * n, 0, side), n, 2L)
    ids <- sprintf("cell_%03d", seq_len(n))
    d <- as.matrix(stats::dist(xy))
    a <- stats::rnorm(n); b <- stats::rnorm(n)
    cc <- stats::rnorm(n); dd <- stats::rnorm(n)
    nb <- (d <= 15) * 1
    diag(nb) <- 0
    wp <- exp(-d^2 / 20^2)
    diag(wp) <- 0
    m <- rbind(a = a, b = b, cc = cc, dd = dd,
        jx = drop(nb %*% a) + stats::rnorm(n, sd = 0.3),
        px = drop(wp %*% b) + stats::rnorm(n, sd = 0.3),
        inn = cc + stats::rnorm(n, sd = 0.2))
    colnames(m) <- ids
    list(x = m, xy = xy, ids = ids,
        label = c("t1", "t2", "t3")[1L + (xy[, 1L] > side / 2) +
            (xy[, 2L] > side / 2)],
        half = ifelse(xy[, 1L] > side / 2, "right", "left"))
}

.misty_gobject <- function(s) {
    g <- createGiottoObject(
        expression = list(cell = list(prot = list(normalized = s$x))),
        expression_feat = "prot",
        spatial_locs = data.table::data.table(sdimx = s$xy[, 1L],
            sdimy = s$xy[, 2L], cell_ID = s$ids),
        verbose = FALSE)
    addCellMetadata(g, spat_unit = "cell", feat_type = "prot",
        new_metadata = data.table::data.table(cell_ID = s$ids,
            label = s$label, half = s$half),
        by_column = TRUE, column_cell_ID = "cell_ID")
}

.misty_r2 <- function(res, target, measure) {
    s <- res$improvements.stats
    s$mean[s$target == target & s$measure == measure]
}

.skip_misty <- function() {
    skip_if(Sys.getenv("GIOTTOCONNECT_TOOL_TESTS") == "",
        "set GIOTTOCONNECT_TOOL_TESTS to run external tools")
    skip_if_not_installed("mistyR")
}

test_that("mistyParam stores MISTy's options and checks them", {
    p <- mistyParam(juxta_radius = 10, para_l = c(10, 30),
        para_family = "exponential", model = "linear")
    expect_s4_class(p, "analyzeParam")
    expect_identical(p$juxta_radius, 10)
    expect_identical(p$para_l, c(10, 30))
    expect_identical(p$para_family, "exponential")
    expect_identical(p$model, "linear")
    expect_identical(mistyParam()$model, "random_forest")
    expect_identical(mistyParam()$cv_folds, 10L)
    expect_null(mistyParam(juxta_radius = NULL, para_l = NULL)$para_l)
    expect_error(mistyParam(para_l = c(10, 0)), "> 0")
    expect_error(mistyParam(coord_scale = 0), "> 0")
    expect_error(mistyParam(model = "svm"))
    expect_error(mistyParam(cv_folds = 1L))
})

test_that("mistyParam declares the MISTy paper", {
    cit <- methodCitation(mistyParam())
    expect_s3_class(cit, "bibentry")
    expect_identical(unlist(cit$doi), "10.1186/s13059-022-02663-5")
    old <- options(giotto.cite = FALSE)
    on.exit(options(old))
    g <- GiottoClass::update_giotto_params(giotto(), description = "_misty",
        attachments = list(param = mistyParam()), toplevel = 1)
    expect_match(objCitations(g), "Tanevski")
})

test_that("one model is limited to 20,000 cells", {
    skip_if_not_installed("mistyR")
    x <- matrix(stats::rnorm(2L * 20001L), 2L,
        dimnames = list(c("f1", "f2"), NULL))
    expect_error(analyzeData(x, mistyParam(),
        spatial_locs = matrix(stats::runif(2L * 20001L), ncol = 2L)),
        "20,000 cells")
})

test_that("a whole-transcriptome panel needs a feature selection", {
    ids <- sprintf("c%02d", 1:20)
    m <- matrix(1, 10001L, 20L,
        dimnames = list(sprintf("g%05d", seq_len(10001L)), ids))
    g <- createGiottoObject(
        expression = list(cell = list(rna = list(normalized = m))),
        spatial_locs = data.table::data.table(sdimx = seq_len(20),
            sdimy = rev(seq_len(20)), cell_ID = ids),
        verbose = FALSE)
    expect_error(runMisty(g), "10,001 features")
})

test_that("the planted dependences go to their views", {
    .skip_misty()
    s <- .misty_sim()
    res <- analyzeData(s$x, mistyParam(), spatial_locs = s$xy,
        targets = c("jx", "px", "inn"))
    expect_gt(.misty_r2(res, "jx", "gain.R2"), 40)
    expect_gt(.misty_r2(res, "px", "gain.R2"), 40)
    expect_gt(.misty_r2(res, "inn", "intra.R2"), 80)
    expect_lt(.misty_r2(res, "inn", "gain.R2"), 5)
    cs <- res$contributions.stats
    top <- function(tg) {
        v <- cs[cs$target == tg & cs$view != "intercept", ]
        v$view[which.max(v$mean)]
    }
    expect_identical(top("jx"), "juxta.15")
    expect_identical(top("px"), "para.20")
    expect_identical(top("inn"), "intra")
})

test_that("results equal mistyR run directly, names come back", {
    .skip_misty()
    s <- .misty_sim()
    x <- s$x
    rownames(x)[c(1L, 5L)] <- c("a-1", "jx (A)")
    res <- analyzeData(x, mistyParam(model = "linear"), spatial_locs = s$xy,
        targets = c("jx (A)", "px"))
    expect_setequal(unique(res$improvements.stats$target), c("jx (A)", "px"))
    expect_true("a-1" %in% res$importances.aggregated$Predictor)
    expect_identical(unique(res$improvements$sample), "misty")

    X <- as.data.frame(t(s$x))
    pos <- as.data.frame(s$xy)
    dir <- withr::local_tempdir()
    views <- mistyR::create_initial_view(X)
    views <- mistyR::add_juxtaview(views, pos, neighbor.thr = 15,
        verbose = FALSE)
    views <- mistyR::add_paraview(views, pos, l = 20, verbose = FALSE)
    suppressMessages(mistyR::run_misty(views, results.folder = dir,
        seed = 42, target.subset = c("jx", "px"),
        model.function = linear_model))
    direct <- suppressMessages(mistyR::collect_results(dir))
    ord <- function(d) d[order(d$target, d$measure), ]
    a <- ord(res$improvements.stats)
    a$target[a$target == "jx (A)"] <- "jx"
    expect_equal(ord(a)$mean, ord(direct$improvements.stats)$mean)
})

test_that("composition views and per-sample models", {
    .skip_misty()
    s <- .misty_sim()
    res <- analyzeData(s$x, mistyParam(model = "linear", min_cells = 100L),
        spatial_locs = s$xy, targets = c("jx", "px"),
        composition = s$label, samples = s$half)
    expect_true(all(c("juxta.composition.15", "para.composition.20") %in%
        res$contributions.stats$view))
    expect_setequal(unique(res$improvements$sample), c("left", "right"))
    expect_true(all(c("t1", "t2", "t3") %in%
        res$importances.aggregated$Predictor))
    small <- analyzeData(s$x, mistyParam(model = "linear", min_cells = 100L),
        spatial_locs = s$xy, targets = "jx",
        samples = ifelse(seq_along(s$half) <= 20L, "tiny", s$half))
    expect_false("tiny" %in% small$improvements$sample)
})

test_that("a feature constant within a sample is left out there", {
    .skip_misty()
    s <- .misty_sim()
    s$x["dd", s$half == "left"] <- 1
    res <- analyzeData(s$x, mistyParam(model = "linear", min_cells = 100L),
        spatial_locs = s$xy, targets = c("jx", "dd"), samples = s$half)
    imp <- res$improvements
    expect_false(any(imp$target == "dd" & imp$sample == "left"))
    expect_true(any(imp$target == "dd" & imp$sample == "right"))
})

test_that("runMisty stores the R2 and follows the integration rules", {
    .skip_misty()
    old <- options(giotto.cite = FALSE)
    on.exit(options(old))
    g <- .misty_gobject(.misty_sim())
    g2 <- runMisty(g, feat_type = "prot", targets = c("jx", "px"),
        feats_to_use = c("a", "b", "jx", "px"), model = "linear")
    fm <- fDataDT(g2, feat_type = "prot")
    expect_true(all(c("misty_intra_R2", "misty_multi_R2", "misty_gain_R2") %in%
        names(fm)))
    expect_gt(fm$misty_gain_R2[fm$feat_ID == "px"], 40)
    expect_true(all(is.na(fm$misty_gain_R2[!fm$feat_ID %in% c("jx", "px")])))
    expect_giotto_method(g, g2, slots = "feat_metadata",
        param_class = "mistyParam", fn = "runMisty", package = "GiottoConnect")

    res <- runMisty(g, feat_type = "prot", targets = c("jx", "px"),
        feats_to_use = c("a", "b", "jx", "px"), model = "linear",
        return_gobject = FALSE)
    expect_equal(.misty_r2(res, "px", "gain.R2"),
        fm$misty_gain_R2[fm$feat_ID == "px"])
    expect_giotto_method(g, g, slots = "none", result = res,
        param_class = "mistyParam", fn = "runMisty", package = "GiottoConnect")
    expect_error(runMisty(g, feat_type = "prot", targets = "jx",
        feats_to_use = "a"), "must include the targets")
})

test_that("a mistyParam can be given instead of the settings", {
    .skip_misty()
    old <- options(giotto.cite = FALSE)
    on.exit(options(old))
    g <- .misty_gobject(.misty_sim())
    base <- list(feat_type = "prot", targets = c("jx", "px"),
        feats_to_use = c("a", "b", "jx", "px"), return_gobject = FALSE)
    p <- mistyParam(model = "linear", para_l = 30)
    by_args <- do.call(runMisty, c(list(g, model = "linear", para_l = 30),
        base))
    expect_equal(do.call(runMisty, c(list(g, param = p), base)), by_args)
    expect_warning(do.call(runMisty, c(list(g, param = p, num_trees = 5L),
        base)), "num_trees")
})

test_that("runMisty gives the same results on a disk-backed object", {
    .skip_misty()
    skip_if_not_installed("GiottoDisk")
    withr::local_options(giotto.check_valid = FALSE, giotto.verbose = FALSE,
        giotto.cite = FALSE)
    s <- .misty_sim(n = 250L)
    locs <- data.frame(sdimx = s$xy[, 1L], sdimy = s$xy[, 2L],
        cell_ID = s$ids)
    mk <- function(backend = NULL) {
        createGiottoObject(expression = list(normalized = s$x),
            spatial_locs = locs, backend = backend, verbose = FALSE)
    }
    mem <- mk()
    disk <- mk(file.path(withr::local_tempdir(), "p"))
    expect_true(inherits(GiottoClass::getExpression(disk,
        values = "normalized", output = "exprObj")[], "dataStore"))
    run <- function(g) {
        runMisty(g, targets = c("jx", "px"),
            feats_to_use = c("a", "b", "jx", "px"), model = "linear",
            return_gobject = FALSE)
    }
    expect_equal(run(disk)$improvements.stats, run(mem)$improvements.stats)
})

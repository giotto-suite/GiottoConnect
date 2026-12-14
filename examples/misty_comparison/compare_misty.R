# runMisty() (mistyR) against mistyR run directly and against the native
# Giotto::runMultiviewModel(), on a simulation with planted dependences and on
# the GiottoData visium mini. Needs mistyR, GiottoData and a Giotto with
# runMultiviewModel(). Writes results/misty_comparison.csv.
#   Rscript examples/misty_comparison/compare_misty.R
options(giotto.use_conda = FALSE, giotto.has_conda = FALSE,
    giotto.no_python_warn = TRUE, giotto.cite = FALSE)
suppressPackageStartupMessages({
    library(GiottoConnect)
    library(Giotto)
})
out_dir <- file.path("examples", "misty_comparison", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# max |difference| of every numeric column, rows matched on the labels
compare <- function(r1, r2, data, run) {
    rows <- lapply(c("improvements.stats", "contributions.stats",
        "importances.aggregated"), function(tab) {
        a <- data.table::as.data.table(r1[[tab]])
        b <- data.table::as.data.table(r2[[tab]])
        keys <- intersect(c("view", "Predictor", "Target", "target",
            "measure"), names(a))
        m <- merge(a, b, by = keys, suffixes = c(".1", ".2"))
        num <- intersect(c("mean", "p.mean", "Importance"), names(a))
        x1 <- lapply(num, function(v) m[[paste0(v, ".1")]])
        x2 <- lapply(num, function(v) m[[paste0(v, ".2")]])
        data.table::data.table(data = data, comparison = run, table = tab,
            rows = nrow(a), matched = nrow(m), column = num,
            na_mismatch = mapply(function(p, q) sum(is.na(p) != is.na(q)),
                x1, x2),
            max_abs_diff = mapply(function(p, q) max(abs(p - q), na.rm = TRUE),
                x1, x2))
    })
    data.table::rbindlist(rows)
}
timed <- function(expr) {
    t0 <- Sys.time()
    res <- suppressWarnings(expr)
    attr(res, "seconds") <- as.numeric(difftime(Sys.time(), t0,
        units = "secs"))
    res
}

# 400 cells: jx = juxta sum of a, px = gaussian para sum of b, inn = cc
set.seed(11)
n <- 400L
xy <- matrix(stats::runif(2L * n, 0, 220), n, 2L)
ids <- sprintf("cell_%03d", seq_len(n))
d <- as.matrix(stats::dist(xy))
a <- stats::rnorm(n); b <- stats::rnorm(n)
cc <- stats::rnorm(n); dd <- stats::rnorm(n)
nb <- (d <= 15) * 1; diag(nb) <- 0
wp <- exp(-d^2 / 20^2); diag(wp) <- 0
m <- rbind(a = a, b = b, cc = cc, dd = dd,
    jx = drop(nb %*% a) + stats::rnorm(n, sd = 0.3),
    px = drop(wp %*% b) + stats::rnorm(n, sd = 0.3),
    inn = cc + stats::rnorm(n, sd = 0.2))
colnames(m) <- ids
sim <- createGiottoObject(
    expression = list(cell = list(prot = list(normalized = m))),
    expression_feat = "prot",
    spatial_locs = data.table::data.table(sdimx = xy[, 1L], sdimy = xy[, 2L],
        cell_ID = ids), verbose = FALSE)

direct <- function(model) {
    X <- as.data.frame(t(m))
    pos <- as.data.frame(xy)
    views <- mistyR::create_initial_view(X)
    views <- mistyR::add_juxtaview(views, pos, neighbor.thr = 15,
        verbose = FALSE)
    views <- mistyR::add_paraview(views, pos, l = 20, verbose = FALSE)
    dir <- tempfile()
    suppressWarnings(suppressMessages(eval(bquote(mistyR::run_misty(views,
        results.folder = dir, seed = 42, model.function = .(as.name(model)))))))
    suppressMessages(mistyR::collect_results(dir))
}

res <- list()
timing <- list()
for (model in c("random_forest", "linear")) {
    conn <- timed(runMisty(sim, feat_type = "prot", model = model,
        return_gobject = FALSE))
    nat <- timed(runMultiviewModel(sim, feat_type = "prot", model = model,
        return_gobject = FALSE, verbose = FALSE))
    nat_exact <- runMultiviewModel(sim, feat_type = "prot", model = model,
        para_cutoff = 1e6, return_gobject = FALSE, verbose = FALSE)
    by_hand <- direct(paste0(model, "_model"))
    res[[length(res) + 1L]] <- compare(conn, by_hand, "simulation",
        paste(model, "runMisty vs mistyR directly"))
    res[[length(res) + 1L]] <- compare(conn, nat, "simulation",
        paste(model, "runMisty vs runMultiviewModel"))
    res[[length(res) + 1L]] <- compare(conn, nat_exact, "simulation",
        paste(model, "runMisty vs runMultiviewModel, untruncated paraview"))
    timing[[model]] <- data.table::data.table(data = "simulation",
        model = model, runMisty_s = attr(conn, "seconds"),
        runMultiviewModel_s = attr(nat, "seconds"))
}

# control: mistyR's own random forest when its views change by 1 in 1e14
X <- as.data.frame(t(m))
views <- GiottoConnect:::.misty_mistyr_views(X, as.data.frame(xy), NULL,
    mistyParam())
jit <- views
for (nm in c("juxtaview.15", "paraview.20")) {
    v <- jit[[nm]]$data
    jit[[nm]]$data <- v * (1 + 1e-14 * matrix(stats::rnorm(prod(dim(v))),
        nrow(v)))
}
run_views <- function(v) {
    dir <- tempfile()
    suppressWarnings(suppressMessages(mistyR::run_misty(v,
        results.folder = dir, seed = 42)))
    suppressMessages(mistyR::collect_results(dir))
}
res[[length(res) + 1L]] <- compare(run_views(views), run_views(jit),
    "simulation", "random_forest mistyR vs mistyR on views x (1 + 1e-14)")

# visium mini: 10 HVF, coordinates in pixels (spots about 137 px apart)
vis <- GiottoData::loadGiottoMini("visium")
fm <- fDataDT(vis)
feats <- head(fm$feat_ID[fm$hvf == "yes"], 10L)
for (model in c("random_forest", "linear")) {
    args <- list(vis, targets = feats, juxta_radius = 150, para_l = 300,
        model = model, return_gobject = FALSE)
    conn <- timed(do.call(runMisty, args))
    nat <- timed(runMultiviewModel(vis, targets = feats, juxta_radius = 150,
        para_l = 300, model = model, para_cutoff = 1e6,
        return_gobject = FALSE, verbose = FALSE))
    res[[length(res) + 1L]] <- compare(conn, nat, "visium mini (624 spots)",
        paste(model, "runMisty vs runMultiviewModel, untruncated paraview"))
    timing[[paste0("vis_", model)]] <- data.table::data.table(
        data = "visium mini (624 spots)", model = model,
        runMisty_s = attr(conn, "seconds"),
        runMultiviewModel_s = attr(nat, "seconds"))
}

tab <- data.table::rbindlist(res)
tab$max_abs_diff <- signif(tab$max_abs_diff, 3)
print(tab, nrows = 200)
data.table::fwrite(tab, file.path(out_dir, "misty_comparison.csv"))
tm <- data.table::rbindlist(timing)
print(tm)
data.table::fwrite(tm, file.path(out_dir, "misty_timing.csv"))
cat("mistyR", as.character(utils::packageVersion("mistyR")), "| Giotto",
    as.character(utils::packageVersion("Giotto")), "| GiottoConnect",
    as.character(utils::packageVersion("GiottoConnect")), "\n")

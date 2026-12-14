# MISTy (Tanevski et al. 2022, Genome Biology) connection: runs the
# Bioconductor package mistyR on a giotto object (adr/0008 in GiottoClass).
# The same models are fitted natively by Giotto::runMultiviewModel(); both are
# analyzeData() verbs with the same defaults, so they can be compared on equal
# terms.

#' @title MISTy parameters
#' @name mistyParam
#' @description
#' Parameters for [GiottoClass::analyzeData()] that run MISTy (Tanevski et al.
#' 2022) through the Bioconductor package \pkg{mistyR}. For each target
#' feature, one model predicts it from the other features of the same cell
#' (intraview), one from their sum over the cell's neighbours within
#' `juxta_radius` (juxtaview, `mistyR::add_juxtaview()`) and one from their
#' distance-weighted sum over the tissue around it (paraview,
#' `mistyR::add_paraview()`); a meta-model combines them
#' (`mistyR::run_misty()`, then `mistyR::collect_results()`). \pkg{mistyR} is
#' a Bioconductor package, install it with `BiocManager::install("mistyR")`.
#'
#' The p-values of \pkg{mistyR}'s meta-model (`ridge::pvals()`) form a
#' cells x cells matrix and its paraview sums over all pairs of cells, so one
#' model is limited to 20,000 cells. Fit larger data per sample (`sample_by`
#' in [runMisty()]) or with the native `Giotto::runMultiviewModel()`, which
#' runs on whole slides.
#'
#' **If you use it, please cite the original paper** (see References).
#' @param juxta_radius numeric or `NULL`. Juxtaview: neighbours in the
#'   Delaunay triangulation no farther than this distance (mistyR's
#'   `neighbor.thr`). `NULL` leaves the juxtaview out.
#' @param para_l numeric (one or more) or `NULL`. Paraview: length scale of
#'   the distance weights (mistyR's `l`), one paraview per value. `NULL`
#'   leaves the paraview out.
#' @param para_family kernel of the paraview weights: `"gaussian"`,
#'   `"exponential"`, `"linear"` or `"constant"`
#' @param para_zoi numeric. Zone of indifference: cells closer than this get
#'   weight 0 in the paraview (mistyR's `zoi`).
#' @param coord_scale numeric > 0. Factor that converts the spatial
#'   coordinates to the units of `juxta_radius`, `para_l` and `para_zoi`
#'   (e.g. 0.12028 for CosMx pixels to um).
#' @param model view model: `"random_forest"` (mistyR's
#'   `random_forest_model`, ranger) or `"linear"` (`linear_model`)
#' @param bypass_intra logical. Leave the intraview out of the meta-model
#'   (mistyR's `bypass.intra`).
#' @param cv_folds integer, cross-validation folds of the meta-model (and of
#'   the linear view models)
#' @param num_trees integer, trees of each random forest
#' @param min_cells integer. With samples, samples with fewer cells are left
#'   out.
#' @param seed integer, seed of the models and the folds (mistyR's `seed`)
#' @returns A `mistyParam` object.
#' @references Tanevski J, Ramirez Flores RO, Gabor A, Schapiro D,
#'   Saez-Rodriguez J. Explainable multiview framework for dissecting spatial
#'   relationships from highly multiplexed data. *Genome Biology* 23, 97
#'   (2022). \doi{10.1186/s13059-022-02663-5}
#' @seealso [runMisty()], `Giotto::runMultiviewModel()`
#' @examples
#' p <- mistyParam(juxta_radius = 15, para_l = 20)
#' p$para_l
#' @md
#' @export
mistyParam <- function(juxta_radius = 15, para_l = 20,
    para_family = c("gaussian", "exponential", "linear", "constant"),
    para_zoi = 0, coord_scale = 1, model = c("random_forest", "linear"),
    bypass_intra = FALSE, cv_folds = 10L, num_trees = 100L, min_cells = 200L,
    seed = 42L) {
    checkmate::assert_number(juxta_radius, lower = 0, null.ok = TRUE)
    checkmate::assert_numeric(para_l, lower = 0, any.missing = FALSE,
        min.len = 1L, null.ok = TRUE)
    if (!is.null(para_l) && any(para_l <= 0)) {
        stop("[mistyParam] `para_l` must be > 0", call. = FALSE)
    }
    para_family <- match.arg(para_family)
    checkmate::assert_number(para_zoi, lower = 0)
    checkmate::assert_number(coord_scale, lower = 0)
    if (coord_scale <= 0) {
        stop("[mistyParam] `coord_scale` must be > 0", call. = FALSE)
    }
    model <- match.arg(model)
    checkmate::assert_flag(bypass_intra)
    checkmate::assert_int(cv_folds, lower = 2L)
    checkmate::assert_count(num_trees, positive = TRUE)
    checkmate::assert_count(min_cells)
    checkmate::assert_int(seed)
    p <- methods::new("mistyParam")
    p$juxta_radius <- juxta_radius
    p$para_l <- para_l
    p$para_family <- para_family
    p$para_zoi <- para_zoi
    p$coord_scale <- coord_scale
    p$model <- model
    p$bypass_intra <- bypass_intra
    p$cv_folds <- as.integer(cv_folds)
    p$num_trees <- as.integer(num_trees)
    p$min_cells <- as.integer(min_cells)
    p$seed <- as.integer(seed)
    p
}

#' @rdname mistyParam
#' @exportClass mistyParam
setClass("mistyParam", contains = "analyzeParam")

# the paper, shown once per session and listed by objCitations()
setMethod("methodCitation", signature("mistyParam"), function(x, ...) {
    .cite_article(
        author = c(utils::person("Jovan", "Tanevski"),
            utils::person(c("Ricardo", "Omar"), "Ramirez Flores"),
            utils::person("Attila", "Gabor"),
            utils::person("Denis", "Schapiro"),
            utils::person("Julio", "Saez-Rodriguez")),
        title = paste("Explainable multiview framework for dissecting",
            "spatial relationships from highly multiplexed data"),
        journal = "Genome Biology", year = 2022, volume = 23, pages = "97",
        doi = "10.1186/s13059-022-02663-5"
    )
})

#' @rdname mistyParam
#' @param x expression matrix, features x cells: the targets and the
#'   features of the intra-, juxta- and paraview
#' @param param a `mistyParam`
#' @param spatial_locs two-column matrix of coordinates, rows in the column
#'   order of `x`
#' @param targets features of `x` to model; `NULL` models all
#' @param composition `NULL` or one label per cell (e.g. cell types): adds
#'   the counts of each label among the neighbours as a juxtaview and a
#'   paraview (`juxta.composition.<radius>`, `para.composition.<l>`)
#' @param samples `NULL` or one label per cell: one model per sample, each
#'   with views built from its own cells, as running mistyR on each sample
#' @param results_folder `NULL` or a folder for mistyR's result files (one
#'   subfolder per sample); `NULL` writes them to a temporary folder that is
#'   removed
#' @param name the `sample` of a model fitted on all cells in the result
#'   tables, unless `results_folder` is given
#' @param verbose be verbose (mistyR's messages)
#' @details `analyzeData(x, param, spatial_locs = )` returns the list
#'   `mistyR::collect_results()` returns: data.frames `improvements`,
#'   `contributions`, `importances`, `improvements.stats`,
#'   `contributions.stats` and `importances.aggregated`, with the feature
#'   and label names of the input (mistyR needs syntactic names, so they are
#'   passed to it as `make.names()` and renamed back). Its `sample` column is
#'   the sample label; for a model on all cells, the absolute path of
#'   `results_folder`, or `name`. A feature that is constant within a sample
#'   is left out of that sample's model (mistyR stops on it).
#' @export
setMethod("analyzeData", signature(x = "allMatrix", param = "mistyParam"),
    function(x, param, spatial_locs, targets = NULL, composition = NULL,
        samples = NULL, results_folder = NULL, name = "misty",
        verbose = NULL, ...) {
        package_check("mistyR", repository = "Bioc")
        fn <- "[mistyParam]"
        n <- ncol(x)
        spatial_locs <- as.matrix(spatial_locs)[, 1:2, drop = FALSE]
        if (nrow(spatial_locs) != n) {
            stop(fn, " `spatial_locs` needs one row per column of `x`",
                call. = FALSE)
        }
        checkmate::assert_character(targets, null.ok = TRUE)
        checkmate::assert_vector(composition, len = n, null.ok = TRUE)
        checkmate::assert_vector(samples, len = n, null.ok = TRUE)
        checkmate::assert_string(results_folder, null.ok = TRUE)
        checkmate::assert_string(name)
        if (is.null(rownames(x))) {
            rownames(x) <- paste0("feat_", seq_len(nrow(x)))
        }
        targets <- targets %null% rownames(x)
        miss <- setdiff(targets, rownames(x))
        if (length(miss)) {
            stop(fn, " targets not among the rows of `x`: ",
                paste(miss, collapse = ", "), call. = FALSE)
        }

        # mistyR builds `target ~ .` formulas: syntactic names in, ours out
        feat_names <- stats::setNames(rownames(x),
            make.names(rownames(x), unique = TRUE))
        X <- as.data.frame(t(as.matrix(x)))
        colnames(X) <- names(feat_names)
        comp <- comp_names <- NULL
        if (!is.null(composition)) {
            f <- factor(composition)
            comp_names <- stats::setNames(levels(f),
                make.names(levels(f), unique = TRUE))
            comp <- as.data.frame(lapply(levels(f), function(l) {
                as.numeric(f == l)
            }))
            colnames(comp) <- names(comp_names)
        }
        pos <- as.data.frame(spatial_locs * param$coord_scale)
        tg <- names(feat_names)[match(targets, feat_names)]

        folder <- results_folder %null% tempfile("misty_")
        if (is.null(results_folder)) {
            on.exit(unlink(folder, recursive = TRUE), add = TRUE)
        }
        if (is.null(samples)) {
            groups <- list(seq_len(n))
            dirs <- folder
            whole <- if (is.null(results_folder)) {
                name
            } else {
                normalizePath(folder, mustWork = FALSE)
            }
            sample_of <- stats::setNames(whole, "")
        } else {
            groups <- split(seq_len(n), as.character(samples))
            dirs <- file.path(folder, make.names(names(groups), unique = TRUE))
            sample_of <- stats::setNames(names(groups), dirs)
        }
        if (!is.null(samples)) {
            small <- lengths(groups) < param$min_cells
            if (any(small)) {
                vmsg(.v = verbose, fn, sum(small), "samples with fewer than",
                    param$min_cells, "cells are left out")
                groups <- groups[!small]
                dirs <- dirs[!small]
            }
            if (!length(groups)) {
                stop(fn, " no sample has `min_cells` cells", call. = FALSE)
            }
        }
        big <- lengths(groups) > 20000L
        if (any(big)) {
            stop(fn, " mistyR fits up to 20,000 cells per model (its ",
                "p-values form a cells x cells matrix); ",
                max(lengths(groups)), " given. ",
                "Fit per sample, or use Giotto::runMultiviewModel().",
                call. = FALSE)
        }

        quiet <- if (isTRUE(verbose)) identity else suppressMessages
        for (s in seq_along(groups)) {
            idx <- groups[[s]]
            Xs <- X[idx, , drop = FALSE]
            keep <- vapply(Xs, function(v) stats::sd(v) > 0, logical(1))
            if (any(!keep)) {
                vmsg(.v = verbose, fn, sum(!keep), "constant features left",
                    "out", if (!is.null(samples)) paste("in", names(groups)[s]))
                Xs <- Xs[, keep, drop = FALSE]
            }
            tgs <- intersect(tg, colnames(Xs))
            if (!length(tgs)) next
            views <- .misty_mistyr_views(Xs, pos[idx, , drop = FALSE],
                if (!is.null(comp)) comp[idx, , drop = FALSE], param)
            quiet(.misty_mistyr_run(views, dirs[s], tgs, param))
        }
        done <- dirs[file.exists(file.path(dirs, "performance.txt"))]
        if (!length(done)) stop(fn, " no model was fitted", call. = FALSE)
        res <- quiet(mistyR::collect_results(done))
        .misty_mistyr_rename(res, feat_names, comp_names, sample_of)
    }
)

# mistyR's own views: intra, juxta, para, and the composition's juxta and para
.misty_mistyr_views <- function(X, pos, comp, p) {
    add_nbr <- function(v) {
        if (!is.null(p$juxta_radius)) {
            v <- mistyR::add_juxtaview(v, pos, neighbor.thr = p$juxta_radius,
                verbose = FALSE)
        }
        for (l in p$para_l) {
            v <- mistyR::add_paraview(v, pos, l = l, zoi = p$para_zoi,
                family = p$para_family, verbose = FALSE)
        }
        v
    }
    views <- add_nbr(mistyR::create_initial_view(X))
    if (!is.null(comp)) {
        cv <- add_nbr(mistyR::create_initial_view(comp))
        for (nm in setdiff(names(cv), c("intraview", "misty.uniqueid"))) {
            kind <- sub("view\\..*$", "", nm)
            r <- sub("^[a-z]+view\\.", "", nm)
            views <- mistyR::add_views(views, mistyR::create_view(
                paste0(kind, "view.composition.", r), cv[[nm]]$data,
                paste0(kind, ".composition.", r)))
        }
    }
    views
}

# run_misty() reads the model's name from its argument, so pass a symbol
.misty_mistyr_run <- function(views, folder, targets, p) {
    args <- list(views, results.folder = folder, seed = p$seed,
        target.subset = targets, bypass.intra = p$bypass_intra,
        cv.folds = p$cv_folds)
    if (p$model == "random_forest") {
        args$model.function <- quote(random_forest_model)
        args$num.trees <- p$num_trees
    } else {
        args$model.function <- quote(linear_model)
        args$k <- p$cv_folds
    }
    eval(as.call(c(quote(mistyR::run_misty), args)))
}

# back to the input's feature, label and sample names
.misty_mistyr_rename <- function(res, feats, comps, samples) {
    lookup <- function(v, tab) {
        out <- unname(tab[v])
        ifelse(is.na(out), v, out)
    }
    for (nm in names(res)) {
        d <- res[[nm]]
        if ("sample" %in% names(d)) {
            key <- normalizePath(d$sample, mustWork = FALSE)
            s <- samples[match(key, normalizePath(names(samples),
                mustWork = FALSE))]
            if (length(samples) == 1L && !nzchar(names(samples))) {
                s <- rep(unname(samples), nrow(d))
            }
            d$sample <- ifelse(is.na(s), d$sample, s)
        }
        for (col in intersect(c("target", "Target"), names(d))) {
            d[[col]] <- lookup(d[[col]], feats)
        }
        if ("Predictor" %in% names(d)) {
            is_comp <- grepl("composition", d$view, fixed = TRUE)
            d$Predictor <- ifelse(is_comp & !is.null(comps),
                lookup(d$Predictor, comps %null% character()),
                lookup(d$Predictor, feats))
        }
        res[[nm]] <- d
    }
    res
}

#' @title Run MISTy multiview models
#' @name runMisty
#' @description
#' Runs MISTy (Tanevski et al. 2022) through the Bioconductor package
#' \pkg{mistyR} (see [mistyParam()]) on a feature type of a giotto object.
#' For each target feature it measures how much of its variation is
#' explained by the other features of the same cell, by its direct
#' neighbours (juxtaview) and by the tissue around it (paraview), and
#' optionally by the cell-type composition of both. The R2 of each target
#' (intraview alone, all views, and the gain of the views around the cell)
#' is stored in the feature metadata, or mistyR's result tables are returned.
#'
#' The defaults and the result tables are those of the native
#' `Giotto::runMultiviewModel()`, so the two can be compared directly. The
#' differences: here mistyR builds its own views (the paraview sums over all
#' cells), each sample's views come from its own cells (the native function
#' builds them from the whole slide), and one model is limited to 20,000
#' cells (see [mistyParam()]).
#'
#' There is no `spatial_network_name`: mistyR builds its own neighbourhoods
#' (a Delaunay triangulation cut at `juxta_radius`, and a paraview over all
#' cells) and takes no network. To model on a stored Giotto network, use
#' `Giotto::runMultiviewModel(juxta_network =, para_network =)`.
#'
#' **If you use it, please cite the original paper** (see References).
#' @param gobject giotto object
#' @param spat_unit,feat_type spatial unit and feature type
#' @param expression_values expression values to model
#' @param targets features to model. `NULL` (default): all of
#'   `feats_to_use`, or all features when both are `NULL` and there are at
#'   most 10,000 (a targeted panel); a whole-transcriptome panel needs a
#'   selection, e.g. the highly variable genes.
#' @param feats_to_use features of the intra-, juxta- and paraview, i.e. the
#'   predictors (a character vector or the name of a logical feature metadata
#'   column); must include `targets`. `NULL` (default): `targets`.
#' @param spat_loc_name name of the spatial locations; `NULL` the default
#' @param composition `NULL` or a cell metadata column (e.g. cell types)
#'   whose counts among the neighbours form two more views
#' @param sample_by `NULL` (one model on all cells) or a cell metadata column
#'   (e.g. FOV): one model per sample with at least `min_cells` cells
#' @param juxta_radius,para_l,para_family,para_zoi,coord_scale,model
#'   see [mistyParam()]
#' @param bypass_intra,cv_folds,num_trees,min_cells,seed see [mistyParam()]
#' @param param `NULL` or a [mistyParam()], e.g. one kept in an object's
#'   history. Given, it is used and the arguments from `juxta_radius` to
#'   `seed` are ignored.
#' @param results_folder `NULL` or a folder to keep mistyR's result files
#' @param name prefix of the feature metadata columns
#' @param return_gobject logical. Return the giotto object with the results
#'   in its feature metadata, or mistyR's result tables.
#' @param verbose be verbose
#' @returns With `return_gobject = TRUE`, the giotto object with
#'   `<name>_intra_R2`, `<name>_multi_R2` and `<name>_gain_R2` (in %, the mean
#'   over the cross-validation folds, and over the samples with `sample_by`)
#'   in the feature metadata of `feat_type` (`NA` for features that are not
#'   targets), and the `mistyParam` kept with the step in the object history.
#'   Otherwise the list `mistyR::collect_results()` returns (see
#'   [mistyParam()]), which mistyR's `plot_improvement_stats()`,
#'   `plot_view_contributions()` and `plot_interaction_heatmap()` take, with
#'   the `mistyParam` as `attr(, "param")`.
#' @inherit mistyParam references
#' @seealso [mistyParam()], `Giotto::runMultiviewModel()`
#' @examples
#' \dontrun{
#' g <- GiottoData::loadGiottoMini("visium")
#' feats <- head(fDataDT(g)$feat_ID[fDataDT(g)$hvf == "yes"], 10)
#' g <- runMisty(g, targets = feats, juxta_radius = 150, para_l = 300)
#' fDataDT(g)[!is.na(misty_gain_R2), ]
#' }
#' @md
#' @export
runMisty <- function(gobject, spat_unit = NULL, feat_type = NULL,
    expression_values = "normalized", targets = NULL, feats_to_use = NULL,
    spat_loc_name = NULL, composition = NULL, sample_by = NULL,
    juxta_radius = 15, para_l = 20,
    para_family = c("gaussian", "exponential", "linear", "constant"),
    para_zoi = 0, coord_scale = 1, model = c("random_forest", "linear"),
    bypass_intra = FALSE, cv_folds = 10L, num_trees = 100L, min_cells = 200L,
    seed = 42L, param = NULL, results_folder = NULL, name = "misty",
    return_gobject = TRUE, verbose = NULL) {
    fn <- "[runMisty]"
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_string(expression_values)
    checkmate::assert_character(targets, null.ok = TRUE)
    checkmate::assert_character(feats_to_use, null.ok = TRUE)
    checkmate::assert_string(composition, null.ok = TRUE)
    checkmate::assert_string(sample_by, null.ok = TRUE)
    checkmate::assert_class(param, "mistyParam", null.ok = TRUE)
    checkmate::assert_string(name)
    checkmate::assert_flag(return_gobject)
    if (is.null(param)) {
        param <- mistyParam(juxta_radius = juxta_radius, para_l = para_l,
            para_family = para_family, para_zoi = para_zoi,
            coord_scale = coord_scale, model = model,
            bypass_intra = bypass_intra, cv_folds = cv_folds,
            num_trees = num_trees, min_cells = min_cells, seed = seed)
    } else {
        ignored <- intersect(names(match.call()), names(formals(mistyParam)))
        if (length(ignored)) {
            warning(fn, " `param` is given, so ",
                paste0("`", ignored, "`", collapse = ", "), " are ignored",
                call. = FALSE)
        }
    }
    spat_unit <- set_default_spat_unit(gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(gobject, spat_unit = spat_unit,
        feat_type = feat_type)

    fm <- fDataDT(gobject, spat_unit = spat_unit, feat_type = feat_type)
    if (is.null(targets) && is.null(feats_to_use) && nrow(fm) > 10000L) {
        stop(fn, " ", format(nrow(fm), big.mark = ","), " features: choose ",
            "`targets` or `feats_to_use`, e.g. the highly variable genes ",
            "(all features are used by default up to 10,000)", call. = FALSE)
    }
    preds <- if (!is.null(feats_to_use)) {
        .tool_feats(feats_to_use, fm, fm$feat_ID, fn = "runMisty")
    }
    targets <- targets %null% preds %null% fm$feat_ID
    preds <- preds %null% targets
    miss <- setdiff(targets, preds)
    if (length(miss)) {
        stop(fn, " `feats_to_use` must include the targets; missing: ",
            paste(miss, collapse = ", "), call. = FALSE)
    }
    x <- .tool_expr(gobject, spat_unit = spat_unit, feat_type = feat_type,
        values = expression_values, feats = preds)
    miss <- setdiff(targets, rownames(x))
    if (length(miss)) {
        stop(fn, " targets not in the expression: ",
            paste(miss, collapse = ", "), call. = FALSE)
    }
    cells <- colnames(x)

    sl <- getSpatialLocations(gobject, spat_unit = spat_unit,
        name = spat_loc_name, output = "data.table")
    sl <- sl[match(cells, sl$cell_ID), ]
    if (anyNA(sl$cell_ID)) {
        stop(fn, " spatial locations miss some cells", call. = FALSE)
    }
    locs <- as.matrix(sl[, c("sdimx", "sdimy"), with = FALSE])
    meta_col <- function(col) {
        if (is.null(col)) return(NULL)
        meta <- pDataDT(gobject, spat_unit = spat_unit, feat_type = feat_type)
        if (!col %in% names(meta)) {
            stop(fn, " no cell metadata column ", col, call. = FALSE)
        }
        v <- meta[[col]][match(cells, meta$cell_ID)]
        if (anyNA(v)) stop(fn, " `", col, "` is NA for some cells",
            call. = FALSE)
        v
    }

    vmsg(.v = verbose, "runMisty: running mistyR",
        as.character(utils::packageVersion("mistyR")), "on", length(targets),
        "targets and", length(cells), "cells")
    res <- analyzeData(x, param, spatial_locs = locs, targets = targets,
        composition = meta_col(composition), samples = meta_col(sample_by),
        results_folder = results_folder, name = name, verbose = verbose)
    if (!return_gobject) {
        attr(res, "param") <- param
        citeMethod(param, what = "runMisty()")
        return(res)
    }

    st <- data.table::as.data.table(res$improvements.stats)
    st <- st[st$measure %in% c("intra.R2", "multi.R2", "gain.R2"), ]
    out <- data.table::data.table(feat_ID = fm$feat_ID)
    for (m in c("intra", "multi", "gain")) {
        sm <- st[st$measure == paste0(m, ".R2"), ]
        data.table::set(out, j = paste0(name, "_", m, "_R2"),
            value = sm$mean[match(out$feat_ID, sm$target)])
    }
    gobject <- addFeatMetadata(gobject, spat_unit = spat_unit,
        feat_type = feat_type, new_metadata = out, by_column = TRUE,
        column_feat_ID = "feat_ID")
    update_giotto_params(gobject, description = "_misty",
        attachments = list(param = param))
}

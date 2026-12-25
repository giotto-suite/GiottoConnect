# ReconST (Lu et al. 2025) connection. ReconST is a Python package that
# selects a targeted gene panel by training a feature-screening autoencoder on
# a reference; this file hands it the counts of a reference and a spatial
# giotto object and stores each feature's importance and selection as feature
# metadata of the spatial object (adr/0008 in GiottoClass). The pipeline
# itself is inst/python/giotto_reconst.py, run in a py_run() worker.

#' @title ReconST parameters
#' @name reconstParam
#' @description
#' Parameters for [GiottoClass::analyzeData()] that run ReconST (Lu et al.
#' 2025), which selects a gene panel for targeted spatial transcriptomics: an
#' autoencoder with a feature-screening layer is trained to reconstruct a
#' reference (such as scRNA-seq), and features whose learned weight reaches
#' `threshold` are selected. The reconstruction loss on the spatial data is
#' reported for all features and for the selected ones. ReconST is a Python
#' package (with PyTorch); it is installed in a cached environment the first
#' time it runs (through `reticulate::py_require()`, needs reticulate >= 1.41).
#' **If you use it, please cite the original paper** (see References).
#' @param embedding_size,num_epochs,batch_size integer, model size and
#'   training schedule
#' @param lr,weight_decay numeric, optimizer settings
#' @param l_lambda numeric, L1 penalty on the feature-screening weights
#' @param dropout,leaky_slope numeric, autoencoder activation settings
#' @param threshold numeric, features whose learned weight reaches it are
#'   selected
#' @param train_split numeric, fraction of reference cells used for training
#' @param min_genes_per_cell,min_cells_per_gene integer or `NULL`, reference
#'   filters before training; `NULL` skips one
#' @param normalize_target_sum numeric or `NULL`, total count each reference
#'   cell is normalized to; `NULL` skips it. The spatial values are used as
#'   given.
#' @param seed integer, seed of Python, NumPy and PyTorch
#' @param device `NULL` (CUDA, then MPS, then CPU, whichever is available) or
#'   a torch device such as `"cpu"`
#' @param num_threads integer, PyTorch CPU threads
#' @param source where ReconST is installed from on first use: a pip URL
#'   (the default is a pinned revision of the ReconST repository) or the path
#'   of a local ReconST source directory or wheel
#' @param out_dir directory for ReconST's files (inputs as `.h5ad`, results,
#'   trained model, training history and losses); `NULL` uses a temporary one
#' @returns A `reconstParam` object.
#' @references Lu H, Fang L, Zeng O, Ma P, Zhong W, Yuan G-C. Optimal gene
#'   panel selection for targeted spatial transcriptomics experiments.
#'   *bioRxiv* (2025). \doi{10.1101/2025.10.08.681071}
#' @seealso [runReconST()]
#' @examples
#' p <- reconstParam(num_epochs = 50, threshold = 0.01)
#' p$num_epochs
#' @md
#' @export
reconstParam <- function(embedding_size = 200L, num_epochs = 20L,
    batch_size = 256L, lr = 1e-3, weight_decay = 1e-5, l_lambda = 1e-4,
    dropout = 0.05, leaky_slope = 0.3, threshold = 0.001, train_split = 0.8,
    min_genes_per_cell = 200L, min_cells_per_gene = 100L,
    normalize_target_sum = 1e4, seed = 42L, device = NULL, num_threads = 1L,
    source = paste0("git+https://github.com/haoranlustat/ReconST.git@",
        "7479571b9e579a00ff31d7b703ac0cb74ad1494c"),
    out_dir = NULL) {
    checkmate::assert_count(embedding_size, positive = TRUE)
    checkmate::assert_count(num_epochs, positive = TRUE)
    checkmate::assert_count(batch_size, positive = TRUE)
    checkmate::assert_number(lr, lower = 0)
    checkmate::assert_number(weight_decay, lower = 0)
    checkmate::assert_number(l_lambda, lower = 0)
    checkmate::assert_number(dropout, lower = 0, upper = 1)
    checkmate::assert_number(leaky_slope, lower = 0)
    checkmate::assert_number(threshold, finite = TRUE)
    checkmate::assert_number(train_split, lower = 0, upper = 1)
    checkmate::assert_count(min_genes_per_cell, null.ok = TRUE)
    checkmate::assert_count(min_cells_per_gene, null.ok = TRUE)
    checkmate::assert_number(normalize_target_sum, lower = 0, null.ok = TRUE)
    checkmate::assert_int(seed, lower = 0)
    checkmate::assert_string(device, null.ok = TRUE)
    checkmate::assert_count(num_threads, positive = TRUE)
    checkmate::assert_string(source)
    checkmate::assert_string(out_dir, null.ok = TRUE)
    p <- methods::new("reconstParam")
    p$embedding_size <- as.integer(embedding_size)
    p$num_epochs <- as.integer(num_epochs)
    p$batch_size <- as.integer(batch_size)
    p$lr <- lr
    p$weight_decay <- weight_decay
    p$l_lambda <- l_lambda
    p$dropout <- dropout
    p$leaky_slope <- leaky_slope
    p$threshold <- threshold
    p$train_split <- train_split
    if (!is.null(min_genes_per_cell)) {
        p$min_genes_per_cell <- as.integer(min_genes_per_cell)
    }
    if (!is.null(min_cells_per_gene)) {
        p$min_cells_per_gene <- as.integer(min_cells_per_gene)
    }
    p$normalize_target_sum <- normalize_target_sum
    p$seed <- as.integer(seed)
    p$device <- device
    p$num_threads <- as.integer(num_threads)
    p$source <- source
    p$out_dir <- out_dir
    p
}

#' @rdname reconstParam
#' @exportClass reconstParam
setClass("reconstParam", contains = "analyzeParam")

setMethod("paramInfo", "reconstParam", function(x, ...) declareParam(
    method = "reconst", label = "ReconST",
    description = paste(
        "A gene panel for targeted spatial transcriptomics, chosen by",
        "reconstructing a reference (Lu et al. 2025).")))

# the paper, shown once per session and listed by objCitations()
setMethod("methodCitation", signature("reconstParam"), function(x, ...) {
    utils::bibentry("Article",
        author = c("H. Lu", "L. Fang", "O. Zeng", "P. Ma", "W. Zhong",
            "G.-C. Yuan"),
        title = paste("Optimal Gene Panel Selection for Targeted Spatial",
            "Transcriptomics Experiments"),
        journal = "bioRxiv", year = 2025, doi = "10.1101/2025.10.08.681071"
    )
})

#' @rdname reconstParam
#' @param x count matrix of the spatial data, features x cells
#' @param param a `reconstParam`
#' @param reference count matrix of the reference, features x cells, with
#'   the same kind of feature IDs as `x`
#' @param verbose show ReconST's progress
#' @details `analyzeData(x, param, reference =)` returns a `data.table` with
#'   one row per feature found in both `x` and `reference` (after the
#'   reference filters): `feat_ID`, `importance` (the learned weight) and
#'   `selected`. Its attribute `summary` holds the number of common and
#'   selected features, the spatial reconstruction loss with all features and
#'   with the selected ones, and the device used; `out_dir` is where
#'   ReconST's files are.
#' @export
setMethod("analyzeData", signature(x = "allMatrix", param = "reconstParam"),
    function(x, param, reference, verbose = FALSE, ...) {
        if (missing(reference)) {
            stop("[reconstParam] `reference` is needed: the counts ReconST",
                " is trained on", call. = FALSE)
        }
        out <- param$out_dir %null% tempfile("reconst_")
        dir.create(out, recursive = TRUE, showWarnings = FALSE)
        # ReconST runs in a worker R session with its own Python
        # environment (GiottoUtils::py_run()); package = FALSE keeps
        # data.table's OpenMP runtime, which crashes PyTorch, out of it
        run <- GiottoUtils::py_run(.reconst_worker,
            args = list(
                script = system.file("python", "giotto_reconst.py",
                    package = "GiottoConnect", mustWork = TRUE),
                reference = .reconst_cells_by_feats(reference, "reference"),
                spatial = .reconst_cells_by_feats(x, "x"),
                out = out, p = .reconst_args(param, verbose = verbose)),
            requirements = c(.reconst_requirement(param$source), "torch",
                "scanpy"),
            python_version = ">=3.10,<3.13", name = "reconst",
            verbose = isTRUE(verbose))
        res <- .reconst_read(run$results_csv)
        attr(res, "summary") <- run[c("n_common_genes", "n_selected_genes",
            "loss_all_genes", "loss_selected_genes", "device")]
        attr(res, "out_dir") <- out
        attr(res, "py_versions") <- attr(run, "py_versions")
        res
    }
)

# cells x features in the sparse form reticulate hands to AnnData
.reconst_cells_by_feats <- function(m, label) {
    m <- Matrix::t(methods::as(m, "CsparseMatrix"))
    ids <- list(rownames(m), colnames(m))
    ok <- vapply(ids, function(v) {
        !is.null(v) && !anyNA(v) && all(nzchar(v)) && !anyDuplicated(v)
    }, logical(1L))
    if (!all(ok) || !all(dim(m))) {
        stop("[reconstParam] `", label, "` needs features and cells with ",
            "nonempty, unique IDs", call. = FALSE)
    }
    m
}

# the pipeline's arguments; NULL elements stay, to reach Python as None
.reconst_args <- function(p, verbose = FALSE) {
    list(
        embedding_size = p$embedding_size, num_epochs = p$num_epochs,
        batch_size = p$batch_size, lr = p$lr, weight_decay = p$weight_decay,
        l_lambda = p$l_lambda, dropout = p$dropout,
        leaky_slope = p$leaky_slope, threshold = p$threshold,
        train_split = p$train_split,
        min_genes_per_cell = p$min_genes_per_cell,
        min_cells_per_gene = p$min_cells_per_gene,
        normalize_target_sum = p$normalize_target_sum, seed = p$seed,
        device = p$device, verbose = isTRUE(verbose),
        num_threads = p$num_threads
    )
}

# a pip requirement for ReconST, which is not on PyPI
.reconst_requirement <- function(source) {
    if (file.exists(source)) {
        source <- paste0("file://", normalizePath(source))
    }
    paste("reconst @", source)
}

# Runs in the py_run() worker: only its arguments and `::` calls are
# available there. ReconST reads its inputs from .h5ad files.
.reconst_worker <- function(script, reference, spatial, out, p) {
    ad <- reticulate::import("anndata", convert = FALSE)
    write_h5ad <- function(m, path) {
        obs <- data.frame(row.names = rownames(m), cell_id = rownames(m))
        var <- data.frame(row.names = colnames(m), gene_symbol = colnames(m))
        a <- ad$AnnData(X = reticulate::r_to_py(m)$astype("float32"),
            obs = reticulate::r_to_py(obs), var = reticulate::r_to_py(var))
        a$write_h5ad(path)
        path
    }
    adapter <- new.env(parent = baseenv())
    reticulate::source_python(script, envir = adapter)
    do.call(adapter$run_reconst_pipeline, c(list(
        sc_h5ad = write_h5ad(reference, file.path(out, "sc.h5ad")),
        spatial_h5ad = write_h5ad(spatial, file.path(out, "spatial.h5ad")),
        output_dir = out), p))
}

# reconst_results.csv -> per-feature table. IDs are read as text, so
# numeric-looking IDs keep their leading zeroes.
.reconst_read <- function(path) {
    res <- data.table::fread(path, colClasses = "character")
    if (!all(c("gene_id", "importance", "selected") %in% names(res)) ||
        !nrow(res)) {
        stop("[reconstParam] ", path, " lacks gene_id, importance or ",
            "selected", call. = FALSE)
    }
    out <- data.table::data.table(feat_ID = res$gene_id,
        importance = suppressWarnings(as.numeric(res$importance)),
        selected = suppressWarnings(as.logical(res$selected)))
    if (anyDuplicated(out$feat_ID) || !all(is.finite(out$importance)) ||
        anyNA(out$selected)) {
        stop("[reconstParam] ", path, " has duplicated features or invalid ",
            "importance or selection values", call. = FALSE)
    }
    out
}

#' @title Run ReconST gene panel selection
#' @name runReconST
#' @description
#' Runs ReconST (Lu et al. 2025) with a `reference` giotto object (such as
#' scRNA-seq) as training data and the counts of `gobject` as the spatial
#' data, and stores each feature's learned importance and selection as feature
#' metadata of `gobject`, in columns `<name>_importance` and
#' `<name>_selected`. Features that are not in both objects are not scored
#' and get `NA`. ReconST is a Python package (with PyTorch), installed in a
#' cached environment the first time this runs. **If you use it, please cite
#' the original paper** (see [reconstParam()]).
#' @param gobject giotto object with the spatial data
#' @param reference giotto object with the reference ReconST is trained on.
#'   Its feature IDs must be of the same kind (symbols or Ensembl IDs) as
#'   those of `gobject`; its cell IDs need not match.
#' @param spat_unit,feat_type spatial unit and feature type of `gobject`
#' @param ref_spat_unit,ref_feat_type spatial unit and feature type of
#'   `reference`
#' @param expression_values expression values to use in both objects;
#'   ReconST expects counts
#' @param param a [reconstParam()]; its defaults when `NULL`
#' @param name prefix of the feature metadata columns
#' @param verbose be verbose
#' @returns The giotto object with ReconST's results in its feature metadata.
#' @details To keep only the selected panel:
#'   `subsetGiotto(g, feat_ids = fDataDT(g)[reconst_selected == TRUE]$feat_ID)`.
#' @inherit reconstParam references
#' @seealso [reconstParam()]
#' @examples
#' \dontrun{
#' g <- runReconST(spatial, reference = sc,
#'     param = reconstParam(num_epochs = 50))
#' fDataDT(g)[order(-reconst_importance)]
#' }
#' @md
#' @export
runReconST <- function(gobject, reference, spat_unit = NULL,
    feat_type = NULL, ref_spat_unit = NULL, ref_feat_type = NULL,
    expression_values = "raw", param = NULL, name = "reconst",
    verbose = NULL) {
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_class(reference, "giotto")
    checkmate::assert_string(name)
    param <- param %null% reconstParam()
    checkmate::assert_class(param, "reconstParam")
    spat_unit <- set_default_spat_unit(gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(gobject, spat_unit = spat_unit,
        feat_type = feat_type)
    ref_spat_unit <- set_default_spat_unit(reference,
        spat_unit = ref_spat_unit)
    ref_feat_type <- set_default_feat_type(reference,
        spat_unit = ref_spat_unit, feat_type = ref_feat_type)

    x <- .tool_expr(gobject, spat_unit = spat_unit, feat_type = feat_type,
        values = expression_values)
    ref <- .tool_expr(reference, spat_unit = ref_spat_unit,
        feat_type = ref_feat_type, values = expression_values)
    vmsg(.v = verbose, "runReconST: training on", ncol(ref),
        "reference cells; spatial data has", nrow(x), "features")
    res <- analyzeData(x, param, reference = ref, verbose = verbose)
    s <- attr(res, "summary")
    vmsg(.v = verbose, "runReconST: selected", s$n_selected_genes, "of",
        s$n_common_genes, "common features")

    fm <- fDataDT(gobject, spat_unit = spat_unit, feat_type = feat_type)
    idx <- match(fm$feat_ID, res$feat_ID)
    if (all(is.na(idx))) {
        stop("[runReconST] ReconST scored no feature of `gobject`; check ",
            "that both objects use the same kind of feature IDs",
            call. = FALSE)
    }
    new_meta <- data.table::data.table(feat_ID = fm$feat_ID)
    data.table::set(new_meta, j = paste0(name, "_importance"),
        value = res$importance[idx])
    data.table::set(new_meta, j = paste0(name, "_selected"),
        value = res$selected[idx])
    gobject <- addFeatMetadata(gobject, spat_unit = spat_unit,
        feat_type = feat_type, new_metadata = new_meta, by_column = TRUE,
        column_feat_ID = "feat_ID")
    update_giotto_params(gobject, description = "_reconst",
        attachments = list(param = param,
            py_versions = attr(res, "py_versions")))
}

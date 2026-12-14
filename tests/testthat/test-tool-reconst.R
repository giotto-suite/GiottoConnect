# ReconST connection. The offline tests cover the param, the results reader
# and the wrapper with the Python worker replaced; the ReconST run needs
# Python and PyTorch and is opt-in (GIOTTOCONNECT_TOOL_TESTS).

.reconst_test_object <- function(ids = c("002", "001", "unscored"), n = 8L) {
    values <- matrix(rep(seq_along(ids), n), nrow = length(ids),
        dimnames = list(ids, paste0("cell", seq_len(n))))
    GiottoClass::createGiottoObject(
        expression = Matrix::Matrix(values, sparse = TRUE),
        spatial_locs = data.frame(cell_ID = colnames(values),
            sdimx = seq_len(n), sdimy = 0),
        verbose = FALSE)
}

.reconst_test_csv <- function(rows = NULL) {
    rows <- rows %null% data.frame(gene_id = c("001", "002"),
        gene_symbol = c("a", "b"), importance = c(0.2, 0.0001),
        selected = c("True", "False"))
    path <- tempfile(fileext = ".csv")
    utils::write.csv(rows, path, row.names = FALSE)
    path
}

test_that("reconstParam stores ReconST's options", {
    p <- reconstParam(num_epochs = 5, min_cells_per_gene = NULL)
    expect_s4_class(p, "analyzeParam")
    expect_identical(p$num_epochs, 5L)
    expect_null(p$min_cells_per_gene)
    a <- GiottoConnect:::.reconst_args(p)
    expect_true("min_cells_per_gene" %in% names(a))  # reaches Python as None
    expect_identical(a$seed, 42L)
    expect_match(GiottoConnect:::.reconst_requirement(p$source),
        "^reconst @ git\\+https://github.com/haoranlustat/ReconST.git@[a-f0-9]{40}$")
    expect_match(GiottoConnect:::.reconst_requirement(tempdir()),
        "^reconst @ file://")
    expect_error(reconstParam(num_epochs = 1.5))
    expect_error(reconstParam(train_split = 2))
})

test_that("ReconST's results file becomes a per-feature table", {
    path <- .reconst_test_csv()
    on.exit(unlink(path))
    res <- GiottoConnect:::.reconst_read(path)
    expect_identical(res$feat_ID, c("001", "002"))
    expect_identical(res$selected, c(TRUE, FALSE))
    utils::write.csv(data.frame(gene_id = c("001", "001"), importance = 1,
        selected = TRUE), path, row.names = FALSE)
    expect_error(GiottoConnect:::.reconst_read(path), "duplicated")
    utils::write.csv(data.frame(gene_id = "001", importance = "bad",
        selected = TRUE), path, row.names = FALSE)
    expect_error(GiottoConnect:::.reconst_read(path), "invalid")
})

test_that("runReconST writes feature metadata, NA where not scored", {
    g <- .reconst_test_object()
    ref <- .reconst_test_object(c("001", "002", "003"), n = 12L)
    path <- .reconst_test_csv()
    on.exit(unlink(path))
    seen <- new.env()
    local_mocked_bindings(py_run = function(fun, args, ...) {
        seen$args <- args
        structure(list(results_csv = path, n_common_genes = 2L,
            n_selected_genes = 1L, loss_all_genes = 1, loss_selected_genes = 2,
            device = "cpu"), py_versions = c(python = "3.12"))
    }, .package = "GiottoUtils")
    g2 <- runReconST(g, reference = ref)
    # the worker gets cells x features
    expect_identical(colnames(seen$args$spatial), c("002", "001", "unscored"))
    expect_identical(nrow(seen$args$reference), 12L)
    fm <- GiottoClass::fDataDT(g2)
    expect_equal(fm$reconst_importance, c(0.0001, 0.2, NA))
    expect_identical(fm$reconst_selected, c(FALSE, TRUE, NA))
    h <- g2@parameters[[length(g2@parameters)]]
    expect_s4_class(attr(h, "attachments")$param, "reconstParam")

    other <- .reconst_test_object(c("x", "y", "z"))
    expect_error(runReconST(other, reference = ref), "scored no feature")
})

test_that("runReconST runs ReconST", {
    skip_if(Sys.getenv("GIOTTOCONNECT_TOOL_TESTS") == "",
        "set GIOTTOCONNECT_TOOL_TESTS to run external tools")
    skip_if_not_installed("reticulate", minimum_version = "1.41")
    g <- .reconst_test_object(c("004", "001", "002", "unscored"), n = 6L)
    ref <- .reconst_test_object(c("001", "002", "003", "004"), n = 12L)
    out <- tempfile("reconst_test_")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    p <- reconstParam(num_epochs = 1, batch_size = 4, embedding_size = 2,
        min_genes_per_cell = NULL, min_cells_per_gene = NULL,
        normalize_target_sum = NULL, device = "cpu", out_dir = out)
    g2 <- runReconST(g, reference = ref, param = p)
    fm <- GiottoClass::fDataDT(g2)
    scores <- data.table::fread(file.path(out, "reconst_results.csv"),
        colClasses = "character")
    expect_setequal(scores$gene_id, c("001", "002", "004"))
    expect_equal(fm$reconst_importance,
        as.numeric(scores$importance[match(fm$feat_ID, scores$gene_id)]))
    expect_true(is.na(fm$reconst_selected[fm$feat_ID == "unscored"]))
    expect_true(all(file.exists(file.path(out, c("autoencoder_model.pth",
        "training_history.csv", "evaluation_metrics.json")))))

    chk <- checkGiottoMethod(g, g2, slots = "feat_metadata",
        param_class = "reconstParam", fn = "runReconST",
        package = "GiottoConnect")
    expect_true(all(chk$pass))
})

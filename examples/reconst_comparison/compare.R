# runReconST() against ReconST run directly on the same input.
#
# runReconST() trains on the visium mini (reference) and scores the features
# of the vizgen mini (spatial, "aggregate"); the two share 49 features. The
# direct run calls the same ReconST pipeline from a plain Python process, in
# the uv environment runReconST() built, on the .h5ad files runReconST()
# wrote. Reported: the largest importance difference and the selections
# that differ.
#
# Rscript examples/reconst_comparison/compare.R   (GiottoConnect installed)

options(giotto.has_conda = FALSE, giotto.use_conda = FALSE,
    giotto.no_python_warn = TRUE)
library(GiottoConnect)

ref <- GiottoData::loadGiottoMini("visium")
sp <- GiottoData::loadGiottoMini("vizgen")
p <- reconstParam(min_genes_per_cell = 50L, min_cells_per_gene = 20L,
    device = "cpu", out_dir = tempfile("reconst_wrapped_"))

t_wrapped <- system.time(
    g <- runReconST(sp, reference = ref, spat_unit = "aggregate", param = p)
)[["elapsed"]]
wrapped <- GiottoClass::fDataDT(g, spat_unit = "aggregate")
wrapped <- wrapped[!is.na(reconst_importance)]

# the Python of the environment runReconST() used
py <- GiottoUtils::py_run(function() reticulate::py_exe(),
    requirements = c(GiottoConnect:::.reconst_requirement(p$source), "torch",
        "scanpy"),
    python_version = ">=3.10,<3.13", name = "reconst")
direct_dir <- tempfile("reconst_direct_")
args <- GiottoConnect:::.reconst_args(p)
py_args <- vapply(names(args), function(n) {
    v <- args[[n]]
    v <- if (is.null(v)) "None" else if (is.logical(v)) {
        if (v) "True" else "False"
    } else if (is.character(v)) sprintf("'%s'", v) else format(v)
    sprintf("%s=%s", n, v)
}, character(1L))
driver <- tempfile(fileext = ".py")
writeLines(c(
    "import runpy",
    sprintf("ns = runpy.run_path('%s')",
        system.file("python", "giotto_reconst.py", package = "GiottoConnect")),
    sprintf("ns['run_reconst_pipeline'](sc_h5ad='%s', spatial_h5ad='%s', output_dir='%s', %s)",
        file.path(p$out_dir, "sc.h5ad"), file.path(p$out_dir, "spatial.h5ad"),
        direct_dir, paste(py_args, collapse = ", "))
), driver)
t_direct <- system.time(
    stopifnot(system2(py[1], driver) == 0L)
)[["elapsed"]]
direct <- GiottoConnect:::.reconst_read(file.path(direct_dir,
    "reconst_results.csv"))

m <- merge(wrapped[, .(feat_ID, reconst_importance, reconst_selected)],
    direct, by = "feat_ID")
stopifnot(nrow(m) == nrow(direct), nrow(m) == nrow(wrapped))
res <- data.table::data.table(
    run = format(Sys.time(), "%Y-%m-%d %H:%M"),
    reference = "visium mini", spatial = "vizgen mini (aggregate)",
    n_common = nrow(m), n_selected = sum(m$selected),
    max_abs_importance_diff = max(abs(m$reconst_importance - m$importance)),
    selection_differs = sum(m$reconst_selected != m$selected),
    wrapped_sec = t_wrapped, direct_sec = t_direct)
print(res)
data.table::fwrite(res, file.path("examples", "reconst_comparison", "results",
    "compare.csv"), append = file.exists(file.path("examples",
    "reconst_comparison", "results", "compare.csv")))

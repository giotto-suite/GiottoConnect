# .tool_spatial_inputs(): the shared input of the spatially variable feature
# tools, run offline on the visium mini (no external tool needed).
test_that(".tool_spatial_inputs narrows, aligns cells and builds covariates", {
    skip_if_not_installed("GiottoData")
    options(giotto.has_conda = FALSE, giotto.use_conda = FALSE,
        giotto.no_python_warn = TRUE)
    g <- GiottoData::loadGiottoMini("visium")
    feats <- head(fDataDT(g)$feat_ID, 7)
    inp <- GiottoConnect:::.tool_spatial_inputs(g, spat_unit = NULL,
        feat_type = NULL, expression_values = "raw", spat_loc_name = "raw",
        feats_to_use = feats, covariates = "leiden_clus", fn = "test")
    expect_identical(rownames(inp$x), feats)
    sl <- getSpatialLocations(g, output = "data.table")
    expect_equal(unname(inp$locs[, 1]),
        sl$sdimx[match(colnames(inp$x), sl$cell_ID)])
    expect_identical(nrow(inp$X), ncol(inp$x))
    expect_error(GiottoConnect:::.tool_spatial_inputs(g, NULL, NULL, "raw",
        "raw", feats, covariates = "no_such_column", fn = "test"),
        "no cell metadata column")
})

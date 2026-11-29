test_that("ArchR functions ask to install ArchR from GitHub", {
    skip_if(requireNamespace("ArchR", quietly = TRUE), "ArchR is installed")
    expect_error(archrToGiotto(NULL), "GreenleafLab/ArchR")
    expect_error(createArchRProj("fragments.tsv.gz"), "GreenleafLab/ArchR")
})

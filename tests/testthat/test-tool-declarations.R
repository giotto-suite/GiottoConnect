tools <- c(banksy = "reduceData", bayesspace = "clusterData",
    cellchat = "analyzeData", mast = "analyzeData", nnsvg = "analyzeData",
    ontrac = "analyzeData", reconst = "analyzeData", scrublet = "analyzeData",
    sparkx = "analyzeData")

test_that("every tool param declares itself and passes validateParam()", {
    for (t in names(tools)) expect_giotto_param(paste0(t, "Param"))
})

test_that("the declarations are listed under their verb and family", {
    d <- GiottoGenerics::paramDeclarations()
    d <- d[d$package == "GiottoConnect", , drop = FALSE]
    expect_setequal(d$class, paste0(names(tools), "Param"))
    expect_identical(d$verb[match(paste0(names(tools), "Param"), d$class)],
        unname(tools))
    expect_setequal(GiottoGenerics::paramDeclarations("spatAutoCorParam")$method[
        GiottoGenerics::paramDeclarations("spatAutoCorParam")$package ==
            "GiottoConnect"], c("nnsvg", "sparkx"))
})

test_that("a family selector makes a tool param by its method name", {
    p <- GiottoGenerics::paramFrom("spatAutoCorParam", "sparkx", n_cores = 2L)
    expect_s4_class(p, "sparkxParam")
    expect_identical(p$n_cores, 2L)
})

test_that("expect_giotto_param fails with the problems", {
    expect_failure(expect_giotto_param("noSuchParam"), "no class")
})

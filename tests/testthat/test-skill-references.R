# The integration skill (.claude/skills/giotto-integrate) names files and
# functions of the Suite. This test fails when one of them is renamed or
# removed, so the skill is updated with the code. `.claude/` is not part of the
# built package, so the test skips under R CMD check.

skill_dir <- function() {
    root <- normalizePath(file.path(testthat::test_path(), "..", ".."),
        mustWork = FALSE)
    file.path(root, ".claude", "skills", "giotto-integrate")
}

skill_tokens <- function(dir) {
    txt <- unlist(lapply(list.files(dir, pattern = "\\.md$", full.names = TRUE),
        readLines, warn = FALSE))
    tok <- unlist(regmatches(txt, gregexpr("`[^`]+`", txt)))
    tok <- gsub("^`|`$", "", tok)
    tok[!grepl("[<*]", tok)] # placeholders and globs are not names
}

test_that("files named by the skill exist", {
    dir <- skill_dir()
    skip_if_not(dir.exists(dir), "integration skill not in this tree")
    root <- dirname(dirname(dirname(dir)))
    suite <- dirname(root)
    tok <- skill_tokens(dir)
    paths <- unique(tok[grepl("^([A-Za-z]+/)?(R|inst|tests)/[^ ]+\\.[A-Za-z]+$", tok)])
    expect_gt(length(paths), 0L)
    for (p in paths) {
        repo <- sub("/.*$", "", p)
        if (repo %in% c("R", "inst", "tests")) {
            expect_true(file.exists(file.path(root, p)), info = p)
        } else if (dir.exists(file.path(suite, repo))) {
            # another Suite repository, checked when its clone sits beside this one
            expect_true(file.exists(file.path(suite, p)), info = p)
        }
    }
})

test_that("functions named by the skill exist", {
    dir <- skill_dir()
    skip_if_not(dir.exists(dir), "integration skill not in this tree")
    tok <- skill_tokens(dir)
    calls <- regmatches(tok, regexpr("^([A-Za-z][A-Za-z0-9.]*::)?[A-Za-z.][A-Za-z0-9._]*(?=\\()",
        tok, perl = TRUE))
    calls <- unique(calls)
    expect_gt(length(calls), 0L)
    pkgs <- c("GiottoConnect", "GiottoClass", "GiottoUtils", "Giotto",
        "GiottoVisuals",
        "base", "utils", "methods", "stats", "testthat")
    found <- function(fn) {
        if (grepl("::", fn, fixed = TRUE)) {
            pf <- strsplit(fn, "::", fixed = TRUE)[[1]]
            if (!requireNamespace(pf[1], quietly = TRUE)) return(NA)
            return(exists(pf[2], envir = asNamespace(pf[1]), inherits = FALSE))
        }
        any(vapply(pkgs, function(p) {
            requireNamespace(p, quietly = TRUE) &&
                exists(fn, envir = asNamespace(p), inherits = FALSE)
        }, logical(1L)))
    }
    res <- vapply(calls, found, logical(1L))
    res <- res[!is.na(res)]
    expect_true(all(res), info = paste("not found:",
        paste(names(res)[!res], collapse = ", ")))
})

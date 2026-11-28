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
    tok <- skill_tokens(dir)
    paths <- unique(tok[grepl(
        "^(\\.\\./[A-Za-z]+/)?((R|inst|tests)/[^ ]+\\.[A-Za-z]+|AGENTS\\.md)$", tok)])
    expect_gt(length(paths), 0L)
    for (p in paths) {
        if (startsWith(p, "../")) {
            # a sibling Suite repository, checked when its clone is there
            repo <- file.path(dirname(root), strsplit(p, "/")[[1]][2])
            if (!dir.exists(repo)) next
            expect_true(file.exists(file.path(dirname(root), sub("^\\.\\./", "", p))),
                info = p)
        } else {
            expect_true(file.exists(file.path(root, p)), info = p)
        }
    }
})

test_that("functions named by the skill exist", {
    dir <- skill_dir()
    skip_if_not(dir.exists(dir), "integration skill not in this tree")
    root <- dirname(dirname(dirname(dir)))
    tok <- skill_tokens(dir)
    calls <- regmatches(tok, regexpr("^([A-Za-z][A-Za-z0-9.]*::)?[A-Za-z.][A-Za-z0-9._]*(?=\\()",
        tok, perl = TRUE))
    calls <- unique(calls)
    expect_gt(length(calls), 0L)
    # this package from its source files, not from an installed copy
    src <- unlist(lapply(list.files(file.path(root, "R"), pattern = "\\.R$",
        full.names = TRUE), readLines, warn = FALSE))
    own <- c(sub("^\\s*([.A-Za-z][A-Za-z0-9._]*)\\s*<-\\s*function.*$", "\\1",
        grep("^\\s*[.A-Za-z][A-Za-z0-9._]*\\s*<-\\s*function", src, value = TRUE)),
        sub("^.*setGeneric\\(\"([^\"]+)\".*$", "\\1", grep("setGeneric\\(\"", src, value = TRUE)))
    pkgs <- c("GiottoClass", "GiottoUtils", "Giotto", "GiottoVisuals",
        "base", "utils", "methods", "stats", "testthat")
    found <- function(fn) {
        if (grepl("::", fn, fixed = TRUE)) {
            pf <- strsplit(fn, "::", fixed = TRUE)[[1]]
            if (pf[1] == "GiottoConnect") return(pf[2] %in% own)
            if (!requireNamespace(pf[1], quietly = TRUE)) return(NA)
            return(exists(pf[2], envir = asNamespace(pf[1]), inherits = FALSE))
        }
        fn %in% own || any(vapply(pkgs, function(p) {
            requireNamespace(p, quietly = TRUE) &&
                exists(fn, envir = asNamespace(p), inherits = FALSE)
        }, logical(1L)))
    }
    res <- vapply(calls, found, logical(1L))
    res <- res[!is.na(res)]
    expect_true(all(res), info = paste("not found:",
        paste(names(res)[!res], collapse = ", ")))
})

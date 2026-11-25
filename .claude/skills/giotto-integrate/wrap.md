# Rung 2: wrap the tool

The tool keeps running its own code. You write one file:
`GiottoConnect/R/tool-<name>.R`. Copy the structure of the closest example:

| Example | Shows |
|---|---|
| `R/tool-nnsvg.R` | R package (Bioconductor), result per feature |
| `R/tool-cellchat.R` | R package from GitHub, result returned (fits no slot) |
| `R/tool-ontrac.R` | Python command line tool, results to metadata and enrichment |
| `R/tool-bayesspace.R` | clustering, labels per cell |

## Step 1: read the tool (keep it short)

Write down: inputs (expression? raw or normalized? coordinates? labels?),
outputs, the main function or command, its defaults, the paper (authors,
title, journal, year, DOI) and the version.

Run it twice on a few features without a seed. If results differ, add a
`seed` argument to the param.

## Step 2: the three pieces

1. **Param.** `<name>Param()` returns `methods::new("<name>Param", ...)`;
   `setClass("<name>Param", contains = "<verb>Param")`. Pick the verb by what
   the tool returns:

   | Verb | Returns |
   |---|---|
   | `processData` | values of the same shape |
   | `filterData` | IDs to keep |
   | `reduceData` | an embedding |
   | `clusterData` | one label per cell |
   | `analyzeData` | tables, statistics, anything else |

   For a clustering tool in GiottoConnect, the class still extends
   `analyzeParam`, but the method is set on `clusterData` (as
   `R/tool-bayesspace.R` does).
2. **Verb method.**
   `setMethod("analyzeData", signature(x = "<data class>", param = "<name>Param"), ...)`.
   It takes plain data (matrix, data.frame), calls the tool and **returns**
   the result. It never takes or returns a giotto object.
3. **Wrapper.** `run<Tool>(gobject, spat_unit = NULL, feat_type = NULL, param = NULL, ...)`:
   ```r
   spat_unit <- set_default_spat_unit(gobject, spat_unit = spat_unit)
   feat_type <- set_default_feat_type(gobject, spat_unit = spat_unit,
       feat_type = feat_type)
   # read inputs with accessors, call the verb, write with setters
   gobject <- update_giotto_params(gobject, description = "_<name>",
       attachments = list(param = param))
   ```
   If the result fits no slot, return it instead, set
   `attr(res, "param") <- param`, and call
   `citeMethod(param, what = "run<Tool>()")`.

## Step 3: credit

```r
setMethod("methodCitation", signature("<name>Param"), function(x, ...) {
    .cite_article(author = c("First Author", "Second Author", "others"),
        title = "...", journal = "...", year = 2024, volume = 1,
        pages = "1-10", doi = "10.xxxx/...")
})
```
Both help pages (param and wrapper) need `@references` with `\doi{}` and the
sentence "If you use it, please cite the original paper".

## Python tools

```r
exe <- .tool_python_cli("<pkg>==<version>", module = "<module>", cli = "<cli>")
.tool_run(exe, args, log_file = tempfile(fileext = ".log"))
```
Write inputs to `tempfile()`, read outputs with `data.table::fread()`. Pin the
version. No conda.

## Spatial tools

Take `spatial_network_name = NULL` and use the object's stored network.
Create one only when none exists. Use the normalization the original tool
expects; it is not always Giotto's default.

## Step 4: test and check

`tests/testthat/test-tool-<name>.R`:
```r
skip_if_not_installed("<pkg>")
g <- GiottoData::loadGiottoMini("visium")
g2 <- run<Tool>(g)
expect_giotto_method(g, g2, slots = "cell_metadata",
    param_class = "<name>Param", fn = "run<Tool>", package = "GiottoConnect")
```
For a returned result: `slots = "none", result = res`. Fix every FAIL line
it prints. The help-page checks need the package installed, not
`devtools::load_all()`. Run the wrapper on a disk-backed object too (`environment.md`).

## Step 5: compare

Run the original tool directly on the same input. Report the maximum absolute
difference (values) or the adjusted Rand index (labels).

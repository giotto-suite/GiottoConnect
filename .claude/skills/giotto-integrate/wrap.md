# Rung 2: wrap the tool

The tool keeps running its own code. You write one file:
`GiottoConnect/R/tool-<name>.R`. Copy the structure of the closest example:

| Example | Shows |
|---|---|
| `R/tool-nnsvg.R` | R package (Bioconductor), result per feature |
| `R/tool-cellchat.R` | R package from GitHub, result returned (fits no slot) |
| `R/tool-ontrac.R` | Python command line tool, results to metadata and enrichment |
| `R/tool-scrublet.R` | Python package called from R code in a worker session |
| `R/tool-bayesspace.R` | clustering, labels per cell |

## Step 1: read the tool (keep it short)

Write down: inputs (expression? raw or normalized? coordinates? labels?),
outputs, the main function or command, its defaults, the paper (authors,
title, journal, year, DOI) and the version.

Run it twice on a few features without a seed. If results differ, add a
`seed` argument to the param.

## Step 2: the three pieces

1. **Param.** `setClass("<name>Param", contains = "<verb>Param")`, and a
   constructor `<name>Param()` that checks its arguments and ends with
   `newParam("<name>Param", ...)`: every argument goes into the `param` list,
   and `...` there takes coerced values (`k = as.integer(k)`). Pick the verb
   by what the tool returns:

   | Verb | Returns |
   |---|---|
   | `processData` | values of the same shape |
   | `filterData` | IDs to keep |
   | `reduceData` | an embedding |
   | `clusterData` | one label per cell |
   | `analyzeData` | tables, statistics, anything else |

   If GiottoClass has a family for the tool's job, extend the family instead
   of the verb's base class, and return the family's result columns plus the
   tool's own (`R/tool-nnsvg.R` and `R/tool-sparkx.R` extend
   `spatAutoCorParam`). `markersParam` (MAST) and `cccParam` (CellChat) have
   no shared result table yet; their tools return their own columns. Only family classes defined in GiottoGenerics can
   be extended here; GiottoConnect does not import Giotto.

   A spatial domain tool (labels that use the spatial network or grid)
   extends `spatialDomainParam`, which carries the `param` list and the
   `$` / `$<-` accessors, and sets its method on `clusterData`
   (`R/tool-bayesspace.R`). A clustering tool without the spatial context
   extends `bluster::BlusterParam`.

   To make the tool selectable in a Giotto task command
   (`spatialAutoCor(param = )`, `findSpatialDomains(param = )`), also add a
   method on `giotto` that only reads the tool's inputs and returns the
   table (`R/tool-nnsvg.R`, `R/tool-bayesspace.R`).

   **Declare it** after the `setClass()`, so GiottoLens, agents and family
   selectors (`spatAutoCorParam(method = "<name>")`) find it:
   ```r
   setMethod("paramInfo", "<name>Param", function(x, ...) declareParam(
       method = "<name>", label = "<Tool>",
       description = "<what it does, one or two sentences> (<paper>)."))
   ```
   What a declaration needs is GiottoGenerics' rule (`?validateParam`):
   the constructor, called with no arguments, returns the class with its
   arguments kept in the `param` list; arguments without a default go in
   `spec = list(required = ...)`. Add `expect_giotto_param("<name>Param")`
   to the tool's tests.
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

Python runs in a worker R session with its own environment, never conda.
A command line program (as `R/tool-ontrac.R`):
```r
run <- GiottoUtils::py_run_cli("<program>", args = args,
    requirements = "<pkg>==<version>", python_version = ">=3.10,<3.13",
    log_file = file.path(out, "<tool>.log"))
```
A Python package used from R code (as `R/tool-scrublet.R`):
```r
res <- GiottoUtils::py_run(.<tool>_worker, args = list(path = input_file),
    requirements = "<pkg>==<version>", name = "<tool>")
```
The worker function gets its data only through `args` (pass files, not
large objects) and reaches packages with `::`. Keep `attr(res, "py_versions")`
and record it with the param:
`update_giotto_params(gobject, description = "_<tool>", attachments = list(param = param, py_versions = attr(res, "py_versions")))`.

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

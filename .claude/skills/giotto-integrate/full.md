# Rung 3: full integration

The method becomes part of core Giotto and scales through GiottoDisk. This
rung touches more than one repository: make one pull request per repository,
each on its own branch.

## Choose the form

1. **Native.** The method is a short combination of steps Giotto already has
   (a spatial network, PCA, clustering) plus a little new math.
   - One file `Giotto/R/<method>.R`.
   - A **descriptive** name, not the tool's (`runNeighborhoodPCA()`, not
     `runBanksy()`), so a rung-2 wrapper of the original can sit beside it.
   - Example: `Giotto/R/neighborhood-pca.R` (BANKSY).
2. **Engine package.** The computation is large, useful on its own, or
   written by other authors.
   - The engine is its own small R package with no Giotto dependency, in
     Giotto's `Suggests`.
   - Giotto adds the param, the verb method and the wrapper.
   - Examples: `Giotto/R/hmrf.R` (spatialHMRF), `Giotto/R/deconv-param.R`
     (spatialDWLS).

## The param seam

Make the backend swappable, never hard-wired:

- A virtual param class per job, concrete classes per engine:
  `setClass("deconvParam", contains = c("VIRTUAL", "analyzeParam"))` and
  `setClass("dwlsDeconvParam", contains = "deconvParam")`.
- A factory `deconvParam(method = "DWLS", ...)` that returns the concrete
  class.
- `@exportClass` the classes so other packages can add methods.
- Pattern: `Giotto/R/pca-param.R`.

## The disk-backed path

The same param must run on a GiottoDisk-backed object. GiottoDisk adds a
method for the **same** param on its store class; Giotto does not change.

- Example: `GiottoDisk/R/stream-deconv.R`, which defines
  `analyzeData(parquetExprBase, dwlsDeconvParam)`. It streams the store
  window by window and calls `spatialDWLS::dwls_stream()`.
- In the Giotto wrapper, pass the store through when the matrix is on disk:
  ```r
  m <- getExpression(g, spat_unit = spat_unit, feat_type = feat_type,
      output = "exprObj")[]
  if (inherits(m, "dataStore")) { x <- m } else { x <- as.matrix(m) }
  ```
  (see `runNeighborhoodPCA()` in `Giotto/R/neighborhood-pca.R`).
- Writing the GiottoDisk method is GiottoDisk work. Follow its
  `giottodisk-method` skill and `AGENTS.md` exactly. It goes in its own pull
  request so it can be reverted alone.
- Engine package: expose a windowed entry point (as `spatialDWLS::dwls_stream()`) so
  GiottoDisk can feed it one window at a time.

## Credit and parity

- `methodCitation()` on the param, as in `wrap.md`.
- The help page names the original method and paper, asks users to cite it,
  says how this version differs, and gives the parity result.
- Parity: same input, same settings, original vs native. Report the maximum
  absolute difference, correlation or adjusted Rand index. A native version
  that does not reproduce the original is not done.
- Then compare in memory vs disk-backed on the same data. They must agree.

## Checks

```r
expect_giotto_method(g, g2, slots = "dimension_reduction",
    param_class = "<name>Param", fn = "run<Name>", package = "Giotto")
```
Run on a mini in memory and on a disk-backed mini (`environment.md`).
Measure time and memory on a larger dataset only after both pass, and keep
those runs outside the package.

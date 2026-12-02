# Rung 3: full integration

The method becomes part of core Giotto and scales through GiottoDisk. Where
each piece goes and the rules for it are in `../Giotto/AGENTS.md` ("Where
things go", "Rules for methods"). Read it first. This file lists the steps.
Make one pull request per repository, each on its own branch.

## Steps

1. **Choose the form** (`../Giotto/AGENTS.md`, "Where things go"): native in
   Giotto when the method is a short combination of existing steps, an engine
   package when the computation is large or written by others.
2. **Find the param family.** Look for an existing virtual param that does the
   same job and add a concrete class to it:
   ```sh
   grep -n 'contains = c("VIRTUAL"' ../GiottoClass/R/*.R ../Giotto/R/*.R
   ```
   Examples: `../Giotto/R/pca-param.R`, `../Giotto/R/deconv-param.R`,
   `../Giotto/R/spatautocor-param.R` (its family class is in
   `../GiottoClass/R/classes-utils.R`). Families that other packages extend
   live in GiottoClass, without methods; a family method that does one
   engine's arithmetic goes on that engine's class, never on the family.
   Start a new family only when none fits.
3. **Write the verb method on plain data** (matrix, data.frame) and the
   `run<Name>()` wrapper. In the wrapper, pass a disk-backed matrix on
   instead of loading it:
   ```r
   m <- getExpression(g, spat_unit = spat_unit, feat_type = feat_type,
       values = "normalized", output = "exprObj")[]
   x <- if (is.null(feats)) m else m[feats, ]
   # a disk store stays on disk; GiottoDisk's method for the param streams it
   if (!inherits(m, "dataStore")) x <- as.matrix(x)
   res <- analyzeData(x, param)
   ```
   (`runNeighborhoodPCA()` in `../Giotto/R/neighborhood-pca.R` does this.)
4. **The disk-backed method** is a method for the same param on GiottoDisk's
   store class, as `../GiottoDisk/R/stream-deconv.R` defines
   `analyzeData(parquetExprBase, dwlsDeconvParam)`. Follow GiottoDisk's
   `giottodisk-method` skill and `AGENTS.md`. It goes in its own pull request.
   An engine package exposes a windowed entry point (as
   `spatialDWLS::dwls_stream()`) for it.
5. **Compare** on the same input, with the same settings:
   - native vs the original method: maximum absolute difference, correlation
     or adjusted Rand index;
   - in memory vs disk-backed: the results must agree.
   Scripts go in `examples/<name>_comparison/`, outside the package.
6. **Check** on a mini in memory and on a disk-backed mini
   (`environment.md`):
   ```r
   expect_giotto_method(g, g2, slots = "<slot>",
       param_class = "<name>Param", fn = "run<Name>", package = "Giotto")
   ```
   Measure time and memory on a larger dataset only after both pass.

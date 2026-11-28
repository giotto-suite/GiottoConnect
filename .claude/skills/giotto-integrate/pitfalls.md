# Pitfalls: check every item before you finish

Tests can pass while the result is spatially wrong. Run these checks on the
giotto object `g` after your change.

## Spatial sanity

1. **Cell IDs agree** across expression, locations and metadata:
   ```r
   ex <- getExpression(g, spat_unit = su, feat_type = ft, output = "matrix")
   sl <- getSpatialLocations(g, spat_unit = su, output = "data.table")
   stopifnot(setequal(colnames(ex), sl$cell_ID),
       setequal(sl$cell_ID, pDataDT(g, spat_unit = su)$cell_ID))
   ```
   A tool may rename, reorder or drop cells. Join on IDs, never on row order.
2. **Units.** Coordinates can be microns or pixels, and the tool may expect
   the other. Compare the median nearest-neighbour distance with what the
   technology implies (Visium spots are 100 µm apart; a cell is about 10 µm).
   The `visium` mini gives about 137: its coordinates are pixels.
   ```r
   xy <- as.matrix(sl[, c("sdimx", "sdimy")])
   xy <- xy[sample(nrow(xy), min(nrow(xy), 500L)), ]
   dd <- as.matrix(dist(xy)); diag(dd) <- Inf
   median(apply(dd, 1, min))   # median nearest-neighbour distance
   ```
3. **Y direction.** Some tools and image rows count y downwards (Seurat FOV,
   most image formats). Plot before and after with `spatPlot2D(g)`; a mirrored
   tissue means a flipped y.
4. **Extents overlap.** Polygons, points and images must cover the cell
   locations:
   ```r
   range(sl$sdimx); range(sl$sdimy)
   ext(getPolygonInfo(g, name = su))
   ```
5. **Gene IDs vs symbols.** Check that the tool's feature names match
   `rownames(ex)` (e.g. `ENSG...` vs `CD3E`). Count the overlap; a small
   overlap means a mismatch.
6. **Input changed in place.** Some tools modify their input. Compare the
   expression and locations before and after the call; they must be
   identical.

## Disk safety

A giotto object can be disk-backed (GiottoDisk). Code that works on a small
in-memory object can load a whole large dataset into memory.

1. Never call `as.matrix()`, `[]` or `[,]` on a whole disk-backed expression
   matrix. Check first:
   ```r
   m <- GiottoClass::getExpression(g, output = "exprObj")[]
   inherits(m, "dataStore")   # TRUE means disk-backed
   ```
2. Read through accessors and verbs; select the features you need first.
3. Run the wrapper on a disk-backed mini (`environment.md`). It must finish
   and give the same result as in memory.
4. If the tool needs a full in-memory matrix, say so in the help page and
   stop with a clear message for disk-backed objects. Do not load silently.

## R traps

- GiottoConnect does not attach data.table: subset with a comma
  (`dt[i, ]`, `dt[dt$col == x, ]`); `dt[col == x]` fails.
- Numeric-looking labels (Leiden clusters) are numbers: convert them with
  `as.factor()` before using them as categories.
- A wrapper that calls another `run*()` wrapper: run the inner one inside
  `GiottoUtils::gwith_options(list(giotto.update_param = FALSE), ...)` and
  record one history entry yourself.
- `match.arg()`: the default must be the first of the choices.

# Where results go in a giotto object

A giotto object holds data per **spatial unit** (`spat_unit`, e.g. `"cell"`)
and **feature type** (`feat_type`, e.g. `"rna"`). Get the defaults with
`set_default_spat_unit()` and `set_default_feat_type()`.

## Reading inputs

| Need | Call |
|---|---|
| expression, features x cells | `getExpression(g, spat_unit, feat_type, values = "normalized", output = "matrix")` (`values = "raw"` for counts) |
| expression, possibly disk-backed | `getExpression(..., output = "exprObj")[]` |
| coordinates | `getSpatialLocations(g, spat_unit, output = "data.table")`: columns `cell_ID`, `sdimx`, `sdimy` |
| cell metadata | `pDataDT(g, spat_unit, feat_type)` |
| feature metadata | `fDataDT(g, spat_unit, feat_type)` |
| an embedding | `getDimReduction(g, spat_unit, feat_type, reduction_method = "pca", name = "pca", output = "matrix")` |
| spatial network | `getSpatialNetwork(g, spat_unit, name, output = "networkDT")`: columns `from`, `to`, `distance`, `weight` |
| network names | `list_spatial_networks_names(g, spat_unit)` |

## Writing results

| Result | Write with |
|---|---|
| label or value per cell | `addCellMetadata(g, spat_unit, feat_type, new_metadata = dt, by_column = TRUE, column_cell_ID = "cell_ID")` |
| value per feature | `addFeatMetadata(g, spat_unit, feat_type, new_metadata = dt, by_column = TRUE, column_feat_ID = "feat_ID")` |
| cells x dimensions | `x <- createDimObj(coordinates = m, name, spat_unit, feat_type, method, reduction = "cells")` then `g <- setDimReduction(g, x)` |
| cells x categories (proportions) | `x <- createSpatEnrObj(enrichment_data = dt, name, spat_unit, feat_type, method)` then `g <- setSpatialEnrichment(g, x)`; `dt` has a `cell_ID` column |
| features x cells values | `x <- createExprObj(m, name, spat_unit, feat_type)` then `g <- setExpression(g, x)` |
| a graph between cells (expression) | `setNearestNetwork()` |
| a spatial graph | `setSpatialNetwork()` |
| anything else (tables between groups, models, tool objects) | return it from the wrapper; leave the object unchanged |

Rules:

- Never invent a spatial unit or feature type to store a result.
- Extra information about a stored result goes in that object's `misc`
  (e.g. per-cluster scores of an enrichment).
- Never store a copy of the expression matrix or the tool's own object.

## Recording the run

The wrapper ends with:
```r
gobject <- update_giotto_params(gobject, description = "_<name>",
    attachments = list(param = param))
```
This stores the param (settings only, never data) in the history and shows
the paper once per session. `GiottoClass::objCitations(g)` lists it.

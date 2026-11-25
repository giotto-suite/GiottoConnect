# Rung 1: convert, run, bring back

Use the converters in GiottoConnect. Usually no new package code is needed.

## Converters

| Ecosystem | Giotto → it | it → Giotto |
|---|---|---|
| Seurat v5 | `giottoToSeurat(g, spat_unit, feat_type)` | `seuratToGiotto(s)` |
| AnnData | `giottoToAnnData(g, file, spat_unit, feat_type)` | `anndataToGiotto(path)` |
| SpatialExperiment / SFE | `giottoToSpatialExperiment(g, spat_unit, feat_type)` | `spatialExperimentToGiotto(x)` |

Each export converts **one** spatial unit and feature type. No python is
needed for any of them.

## Steps

1. Export:
   ```r
   s <- giottoToSeurat(g, spat_unit = "cell", feat_type = "rna")
   ```
2. Check the export:
   ```r
   rb <- readbackCheck(g, s)
   rb[rb$status == "UNDECLARED", ]   # must be empty
   ```
3. Run the tool on `s` exactly as its own documentation says.
4. Bring the result back. Two cases:
   - The tool returns an updated object with results in standard places
     (metadata columns, reductions, graphs): convert the whole object back with
     `seuratToGiotto(s)` and check what came back with
     `mappingProvenance(g2)`.
   - The tool returns a table: add it to the **original** giotto object with
     the setter from `object-model.md`, matching on cell IDs.
5. Check the pitfalls (`pitfalls.md`), above all cell IDs and coordinates.

## When a result does not come back

`mappingProvenance(g2)$losses` lists what a mapping dropped on purpose. If the
tool's result sits in a place no mapping reads:

- Do not write a new converter function. Converters are mapping files.
- Add the place to the mapping in `inst/mappings/<id>.yaml`, then run:
  ```sh
  Rscript inst/scripts/verify_mapping.R <id>
  ```
  It must report no FAIL.
- Read `AGENTS.md`, sections "Changing mappings or the contract" and
  "Mapping engine: invariants", before editing a mapping.

## Deliverable

For a one-off analysis: a script outside the package (e.g.
`examples/<tool>_comparison/run.R`) with the four steps above.
For a mapping change: the edited YAML, its re-stamped `.profile.json`, and a
test in `tests/testthat/`.

If users will repeat this round trip, move to rung 2 (`wrap.md`).

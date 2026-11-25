# Environment: test data, install, document

## Options before loading data

Without conda (the normal case), set these first or loading test data fails:
```r
options(giotto.has_conda = FALSE, giotto.use_conda = FALSE,
    giotto.no_python_warn = TRUE)
```

## Small test objects (in memory)

```r
g <- GiottoData::loadGiottoMini("visium")   # 624 spots, "leiden_clus", "hvf"
g <- GiottoData::loadGiottoMini("vizgen")   # use spat_unit = "aggregate"
```
`seqfish` has no normalized values: run `normalizeGiotto()` first.

## A disk-backed test object

```r
d <- GiottoData::getSpatialDataset("xenium_mini_lung_ffpe",
    directory = tempfile())
g <- Giotto::createGiottoXeniumObject(d, load_images = NULL,
    backend = GiottoDisk::sourceCreate(tempfile(), type = "gDirSource"))
```
Needs GiottoDisk installed. Check that it is disk-backed:
```r
m <- GiottoClass::getExpression(g, output = "exprObj")[]
inherits(m, "dataStore")   # TRUE
```
Write `GiottoClass::getExpression()` in scripts. Building a disk-backed object
can attach the `future` package, whose own `getExpression()` then hides
GiottoClass's.

## Install and document

From the package directory:
```sh
Rscript -e 'roxygen2::roxygenise()'
R CMD INSTALL --no-multiarch .
```
- Use roxygen2 8.0.0. Other versions rewrite unrelated help pages.
- After documenting, undo changes to `man/*.Rd` files and `DESCRIPTION`
  `Collate:` that are not yours: `git checkout -- <file>`.

## Tests

```sh
Rscript -e 'devtools::test(filter = "tool-<name>")'
```
- Offline tests (argument building, parsing small fake outputs) always run.
- Tests that run the real tool: `skip_if_not_installed("<pkg>")`; slow ones
  also `skip_if(Sys.getenv("GIOTTOCONNECT_TOOL_TESTS") == "")`.

## Git

Work on a new branch. Do not push or open a pull request unless asked.

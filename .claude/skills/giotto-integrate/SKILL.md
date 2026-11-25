---
name: giotto-integrate
description: Connect an external spatial-omics tool, method or ecosystem to the Giotto Suite. Use when asked to add, wrap, connect, port or reimplement a tool (e.g. "run CellChat on a giotto object", "add SPARK-X to Giotto", "native version of BANKSY").
---

# Integrate a tool with the Giotto Suite

Pick the lowest rung that does the job. Do not explore the whole Suite; the
files named here are enough.

## Step 0: is this a tool at all?

Is the request "read the raw output files of a technology or instrument"
(Xenium, CosMx, Visium, a new file format)?

- **Yes:** stop and tell the user. Readers are core Giotto work
  (`Giotto/R/convenience_*.R`, `GiottoDisk/R/convenience-*.R` and
  GiottoDisk's `giottodisk-method` skill), not an integration.
- **No:** go on.

## Step 1: choose the rung

Answer in order. Take the first "yes".

1. Does the tool run on a Seurat, AnnData (`.h5ad`), SpatialExperiment or
   SpatialFeatureExperiment object, **and** is a one-off analysis enough?
   → **Rung 1: convert.** Read `convert.md`.
2. Do users need the tool inside Giotto workflows (results stored in the
   giotto object, repeatable), **and** does it run fine on the data sizes in
   question?
   → **Rung 2: wrap.** Read `wrap.md`.
3. Do many users need it **and** does the original fail at the sizes that
   matter (too slow, too much memory)?
   → **Rung 3: full integration.** Read `full.md`.

If none fits, stop and ask the user which rung they want.

Move up only when a rung's limit is reached:

- 1 → 2: users repeat the same round trip, or the results must stay in Giotto.
- 2 → 3: the wrapper fails at the sizes users need.

## Always read

- `object-model.md`: where results go in a giotto object.
- `pitfalls.md`: spatial and disk traps. Check every item before you finish.
- `environment.md`: how to load test data, install and document.

## Rules for every rung

1. Never add a tool to `Imports`. Check it when the function runs:
   `package_check("<pkg>", repository = "CRAN")` (or `"Bioc"`,
   `"github:owner/repo"`).
2. Credit the original method: its paper in `@references` with `\doi{}`, the
   sentence "If you use it, please cite the original paper", and a
   `methodCitation()` method for the param (see `wrap.md`).
3. Read the giotto object only through accessors (`getExpression()`,
   `getSpatialLocations()`, ...) and write only through setters. Never use `@`.
4. Change only the new file(s), `NAMESPACE`, `man/`, `NEWS.md` and tests.
5. Compare against the original tool on the same input. Keep comparison
   scripts outside the package (`examples/<tool>_comparison/`).

## Done means

- `readbackCheck()` (rung 1) or `checkGiottoMethod()` (rungs 2, 3): no FAIL.
- The result matches the original tool (report the numbers).
- `pitfalls.md` checked; tests pass and skip without the tool.

# Idea: loose ends in the config wrapping and the geoms

- **Status:** open (2026-12-05). Found while reviewing the generated
  `ARRAY_SLOTS`. None was reproduced as a user-facing failure.

## The array-slot generator

- `kinds()` in `scripts/array-slots.mjs` reads an `allOf` slot as any kind,
  and any kind never counts as a collision. Today only `field` slots use
  `allOf`, and none is an array. A future bare-string slot written with
  `allOf` under an array slot's name would be wrapped.
- Slots the schema leaves untyped are on neither list: `samples`,
  `subadapters`, `bedLocations`, `features`, `assemblyNameToPanSN`. One MAF
  `samples` value reaches the engine bare.
- `json_arrays()` wraps by name at any depth, so a map whose keys are user
  names (rows, samples, lanes) is wrapped wherever a key matches a slot.
  `jbrowse_rows()` keeps its maps as named vectors, which `json_arrays()`
  leaves alone, but a plain `list(labels = list(values = ...))` written by
  hand still hits it.

## Smaller

- `test-result.R`'s logical `NA` case passes with or without the fix; only
  the integer and double cases pin it.
- `show.legend = FALSE` on a ggjbrowse geom is ignored with a warning, and
  `jbrowse_height()` refuses any figure but a `jbrowse_stack()`.

## Declined

- Strand as `"+"`/`"-"` in the tables: the display config speaks 1 and -1,
  so the table would disagree with the config that produced it.

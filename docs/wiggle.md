# Quantitative tracks

`jbrowse_wiggle()` reads a BigWig, a `.bedGraph` or an indexed `.bedGraph.gz`
through JBrowse's quantitative display: the
bins the file serves at that zoom, the marks the display draws from them, and
the score axis it autoscales to. `display` takes its settings (`mark`,
`y`, `extent`, `color`, `scales`, ...), and `width` picks the zoom
level that answers ([bars, a line and density](gallery.md#conservation)).
`w$y_scale` is the score axis, which `scale_y_jbrowse(w)` draws.

- A `MultiWiggleAdapter` config draws a row per source in `w$sources`' order.
  Reorder or filter that table to rearrange them; filtering drops the left-out
  sources' bins and marks ([twelve cell lines](gallery.md#dnase_rows)).
- `as.matrix(w)` is the matrix the display's "Cluster rows" clusters: a row
  per source, a column per pixel.
- `w$tree <- hclust(dist(as.matrix(w)), "average")` puts the rows in the
  tree's order, and `autoplot()` draws the tree beside them
  ([clustered](gallery.md#dnase_clustered)).

## A row per group

`display = list(rows = list(field = "group"))` draws a row per value of a
source attribute, here each subadapter's `group`, and overlays the sources
that share it, each in its own color:

```r
cells <- c("gm12878", "k562", "hepg2", "huvec", "hmec", "nhek")
tissue <- rep(c("blood", "liver"), each = 3)
dnase <- list(type = "MultiWiggleAdapter", subadapters = lapply(seq_along(cells),
  function(i) list(type = "BigWigAdapter", name = toupper(cells[i]),
    group = tissue[i],
    bigWigLocation = list(uri = e(sprintf("hbb_dnase_%s.bw", cells[i]))))))
w <- jbrowse_wiggle(dnase, "chr11:5,270,001-5,320,000",
  display = list(rows = list(field = "group")))
w$rows
autoplot(w)
```

- `w$rows` lists the rows drawn, top to bottom, and `w$rows_field` the field
  that lays them out: `"source"` for a row per source, `""` for one box every
  source shares.
- `marks$row` names a row by `rows$index`. Under a grouping field, reorder,
  relabel or filter `w$rows` to rearrange the rows; `rows$sort` and
  `rows$labels` in `display` do the same at the read. `w$sources`' order
  moves nothing there, and filtering it still drops its sources' marks. With
  a row per source the rows are `w$sources`, so rearrange that table instead.
- A tree's leaves are sources, so `w$tree` needs a row per source and is an
  error under a grouping field.

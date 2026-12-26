bw <- system.file("extdata", "volvox_microarray_posneg.bw",
  package = "ggjbrowse")
w <- jbrowse_wiggle(bw, "ctgA:1-50,000")

test_that("a BigWig region reads as the wiggle display scales and colors it", {
  expect_gt(nrow(w$bins), 100)
  expect_equal(nrow(w$marks), nrow(w$bins))
  expect_equal(w$mark, "bar")
  expect_lte(w$y_scale$domain[1], min(w$bins$score))
  expect_gte(w$y_scale$domain[2], max(w$bins$score))
  sides <- split(w$marks$color, w$marks$score < 0)
  expect_equal(lengths(lapply(sides, unique)), c(`FALSE` = 1, `TRUE` = 1))
  expect_false(identical(sides[[1]][1], sides[[2]][1]))
  pinned <- jbrowse_wiggle(bw, "ctgA:1-50,000",
    display = list(encoding = list(y = list(scale = list(domainMin = -50,
      domainMax = 300)))))
  expect_equal(pinned$y_scale$domain, c(-50, 300))
})

test_that("density keys its ramp as a bar beside the plot, and bars key none", {
  d <- jbrowse_wiggle(bw, "ctgA:1-50,000", display = list(mark = "rect"))
  expect_length(d$ramps, 1)
  ramp <- d$ramps[[1]]
  expect_equal(attr(ramp, "title"), "Score")
  expect_equal(attr(ramp, "labels"), as.character(d$y_scale$domain))
  expect_equal(range(ramp$offset), c(0, 1))
  expect_length(w$ramps, 0)
  keyed <- function(x) {
    g <- ggplot2::ggplotGrob(ggplot2::autoplot(x))
    !inherits(g$grobs[[which(g$layout$name == "guide-box-right")]], "zeroGrob")
  }
  expect_true(keyed(d))
  expect_false(keyed(w))
})

test_that("a zoomed-out min-max extent draws the max, mean and min bands on each side", {
  wide <- jbrowse_wiggle(bw, "ctgA:1-50,000", width = 100)
  expect_equal(length(unique(wide$marks$layer)), 6)
  expect_true(all(wide$bins$min <= wide$bins$score &
    wide$bins$score <= wide$bins$max))
  line <- jbrowse_wiggle(bw, "ctgA:1-50,000", width = 100,
    display = list(mark = "line"))
  band <- line$marks[line$marks$band, ]
  expect_gte(nrow(band), nrow(line$bins))
  expect_true(all(band$low <= band$score))
  expect_true(all(band$opacity < 1))
  layers <- ggplot2::ggplot_build(ggplot2::autoplot(line))$data
  expect_equal(nrow(layers[[1]]), nrow(band))
})

test_that("each plot type draws every mark", {
  for (mark in c("bar", "point", "line", "rect")) {
    x <- jbrowse_wiggle(bw, "ctgA:1-50,000", display = list(mark = list(
      type = mark, extent = "none")))
    built <- ggplot2::ggplot_build(ggplot2::autoplot(x))
    drawn <- sum(vapply(built$data[2:6], nrow, 1L))
    if (mark == "line") expect_gte(drawn, nrow(x$marks) * 2)
    else expect_equal(drawn, nrow(x$marks))
  }
})

test_that("a line changes color where it crosses the origin, not at the next point", {
  d <- data.frame(x = c(0, 10, 20), score = c(2, -2, -4), run = 0,
    color = c("blue", "red", "red"))
  cut <- cut_at_origin(d, 0)
  expect_equal(cut$x, c(0, 5, 10, 20))
  expect_equal(cut$score, c(2, 0, -2, -4))
  expect_equal(cut$color, c("blue", "red", "red", "red"))
  expect_identical(cut_at_origin(d[2:3, ], 0), d[2:3, ])
  apart <- d
  apart$run <- c(0, 1, 1)
  expect_identical(cut_at_origin(apart, 0), apart)
})

test_that("a stepped line's riser across the origin is cut there too", {
  line <- jbrowse_wiggle(bw, "ctgA:1-50,000", width = 100,
    display = list(mark = "line"))
  steps <- ggplot2::ggplot_build(ggplot2::autoplot(line))$data[[5]]
  at <- which(steps$y == 0)
  at <- at[at > 1 & at < nrow(steps) & steps$group[at - 1] == steps$group[at + 1]]
  expect_gt(length(at), 0)
  expect_true(all(steps$y[at - 1] * steps$y[at + 1] < 0))
  expect_equal(steps$colour[at], steps$colour[at + 1])
})

test_that("an empty region draws, whatever the plot type", {
  for (mark in c("bar", "line", "rect")) {
    empty <- jbrowse_wiggle(bw, "ctgA:1-1,000", display = list(mark = mark))
    empty$sources <- empty$sources[0, ]
    expect_equal(nrow(empty$marks), 0)
    expect_s3_class(ggplot2::ggplot_build(ggplot2::autoplot(empty)),
      "ggplot_built")
  }
})

test_that("a region with no bins draws beside its source", {
  empty <- jbrowse_wiggle(system.file("extdata", "gapdh_phylop100way.bw",
    package = "ggjbrowse"), "chr12:1-1,000")
  expect_equal(nrow(empty$bins), 0)
  expect_equal(nrow(empty$sources), 1)
  expect_s3_class(ggplot2::ggplot_build(ggplot2::autoplot(empty)),
    "ggplot_built")
})

test_that("a stepped line joins its bins, and a rule is labelled in its color", {
  x <- jbrowse_wiggle(bw, "ctgA:1-50,000", display = list(
    mark = list(type = "line", extent = "none"),
    encoding = list(y = list(rules = list(
      list(value = 500, label = "gain"), list(value = 0))))))
  expect_equal(x$rules$label, c("gain", ""))
  expect_equal(as.character(x$rules$color), c("#787878", "#787878"))
  built <- ggplot2::ggplot_build(ggplot2::autoplot(x))
  path <- built$data[[5]]
  expect_equal(length(unique(path$group)), 1)
  expect_equal(path$x[2], path$x[3])
  labels <- built$data[[9]]
  expect_equal(labels$label, "gain")
})

test_that("one rule, a number or a named list, reads as the list of rules", {
  rules <- function(y) jbrowse_wiggle(bw, "ctgA:1-50,000",
    display = list(encoding = list(y = list(rules = y))))$rules
  expect_equal(rules(500)$value, 500)
  expect_equal(rules(list(value = 500, label = "gain"))$label, "gain")
})

test_that("a BigWig stacks over reads as one of the track's tracks", {
  bam <- system.file("extdata", "volvox-sorted.bam", package = "ggjbrowse")
  reads <- jbrowse_alignments(bam, "ctgA:1,001-6,000")
  track <- jbrowse_stack(jbrowse_wiggle(bw, "ctgA:1,001-6,000"), reads)
  expect_equal(length(track$patches$plots) + 1, 3)
})

test_that("the score axis takes the display's log or symlog transform", {
  axis <- function(type) {
    w <- jbrowse_wiggle(bw, "ctgA:1-50,000",
      display = list(encoding = list(y = list(scale = list(type = type)))))
    scale_y_jbrowse(w)$get_transformation()$name
  }
  expect_equal(axis("log"), "log-10")
  w <- jbrowse_wiggle(bw, "ctgA:1-50,000",
    display = list(encoding = list(y = list(scale = list(type = "symlog")))))
  expect_equal(scale_y_jbrowse(w, name = "Score")$name, "Score")
  expect_equal(scale_y_jbrowse(w, name = "Score")$get_transformation()$name,
    "symlog")
  expect_equal(axis("symlog"), "symlog")
  expect_equal(axis("linear"), "identity")
})

test_that("a row layout packs its sources into the display's height, a slice each with no gap", {
  bw <- normalizePath(system.file("extdata", "volvox_microarray_posneg.bw",
    package = "ggjbrowse"))
  multi <- function(n) list(type = "MultiWiggleAdapter",
    subadapters = lapply(seq_len(n), function(i) list(type = "BigWigAdapter",
      name = sprintf("s%03d", i), bigWigLocation = list(uri = bw))))
  w <- jbrowse_wiggle(multi(120), "ctgA:1-50,000",
    display = list(mark = "rect"))
  expect_true(w$row_layout)
  expect_equal(jbrowse_stack(w)$patches$layout$heights, w$height)
  p <- autoplot(w)
  expect_null(p$facet$params$rows)
  tiles <- ggplot2::layer_data(p, 3)
  expect_setequal(unique(tiles$ymin), 0:119)
  expect_equal(tiles$ymax - tiles$ymin, rep(1, nrow(tiles)))
  expect_s3_class(p$theme$axis.text.y, "element_blank")
  two <- autoplot(jbrowse_wiggle(multi(2), "ctgA:1-50,000"))
  expect_false(inherits(two$theme$axis.text.y, "element_blank"))
  lines <- jbrowse_wiggle(multi(3), "ctgA:1-50,000",
    display = list(mark = "line"))
  path <- ggplot2::layer_data(autoplot(lines), 5)
  expect_gt(nrow(path), 2 * nrow(lines$marks))
})

test_that("a row layout draws each rule inside its domain in every row, and density none", {
  bw <- normalizePath(system.file("extdata", "volvox_microarray_posneg.bw",
    package = "ggjbrowse"))
  multi <- list(type = "MultiWiggleAdapter", subadapters = lapply(1:3,
    function(i) list(type = "BigWigAdapter", name = sprintf("s%d", i),
      bigWigLocation = list(uri = bw))))
  ruled <- function(mark) jbrowse_wiggle(multi, "ctgA:1-50,000",
    display = list(mark = mark, encoding = list(y = list(
      scale = list(domainMax = 500),
      rules = list(list(value = 0, label = "zero"), list(value = 5000))))))
  bars <- ruled("bar")
  expect_true(bars$row_layout)
  expect_equal(bars$rules$value, c(0, 5000))
  p <- autoplot(bars)
  is_layer <- function(geom) vapply(p$layers, function(l)
    inherits(l$geom, geom), NA)
  lines <- ggplot2::layer_data(p, which(is_layer("GeomHline")))
  lim <- bars$y_scale$domain
  expect_equal(sort(lines$yintercept), 0:2 + (0 - lim[1]) / diff(lim))
  labels <- ggplot2::layer_data(p, which(is_layer("GeomText"))[1])
  expect_equal(labels$label, rep("zero", 3))
  expect_equal(nrow(ruled("rect")$rules), 0)
})

test_that("several regions share one score axis and color ramp", {
  loci <- c("ctgA:1-10000", "ctgA:20001-30000")
  d <- jbrowse_wiggle(bw, loci, display = list(mark = "rect"))
  m <- d$marks
  colors <- tapply(m$color, m$score, function(c) length(unique(c)))
  expect_true(all(colors == 1))
  expect_true(any(duplicated(m$score[!duplicated(m[c("score", "region")])])))
  expect_equal(as.numeric(attr(d$ramps[[1]], "labels")), d$y_scale$domain)
  alone <- jbrowse_wiggle(bw, loci[1], display = list(mark = "rect"))
  expect_equal(d$marks[d$marks$region == 1, c("start", "end", "score")],
    alone$marks[c("start", "end", "score")])
  expect_false(isTRUE(all.equal(d$y_scale$domain, alone$y_scale$domain)))
})

test_that("as.matrix() bins each source into the display's pixel columns", {
  sources <- list(type = "MultiWiggleAdapter", subadapters = lapply(1:3,
    function(i) list(type = "BigWigAdapter", name = paste0("rep", i),
      bigWigLocation = list(uri = normalizePath(bw)))))
  m3 <- jbrowse_wiggle(sources, "ctgA:1-50,000", display = list(mark = "rect"))
  m <- as.matrix(m3)
  expect_equal(dim(m), c(3, m3$width))
  expect_equal(rownames(m), c("rep1", "rep2", "rep3"))
  b <- m3$bins[m3$bins$source == "rep1", ]
  covering <- function(k) {
    from <- pmax(0, trunc(b$start / m3$bp_per_px))
    to <- pmax(trunc(b$end / m3$bp_per_px), from + 1)
    b$score[from < k & to >= k]
  }
  expect_equal(unname(m[1, c(1, 2, 400)]),
    vapply(c(1, 2, 400), function(k) mean(covering(k)), 0))
  two <- jbrowse_wiggle(sources, c("ctgA:1-10,000", "ctgA:20,001-30,000"),
    display = list(mark = "rect"))
  expect_equal(colnames(as.matrix(two))[c(1, two$width / 2 + 1)], c("ctgA:1", "ctgA:20001"))

  m3$tree <- stats::hclust(stats::dist(m + c(0, 5, 1)), "average")
  drawn <- on_axis(m3)
  leaves <- m3$tree$labels[m3$tree$order]
  expect_equal(drawn$sources$name, leaves)
  expect_equal(unique(drawn$marks$row[drawn$marks$source == leaves[1]]), 0)
  p <- autoplot(m3)
  trees <- Filter(function(l) inherits(l$geom, "GeomTree"), p$layers)
  expect_length(trees, 1)
  expect_no_error(ggplot2::ggplotGrob(p))
  m3$tree <- stats::hclust(stats::dist(m[1:2, ]))
  expect_error(autoplot(m3), "label it by x\\$sources\\$name")

  m3$tree <- NULL
  m3$sources <- m3$sources[2:3, ]
  expect_setequal(unique(on_axis(m3)$marks$source), c("rep2", "rep3"))
  expect_equal(rownames(as.matrix(m3)), c("rep2", "rep3"))
})

test_that("a mark narrower than a pixel draws a pixel wide", {
  sparse <- w
  sparse$marks <- w$marks[1, ]
  sparse$marks$end <- sparse$marks$start + 1
  drawn <- ggplot2::layer_data(ggplot2::ggplot(sparse) +
    geom_jbrowse_wiggle(), 2)
  expect_equal(drawn$xmax - drawn$xmin, w$bp_per_px)
  wide <- ggplot2::layer_data(ggplot2::ggplot(w) + geom_jbrowse_wiggle(), 2)
  expect_equal(wide$xmax - wide$xmin, w$marks$end - w$marks$start)
})

test_that("the result keeps the display's resolved config and summary", {
  expect_equal(w$display$type, "LinearWiggleDisplay")
  expect_equal(w$display$encoding$y$field, "score")
  expect_equal(jbrowse_wiggle(bw, "ctgA:1-50,000",
    display = list(encoding = list(y = list(field = "maxScore"))))$display$
    encoding$y$field, "maxScore")
})

test_that("a BigWig with no region reads whole, each contig it lists", {
  whole <- jbrowse_wiggle(bw)
  expect_equal(whole$regions[c("chrom", "start", "end")],
    data.frame(chrom = "ctgA", start = 0, end = 50001))
  expect_gt(nrow(whole$marks), 0)
})

test_that("a bar its axis clips carries the strip the display paints at the axis's edge", {
  clipped <- jbrowse_wiggle(bw, "ctgA:1-50,000",
    display = list(encoding = list(y = list(scale = list(domainMin = -20,
      domainMax = 20)))))
  m <- clipped$marks
  expect_equal(m$clip_side[m$score > 20], rep(1, sum(m$score > 20)))
  expect_equal(m$clip_side[m$score < -20], rep(-1, sum(m$score < -20)))
  expect_true(all(m$clip_side[abs(m$score) <= 20] == 0))
  expect_equal(clipped$clip_strip$px, 2)
  expect_match(clipped$clip_strip$color, "^#[0-9a-f]{6}$")
  expect_true(all(w$marks$clip_side == 0))
  strips <- ggplot2::layer_data(ggplot2::ggplot(clipped) +
    geom_jbrowse_wiggle(), 7)
  expect_equal(nrow(strips), sum(m$clip_side != 0))
  expect_true(all(strips$fill == clipped$clip_strip$color))
  top <- strips$ymax == 20
  expect_equal(sum(top), sum(m$clip_side > 0))
  expect_true(all(strips$ymin[top] > 19 & strips$ymin[top] < 20))
})

test_that("as.matrix() is NA where no bin covers a pixel", {
  gapdh <- system.file("extdata", "gapdh_phylop100way.bw",
    package = "ggjbrowse")
  empty <- jbrowse_wiggle(gapdh, "chr12:100,000,001-100,010,000")
  expect_equal(nrow(empty$bins), 0)
  m <- as.matrix(empty)
  expect_equal(dim(m), c(1, empty$width))
  expect_true(all(is.na(m)))
})

test_that("as.matrix() snaps a column count a few ulps short", {
  expect_equal(ncol(as.matrix(jbrowse_wiggle(bw, "ctgA:1-1,000",
    width = 228))), 228)
})

test_that("a threshold scale keys its bands", {
  banded <- jbrowse_wiggle(bw, "ctgA:1-50,000", display = list(encoding =
    list(color = list(scale = list(type = "threshold", domain = list("2"),
      range = list("#2166ac", "#b2182b"))))))
  expect_equal(banded$keys$scores$color, c("#2166ac", "#b2182b"))
  expect_equal(attr(banded$keys$scores, "title"), "Score")
  expect_equal(nrow(w$keys$scores), 0)
})

test_that("a mark's one-pixel floor is a pixel of the width it draws at", {
  sparse <- w
  sparse$marks <- w$marks[1, ]
  sparse$marks$end <- sparse$marks$start + 1
  drawn <- ggplot2::layer_data(ggplot2::ggplot(drawn_at(sparse,
    3 * w$width)) + geom_jbrowse_wiggle(), 2)
  expect_equal(drawn$xmax - drawn$xmin, w$bp_per_px / 3)
})

test_that("a MultiWiggleAdapter's bigWigs read as local paths", {
  cells <- c("gm12878", "k562")
  files <- system.file("extdata", sprintf("hbb_dnase_%s.bw", cells),
    package = "ggjbrowse")
  m <- jbrowse_wiggle(list(type = "MultiWiggleAdapter", bigWigs = files),
    "chr11:5,270,001-5,320,000")
  expect_equal(m$sources$name, paste0("hbb_dnase_", cells))
})

test_that("abutting bars of one color draw as one area, so no seam shows between them", {
  bars <- ggplot2::layer_grob(ggplot2::autoplot(w), 2)[[1]]
  m <- w$marks
  n <- nrow(m)
  areas <- 1 + sum(m$color[-1] != m$color[-n] | m$start[-1] > m$end[-n])
  expect_s3_class(bars, "polygon")
  expect_equal(length(unique(bars$id)), areas)
  expect_lt(areas, n / 10)
})

test_that("a row layout's bars draw an area per source, none joined across rows", {
  cells <- c("gm12878", "k562")
  files <- system.file("extdata", sprintf("hbb_dnase_%s.bw", cells),
    package = "ggjbrowse")
  m <- jbrowse_wiggle(list(type = "MultiWiggleAdapter", bigWigs = files),
    "chr11:5,270,001-5,320,000")
  bars <- ggplot2::layer_grob(ggplot2::autoplot(m), 2)[[1]]
  rows <- split(m$marks, m$marks$source)
  areas <- sum(vapply(rows, function(r) {
    n <- nrow(r)
    1 + sum(r$start[-1] > r$end[-n])
  }, numeric(1)))
  expect_equal(length(unique(bars$id)), areas)
})

bars_outline <- function(bars, coord = ggplot2::coord_cartesian(
  xlim = c(0, 3), ylim = c(0, 5), expand = FALSE)) {
  p <- ggplot2::ggplot(bars) +
    ggplot2::layer(geom = GeomJBrowseBars, stat = "identity",
      position = "identity", mapping = ggplot2::aes(xmin = xmin,
        xmax = xmax, ymin = ymin, ymax = ymax), params = list()) +
    coord
  g <- ggplot2::layer_grob(p, 1)[[1]]
  data.frame(x = as.numeric(g$x), y = as.numeric(g$y), id = g$id)
}

test_that("abutting bars outline their tops, then back along the origin", {
  o <- bars_outline(data.frame(xmin = 0:2, xmax = 1:3, ymin = 0,
    ymax = c(1, 4, 2) * 1.25))
  expect_equal(o$x * 3, c(0, 1, 1, 2, 2, 3, 3, 2, 2, 1, 1, 0))
  expect_equal(o$y * 5, c(1, 1, 4, 4, 2, 2, 0, 0, 0, 0, 0, 0) * 1.25)
})

test_that("a bar widened to a pixel over its neighbour shows the taller of the two", {
  o <- bars_outline(data.frame(xmin = c(0, 1), xmax = c(2, 3), ymin = 0,
    ymax = c(5, 1)))
  top <- o[seq_len(nrow(o) / 2), ]
  expect_equal(top$x * 3, c(0, 1, 1, 2, 2, 3))
  expect_equal(top$y * 5, c(5, 5, 5, 5, 1, 1))
})

test_that("flipped bars lie along the y axis", {
  o <- bars_outline(data.frame(xmin = 0:2, xmax = 1:3, ymin = 0,
    ymax = c(1, 4, 2)), ggplot2::coord_flip(xlim = c(0, 3),
      ylim = c(0, 5), expand = FALSE))
  expect_equal(range(o$y * 3), c(0, 3))
  expect_equal(range(o$x * 5), c(0, 4))
})

test_that("a bar a limit leaves NA is skipped, its neighbours drawn square", {
  o <- bars_outline(data.frame(xmin = 0:2, xmax = 1:3, ymin = 0,
    ymax = c(4, NA, 2)))
  expect_equal(sort(unique(round(o$x * 3, 6))), c(0, 1, 2, 3))
  expect_equal(length(unique(o$id)), 2)
  expect_setequal(round(o$y * 5, 6), c(0, 4, 2))
})

test_that("bars on a reversed x axis draw", {
  p <- ggplot2::autoplot(w) + ggplot2::scale_x_reverse()
  expect_s3_class(ggplot2::layer_grob(p, 2)[[1]], "polygon")
})

test_that("a log axis keeps the bars its zero floor sends to -Inf", {
  expect_warning(o <- bars_outline(data.frame(xmin = 0:2, xmax = 1:3,
    ymin = 0, ymax = c(1, 4, 2) * 1.25), ggplot2::coord_transform(
      y = "log10", xlim = c(0, 3), ylim = c(1, 5), expand = FALSE)),
    "infinite values")
  expect_equal(length(unique(o$id)), 1)
})

test_that("a row layout never joins one source's last bar to the next source's first", {
  cells <- c("gm12878", "k562")
  files <- system.file("extdata", sprintf("hbb_dnase_%s.bw", cells),
    package = "ggjbrowse")
  m <- jbrowse_wiggle(list(type = "MultiWiggleAdapter", bigWigs = files),
    "chr11:5,270,001-5,320,000", width = 300)
  m$marks$color <- m$marks$color[1]
  first <- m$marks$source == m$sources$name[1]
  last <- max(m$marks$start[first & m$marks$start < 5295000])
  m$marks <- m$marks[(first & m$marks$start <= last) |
    (!first & m$marks$start >= last), ]
  expect_true(m$row_layout)
  bars <- ggplot2::layer_grob(ggplot2::autoplot(m), 2)[[1]]
  y <- as.numeric(bars$y)
  in_one_row <- tapply(y, bars$id, function(v) all(v <= 0.5 + 1e-6) ||
    all(v >= 0.5 - 1e-6))
  expect_true(all(in_one_row))
})

test_that("a density cell reaches under the next cell of its row, which paints over it", {
  d <- jbrowse_wiggle(bw, "ctgA:1-50,000", display = list(mark = "rect"))
  cells <- ggplot2::layer_data(ggplot2::autoplot(d), 3)
  m <- d$marks[!d$marks$band, ]
  n <- nrow(m)
  expect_equal(nrow(cells), n)
  expect_equal(cells$xmax[-n], m$end[-1])
  expect_equal(cells$xmin, m$start)
  expect_equal(cells$xmax[n], m$end[n])
})

dnase_by_tissue <- function(display = NULL, mark = "bar") {
  cells <- c("gm12878", "k562", "hepg2", "huvec", "hmec", "nhek", "helas3",
    "a549", "mcf7", "hsmm", "hcm", "hct116")
  tissue <- rep(c("blood", "liver", "endothelium", "epithelium"), each = 3)
  files <- system.file("extdata", sprintf("hbb_dnase_%s.bw", cells),
    package = "ggjbrowse")
  jbrowse_wiggle(list(type = "MultiWiggleAdapter",
    subadapters = lapply(seq_along(cells), function(i) list(
      type = "BigWigAdapter", name = toupper(cells[i]), group = tissue[i],
      bigWigLocation = list(uri = files[i])))),
    "chr11:5,270,001-5,320,000", display = c(list(mark = mark), display))
}
by_group <- list(rows = list(field = "group"))
drawn_rows <- function(p, layer = 2) {
  d <- ggplot2::layer_data(p, layer)
  floor(pmin(d$ymin, d$ymax) + 1e-9)
}

test_that("a track grouped by rows$field reads a row per value, each mark in its value's row", {
  g <- dnase_by_tissue(by_group)
  expect_equal(g$rows_field, "group")
  expect_true(g$row_layout)
  expect_equal(g$rows, data.frame(index = 0:3,
    name = c("blood", "liver", "endothelium", "epithelium"),
    label = c("blood", "liver", "endothelium", "epithelium")))
  expect_equal(nrow(g$sources), 12)
  row_of <- tapply(g$marks$row, g$marks$source, unique)
  expect_equal(unname(c(row_of[g$sources$name])),
    match(g$sources$group, g$rows$name) - 1)
  expect_equal(length(unique(g$sources$color)), 12)
  expect_equal(unique(g$marks$color[g$marks$source == "K562"]),
    g$sources$color[g$sources$name == "K562"])
  expect_equal(dim(as.matrix(g)), c(12, g$width))

  each <- dnase_by_tissue()
  expect_equal(each$rows_field, "source")
  expect_equal(each$rows$name, each$sources$name)
  box <- dnase_by_tissue(list(rows = list(field = "")))
  expect_equal(box$rows, data.frame(index = 0L, name = "", label = ""))
  expect_false(box$row_layout)
  expect_equal(w$rows_field, "")
  expect_equal(nrow(w$rows), 1)
})

test_that("a grouped track draws a row per group, its sources overlaid in paint order", {
  g <- dnase_by_tissue(by_group)
  p <- autoplot(g)
  expect_equal(p$coordinates$limits$y, c(0, 4))
  expect_equal(p$scales$get_scales("y")$labels, g$rows$label)
  bars <- ggplot2::layer_data(p, 2)
  expect_equal(nrow(bars), nrow(g$marks))
  expect_equal(drawn_rows(p), 3 - g$marks$row)
  expect_equal(as.character(bars$fill), g$marks$color)
  expect_no_error(ggplot2::ggplotGrob(p))

  each <- autoplot(dnase_by_tissue())
  expect_equal(each$coordinates$limits$y, c(0, 12))
  expect_setequal(drawn_rows(each), 0:11)

  expect_warning(heatmap <- dnase_by_tissue(by_group, "rect"),
    "draws its sources on one strip")
  cells <- ggplot2::layer_data(autoplot(heatmap), 3)
  expect_setequal(cells$ymin, 0:3)
  lines <- ggplot2::layer_data(autoplot(dnase_by_tissue(by_group, "line")), 5)
  expect_equal(length(unique(lines$group)), 12)
  expect_true(all(lines$y >= 0 & lines$y <= 4))
})

test_that("a grouped track's rows draw in x$rows' order under its labels, and a row left out is not drawn", {
  g <- dnase_by_tissue(by_group)
  g$rows <- g$rows[c(4, 2), ]
  g$rows$label <- c("Epithelium", "Liver")
  p <- autoplot(g)
  expect_equal(p$coordinates$limits$y, c(0, 2))
  expect_equal(p$scales$get_scales("y")$labels, c("Epithelium", "Liver"))
  kept <- g$marks[g$marks$row %in% c(3, 1), ]
  expect_equal(nrow(ggplot2::layer_data(p, 2)), nrow(kept))
  expect_equal(drawn_rows(p), ifelse(kept$row == 3, 1, 0))
  filtered <- ggplot2::ggplot(g) +
    geom_jbrowse_wiggle(data = g$marks[g$marks$source == "HCT116", ])
  expect_equal(unique(drawn_rows(filtered)), 1)

  sorted <- dnase_by_tissue(list(rows = list(field = "group",
    sort = list("liver"), labels = list(blood = "Blood"))))
  expect_equal(sorted$rows$name[1], "liver")
  expect_equal(sorted$rows$label[sorted$rows$name == "blood"], "Blood")
  expect_equal(unique(sorted$marks$row[sorted$marks$source == "HUVEC"]), 0)
})

test_that("a grouped track's sources order nothing, and one left out takes its marks", {
  g <- dnase_by_tissue(by_group)
  before <- drawn_rows(autoplot(g))
  g$sources <- g$sources[rev(seq_len(nrow(g$sources))), ]
  expect_equal(drawn_rows(autoplot(g)), before)
  g$sources <- g$sources[g$sources$group != "blood", ]
  expect_false(any(g$marks$row == 0))
  p <- autoplot(g)
  expect_equal(p$coordinates$limits$y, c(0, 4))
  expect_setequal(drawn_rows(p), 0:2)
})

test_that("a grouped track draws each rule in every row", {
  g <- dnase_by_tissue(c(by_group, list(encoding = list(y = list(
    rules = list(list(value = 50)))))))
  p <- autoplot(g)
  lines <- ggplot2::layer_data(p, which(vapply(p$layers, function(l)
    inherits(l$geom, "GeomHline"), NA)))
  lim <- g$y_scale$domain
  expect_equal(sort(lines$yintercept), 0:3 + (50 - lim[1]) / diff(lim))
})

test_that("a bedGraph reads by its name, plain or bgzipped with its index", {
  dir <- withr::local_tempdir()
  plain <- file.path(dir, "x.bedGraph")
  writeLines(paste("ctgA", seq(0, 900, 100), seq(100, 1000, 100), 1:10,
    sep = "\t"), plain)
  read <- jbrowse_wiggle(plain, "ctgA:1-1,000")
  expect_equal(read$bins$score, 1:10)
  expect_equal(jbrowse_contigs(plain)$chrom, "ctgA")
  skip_if_not(nzchar(Sys.which("bgzip")) && nzchar(Sys.which("tabix")))
  system2("bgzip", c("-k", shQuote(plain)))
  zipped <- paste0(plain, ".gz")
  expect_error(jbrowse_wiggle(zipped, "ctgA:1-1,000"),
    "no TBI index beside it", class = "ggjbrowse_missing_file")
  system2("tabix", c("-p", "bed", shQuote(zipped)))
  expect_equal(jbrowse_wiggle(zipped, "ctgA:1-1,000")$bins, read$bins)
  file.rename(paste0(zipped, ".tbi"), file.path(dir, "elsewhere.tbi"))
  expect_equal(jbrowse_wiggle(zipped, "ctgA:1-1,000",
    index = file.path(dir, "elsewhere.tbi"))$bins, read$bins)
})

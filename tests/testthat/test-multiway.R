paf <- system.file("extdata", "volvox_all_vs_all.paf", package = "ggjbrowse")
gff <- system.file("extdata", "volvox.sort.gff3.gz", package = "ggjbrowse")
m <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox")

test_that("an all-vs-all PAF reads as the multi-way display stacks it", {
  expect_equal(nrow(m$lanes), 3)
  expect_equal(m$lanes$assembly[1], "volvox")
  expect_null(m$assemblies)
  expect_setequal(m$lanes$assembly[-1], c("volvox_ins", "volvox_del"))
  expect_equal(m$lanes$lane, 1:3)
  expect_true(all(m$ribbons$upper_lane < m$ribbons$lower_lane))
  expect_setequal(unique(m$ribbons$gutter), 1:2)
  expect_true(all(m$ribbons$alignment %in% seq_len(nrow(m$alignments))))
  expect_type(m$ribbons$color, "character")
  expect_true(all(m$segments$x2 >= m$segments$x1))
  expect_true(all(m$segments$x1 >= 0 & m$segments$x2 <= m$width))
  expect_match(m$lanes$locus[1], "^ctgA:1-50,001$")
  expect_equal(m$regions$axis, m$lanes$assembly)
  expect_equal(m$regions$assembly, m$lanes$assembly)
  expect_null(m$anchor)
  expect_equal(m$regions$axis[m$segments$region],
    m$lanes$assembly[m$segments$lane])
  expect_equal(m$regions$axis[m$ribbons$upper_region],
    m$lanes$assembly[m$ribbons$upper_lane])
  expect_equal(m$regions$axis[m$ribbons$lower_region],
    m$lanes$assembly[m$ribbons$lower_lane])
  expect_false(anyNA(m$blocks$region))
  expect_error(jbrowse_multiway(paf, "ctgA:1-50,001"), "anchor lane's assembly")
})

test_that("an anchor of two regions lays them out as a track over them does", {
  two <- jbrowse_multiway(paf, c("ctgA:1-20,000", "ctgA:25,001-50,001"),
    "volvox")
  anchor <- on_axis_of(two$regions, "volvox")
  expect_equal(nrow(anchor), 2)
  genes <- jbrowse_features(gff, c("ctgA:1-20,000", "ctgA:25,001-50,001"))
  expect_equal(anchor$offset, genes$regions$offset)
  expect_equal(two$segments$region[two$segments$lane == 1], 1:2)
  expect_equal(two$lanes$locus[1], "ctgA:1-20,000 ctgA:25,001-50,001")
  fig <- autoplot(two, above = genes)
  expect_equal(length(fig$patches$plots) + 1, 2)
})

test_that("the anchor takes loci, frames and GRanges, and refuses whole contigs", {
  frame <- jbrowse_multiway(paf, data.frame(chrom = "ctgA", start = 0,
    end = 50001), "volvox")
  expect_equal(frame$regions, m$regions)
  expect_error(jbrowse_multiway(paf, NULL, "volvox"),
    class = "ggjbrowse_bad_region")
  expect_error(jbrowse_multiway(paf, "ctgA", "volvox"), "no extent",
    class = "ggjbrowse_bad_region")
  expect_error(jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    lanes = c(volvox_del = "ctgA:x")), class = "ggjbrowse_bad_region")
})

test_that("assigning alignments drops their ribbons", {
  kept <- m
  kept$alignments <- m$alignments[1, ]
  expect_true(all(kept$ribbons$alignment == m$alignments$alignment[1]))
  expect_equal(nrow(kept$ribbons), sum(m$ribbons$alignment == 1))
  expect_equal(nrow(kept$segments), nrow(m$segments))
})

test_that("lanes draw in the order given, and a named lane pins its contig", {
  ordered <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    lanes = c("volvox_del", "volvox_ins"))
  expect_equal(ordered$lanes$assembly, c("volvox", "volvox_del", "volvox_ins"))
  one <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox", lanes = "volvox_ins")
  expect_equal(nrow(one$lanes), 2)
  expect_equal(unique(one$ribbons$gutter), 1)
  pinned <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    lanes = c(volvox_del = "ctgA"))
  expect_equal(pinned$lanes$chrom[2], "ctgA")
  mixed <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    lanes = c(volvox_del = "ctgA", "volvox_ins"))
  expect_equal(mixed$lanes$assembly, c("volvox", "volvox_del", "volvox_ins"))
  expect_equal(lane_choice(c(volvox_del = "ctgA", "volvox_ins"))$pins,
    list(list(lane = "volvox_del", refName = "ctgA")))
  expect_equal(lane_choice(list(a = "ctgA:11-20", b = NULL))$pins,
    list(list(lane = "a", refName = "ctgA", at = 15)))
})

test_that("the display's settings color the ribbons", {
  strand <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    display = list(ribbons = list(encoding = list(color = list(field = "strand")))))
  expect_equal(strand$keys$ribbons$label[1:2],
    c("Same orientation as lane above", "Lane sequence"))
  expect_equal(strand$display$ribbons$encoding$color$field, "strand")
  grey <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    display = list(ribbons = list(encoding = list(color = list(value = "grey")))))
  expect_equal(unique(as.character(grey$ribbons$color)), "#808080")
  expect_equal(grey$display$labels$lanes$placement, "above")
  expect_equal(grey$display$height, 240L)
  expect_true(grey$display$labels$name$show)
  expect_equal(grey$display$ribbons$mark$interpolate, "linear")
  expect_equal(grey$display$ribbons$encoding$color$value, "grey")
  faded <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    display = list(ribbons = list(encoding = list(opacity = list(value = 0.8)))))
  expect_equal(unique(faded$ribbons$alpha), 0.8)
  inverted <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    display = list(ribbons = list(filter = list(list(field = "strand", equal = -1)))))
  expect_equal(nrow(inverted$ribbons), 0)
  ordered <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    lanes = c("volvox_del", "volvox_ins"))
  expect_equal(unlist(ordered$display$rows$kept), c("volvox_del", "volvox_ins"))
  expect_null(grey[["field"]])
  expect_null(grey$curves)
})

test_that("the stack draws every lane and ribbon, with tracks over the anchor and bottom lanes", {
  p <- autoplot(m)
  built <- ggplot2::ggplot_build(p)
  expect_s3_class(built, "ggplot_built")
  polygons <- ggplot2::layer_data(p, 1)
  expect_equal(length(unique(polygons$group)), sum(!m$ribbons$thin))
  genes <- jbrowse_features(gff, m$lanes$locus[1],
    display = list(filter = "geneLike"))
  fig <- autoplot(m, above = genes)
  titled <- autoplot(m, above = list("volvox genes" = genes))
  expect_equal(titled$patches$plots[[1]]$labels$title, "volvox genes")
  expect_null(fig$patches$plots[[1]]$labels$title)
  expect_equal(length(fig$patches$plots) + 1, 2)
  expect_s3_class(fig$theme$axis.text.x, "element_blank")
  expect_s3_class(fig$patches$plots[[1]]$theme$axis.text.x, "element_blank")
  expect_equal(fig$patches$plots[[1]]$coordinates$limits$y, c(0, genes$height))
  expect_gt(jbrowse_height(fig), 1)
  bottom <- nrow(m$lanes)
  expect_gt(min(m$segments$x1[m$segments$lane == bottom]), 1)
  under <- jbrowse_features(gff, m$lanes$locus[bottom],
    display = list(filter = "geneLike"))
  band <- lane_band(under, m, bottom, "below")$plots[[1]]
  xlim <- ggplot2::ggplot_build(band)$layout$panel_params[[1]]$x.range
  expect_equal(xlim, c(0, m$width), tolerance = 1e-6)
  curved <- ggplot2::layer_data(autoplot(m, curves = TRUE), 1)
  expect_gt(nrow(curved), nrow(polygons))
  bumped <- m
  bumped$display$ribbons$mark$interpolate <- "bump"
  expect_equal(nrow(ggplot2::layer_data(autoplot(bumped), 1)), nrow(curved))
})

test_that("a lane's ruler labels only the ticks whose labels fit in the view", {
  x <- on_axis(m)
  at_edges <- x
  at_edges$ticks <- data.frame(lane = 1, bp = c(0, 25000, 50000), y = 0,
    x = c(0, m$width / 2, m$width))
  labels <- tick_labels(at_edges)
  expect_equal(labels$x, m$width / 2)
  expect_equal(labels$label, "25 kbp")
  drawn <- ggplot2::layer_data(autoplot(m), 7)
  expect_true(all(c("x", "label") %in% names(drawn)))
  expect_true(all(drawn$x > 0 & drawn$x < m$width))
})

test_that("a lane placing a comparable share on another contig names it", {
  x <- m
  x$lanes$also_on <- c("", "ctgB,ctgC", "")
  names <- lane_names(x)
  expect_match(names[2], "\nalso on ctgB, ctgC$")
  expect_false(any(grepl("also on", names[-2])))
})

# The PAF is reference-anchored: HG01361 aligns to GRCh38 alone, so a lane
# under HG00133 has no records, and a read of it fails.
test_that("an inversion draws as its records state it, its ribbons crossed", {
  inv <- jbrowse_multiway(
    system.file("extdata", "hprc_amylase.paf", package = "ggjbrowse"),
    "chr1:103,500,001-103,900,000", "GRCh38", lanes = "HG00133",
    display = list(ribbons = list(encoding = list(color = list(field = "strand")))))
  expect_true(any(inv$blocks$strand == -1))
  expect_false(any(inv$lanes$flipped))
  expect_true(all(inv$segments$x2 >= inv$segments$x1))
  r <- inv$ribbons[inv$ribbons$kind == "match", ]
  crossed <- sign(r$upper_x2 - r$upper_x1) != sign(r$lower_x2 - r$lower_x1)
  inverted <- inv$keys$ribbons$color[
    inv$keys$ribbons$label == "Inverted vs lane above"]
  expect_length(inverted, 1)
  expect_true(any(crossed))
  expect_equal(crossed, r$color == r$color[which(crossed)[1]])
  expect_s3_class(ggplot2::ggplot_build(autoplot(inv)), "ggplot_built")
})

test_that("an anchor contig or kept lane the file lacks is refused, not read empty", {
  expect_error(jbrowse_multiway(paf, "ctgZ:1-50,001", "volvox"),
    "ctgZ is not a contig", class = "ggjbrowse_missing_contig")
  expect_error(jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    lanes = "volvox_typo"), "no lane for")
})

test_that("lanes keep the row labels display sets beside them", {
  labelled <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    lanes = c("volvox_ins", "volvox_del"),
    display = list(rows = list(labels = list(volvox_ins = "ins"))))
  expect_equal(labelled$lanes$label, c("volvox", "ins", "volvox_del"))
})

test_that("genomes frames the anchor's window in its contig", {
  volvox <- jbrowse_assembly(system.file("extdata", "volvox.fa",
    package = "ggjbrowse"), name = "volvox")
  framed <- jbrowse_multiway(paf, "ctgA:40,001-50,001", "volvox",
    genomes = volvox)
  expect_lt(min(framed$blocks$x1), 0)
  expect_equal(min(jbrowse_multiway(paf, "ctgA:40,001-50,001",
    "volvox")$blocks$x1), 0)
})

test_that("a lane of alignments draws its sequence as a bar in the key's grey, the anchor a hairline", {
  expect_equal(m$segments$bar, m$segments$lane != 1)
  key <- m$keys$ribbons
  expect_equal(unique(m$segments$color[m$segments$bar]),
    key$color[key$label == "Lane sequence"])
  expect_equal(nrow(m$holes), 0)
  bars <- sequence_bars(on_axis(m))
  expect_equal(unique(bars$ymax - bars$ymin), m$glyph$sequenceBarPx)
})

test_that("a hole draws as a box in its lane's bar, and goes with the lane's segments", {
  holed <- m
  holed$holes <- data.frame(lane = c(2, 3), region = 1L, chrom = "ctgA",
    at = 1000, bp = 500, x1 = c(100, 200), x2 = c(120, 230),
    color = "#454545")
  boxes <- subset(sequence_bars(on_axis(holed)), color == "#454545")
  expect_equal(boxes$x1, c(100, 200))
  expect_equal(unique(boxes$ymax - boxes$ymin), m$glyph$sequenceBarPx)
  holed$segments <- subset(holed$segments, lane != 3)
  expect_equal(subset(sequence_bars(on_axis(holed)), color == "#454545")$x1,
    100)
})

bed_of <- function(...) {
  file <- tempfile(fileext = ".bed")
  writeLines(c(...), file)
  file
}

test_that("each lane draws the genes of its own file on its own sequence", {
  g <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox", genes = list(
    volvox = gff,
    volvox_ins = bed_of("ctgA\t1000\t3000\tone\t0\t+",
      "ctgA\t5000\t6000\ttwo\t0\t-")))
  ins <- g$genes[g$lanes$assembly[g$genes$lane] == "volvox_ins", ]
  expect_equal(ins$name, c("one", "two"))
  expect_equal(ins$dir, c(1, -1))
  seg <- g$segments[g$lanes$assembly[g$segments$lane] == "volvox_ins", ][1, ]
  per_px <- g$lanes$bp_per_px[ins$lane[1]]
  expect_equal(ins$x1, seg$x1 + (ins$start - seg$start) / per_px,
    tolerance = 1e-3)
  expect_true(all(g$gene_parts$gene %in% seq_len(nrow(g$genes))))
  expect_true("EDEN" %in% g$genes$name)
  expect_equal(g$regions$axis[ins$region], c("volvox_ins", "volvox_ins"))
  shapes <- gene_shapes(on_axis(g))
  expect_false(anyNA(shapes$y))
  expect_s3_class(autoplot(g), "ggplot")
  expect_gt(length(autoplot(g)$layers), length(autoplot(m)$layers))
})

test_that("a gene's name is whole at the view's edges, and else under its middle", {
  g <- on_axis(jbrowse_multiway(paf, "ctgA:1-50,001", "volvox", genes = list(
    volvox = bed_of("ctgA\t0\t100\tLONGNAME1\t0\t+",
      "ctgA\t24000\t26000\tmiddle\t0\t+",
      "ctgA\t49900\t50000\tLONGNAME2\t0\t+"))))
  names <- gene_names(g)
  edge <- names[match(c("LONGNAME1", "LONGNAME2"), names$name), ]
  expect_equal(edge$label_x, c(0, g$width))
  expect_equal(edge$hjust, c(0, 1))
  middle <- names[names$name == "middle", ]
  expect_equal(middle$label_x, (middle$x1 + middle$x2) / 2)
})

test_that("a block points the way its gene reads, and one with no strand nowhere", {
  g <- on_axis(jbrowse_multiway(paf, "ctgA:1-50,001", "volvox", genes = list(
    volvox = bed_of("ctgA\t1000\t9000\ta\t0\t+",
      "ctgA\t20000\t28000\tb\t0\t-", "ctgA\t40000\t48000\tc\t0\t."))))
  tip <- function(name) {
    s <- gene_shapes(g)
    d <- g$genes[g$genes$name == name, ]
    s <- s[s$x >= d$x1 - 0.01 & s$x <= d$x2 + 0.01, ]
    mid <- (d$y_top + d$y_bottom) / 2
    s$x[abs(s$y - mid) < 1e-6]
  }
  x <- function(name, column) g$genes[[column]][g$genes$name == name]
  expect_equal(tip("a"), x("a", "x2"))
  expect_equal(tip("b"), x("b", "x1"))
  expect_length(tip("c"), 0)
})

test_that("genes name their lanes, and a file without the lane's contig warns", {
  expect_error(jbrowse_multiway(paf, "ctgA:1-50,001", "volvox", genes = gff),
    "names each gene file by its lane's assembly")
  expect_error(jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    genes = c(nope = gff)), "nope")
  expect_warning(none <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    genes = list(volvox_ins = bed_of("chr9\t1\t50\tone\t0\t+"))),
    "no genes drawn on volvox_ins")
  expect_equal(nrow(none$genes), 0)
  expect_equal(length(autoplot(none)$layers), length(autoplot(m)$layers))
})

test_that("a spanned anchor's line ends at its span", {
  s <- jbrowse_multiway(paf, "ctgA:1-50,001", "volvox", display = list(
    rows = list(spans = list(volvox = "ctgA:1-20000"))))
  expect_equal(s$segments$end[s$segments$lane == 1], 20000)
})

test_that("genes colored by a field get their own key, and one color none", {
  bed <- bed_of("ctgA\t1000\t9000\ta\t0\t+", "ctgA\t20000\t28000\tb\t0\t-")
  read <- function(display) jbrowse_multiway(paf, "ctgA:1-50,001", "volvox",
    genes = list(volvox = bed), display = display)
  expect_null(read(NULL)$keys$genes)
  g <- read(list(encoding = list(color = list(field = "name",
    scale = list(type = "ordinal", domain = list("b", "a"),
      range = list("#0072b2", "#d55e00"))))))
  expect_equal(g$keys$genes$label, c("b", "a"))
  expect_equal(g$keys$genes$color, c("#0072b2", "#d55e00"))
  expect_equal(attr(g$keys$genes, "title"), "Gene name")
  expect_named(g$keys, c("genes", "ribbons"))
  expect_s3_class(autoplot(g), "ggplot")
})

test_that("the ribbon key names a value only two lower lanes' alignment has", {
  file <- withr::local_tempfile(fileext = ".paf")
  row <- function(query, target, kind) {
    paste(query, 1000, 0, 1000, "+", target, 1000, 0, 1000, 1000, 1000, 60,
      paste0("kd:Z:", kind), sep = "\t")
  }
  writeLines(c(row("B#1#c", "A#1#c", "first"), row("C#1#c", "B#1#c", "lower")),
    file)
  lanes <- c("A", "B", "C")
  stacked <- jbrowse_multiway(
    list(type = "PAFAdapter", pafLocation = list(uri = file),
      assemblyNames = as.list(lanes), attributeColumns = list("kd")),
    "c:1-1,000", "A", lanes = lanes[-1],
    display = list(
      rows = list(spans = as.list(setNames(rep("c:1-1000", 3), lanes))),
      ribbons = list(encoding = list(color = list(field = "kd",
        scale = list(type = "ordinal", domain = list("first", "lower"),
          range = list("#ff0000", "#0000ff")))))))
  expect_equal(stacked$ribbons$color, c("#ff0000", "#0000ff"))
  expect_equal(stacked$keys$ribbons$label[1:2], c("first", "lower"))
})

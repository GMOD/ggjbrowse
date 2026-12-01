paf <- system.file("extdata", "volvox_inv_indels.paf", package = "ggjbrowse")
gff <- system.file("extdata", "volvox.sort.gff3.gz", package = "ggjbrowse")
query <- "ctgA:1-49,186"
target <- "ctgA:1-50,001"
s <- jbrowse_synteny(paf, query, target)

test_that("contigs sort in natural order, however long their numbers run", {
  x <- c("s100000000000000", "chr10", "s9999999999999", "chr2", "chrX")
  expect_equal(x[natural_order(x)],
    c("chr2", "chr10", "chrX", "s9999999999999", "s100000000000000"))
})

test_that("a PAF reads as the synteny band lays out and colors it", {
  expect_equal(nrow(s$alignments), 7)
  expect_equal(sum(s$alignments$strand == -1), 2)
  expect_equal(s$assemblies, c("query", "target"))
  expect_equal(s$display$encoding$opacity$value, 0.25)
  expect_equal(unique(s$ribbons$kind), "match")
  expect_gt(nrow(s$ribbons), nrow(s$alignments))
  reversed <- s$alignments$strand[s$ribbons$alignment] == -1
  crosses <- (s$ribbons$query_start > s$ribbons$query_end) !=
    (s$ribbons$target_start > s$ribbons$target_end)
  expect_equal(crosses, reversed)
  expect_equal(unique(as.character(s$ribbons$color)), "#ff0000")
  expect_length(s$keys$ribbons$label, 0)
  expect_type(s$ribbons$color, "character")
  expect_equal(nrow(s$offscreen), 0)
})

test_that("the view's settings color by strand, set the opacity and hide the indels", {
  strand <- jbrowse_synteny(paf, query, target,
    display = list(encoding = list(color = list(field = "strand"), opacity = 0.6),
      indels = list(show = FALSE)))
  expect_equal(unique(strand$ribbons$kind), "match")
  expect_equal(length(unique(strand$ribbons$color)), 2)
  expect_equal(strand$display$encoding$opacity$value, 0.6)
  expect_equal(strand$keys$ribbons$label[1:2], c("forward", "reverse"))
  grey <- jbrowse_synteny(paf, query, target, display = list(encoding = list(color = list(value = "grey"))))
  expect_equal(unique(as.character(grey$alignments$color)), "#808080")
})

test_that("the band draws every ribbon between the rows, with both rulers", {
  p <- autoplot(s)
  built <- ggplot2::ggplot_build(p)
  polygons <- built$data[[1]]
  expect_equal(length(unique(polygons$group)), sum(!s$ribbons$thin))
  expect_true(all(polygons$y %in% c(0, 1)))
  expect_true(all(polygons$x >= 0 & polygons$x <= s$width))
  scale <- built$layout$panel_scales_x[[1]]
  expect_match(scale$name, "bp")
  expect_s3_class(scale$secondary.axis, "AxisSecondary")
  curved <- ggplot2::ggplot_build(autoplot(s, curves = TRUE))$data[[1]]
  expect_gt(nrow(curved), nrow(polygons))
})

test_that("a track over a row reads the row's contig, not only its span", {
  r <- "9,000,001-9,100,000"
  hg002 <- jbrowse_synteny(
    system.file("extdata", "hg002_chr8.chain", package = "ggjbrowse"),
    paste0("chr8_PATERNAL:", r), paste0("chr8_MATERNAL:", r))
  genes <- function(file, contig) jbrowse_features(
    system.file("extdata", file, package = "ggjbrowse"), paste0(contig, ":", r))
  paternal <- genes("hg002_pat_genes.gff3.gz", "chr8_PATERNAL")
  expect_error(autoplot(hg002, below = paternal), "bottom row.s regions")
  expect_s3_class(autoplot(hg002, above = paternal), "patchwork")
})

test_that("a track over a PanSN-named row reads the contig past its prefix", {
  bed <- withr::local_tempfile(fileext = ".bed")
  writeLines("chr1\t103600000\t103650000\tAMY1A\t0\t+", bed)
  span <- "103,520,894-103,832,637"
  amylase <- jbrowse_synteny(
    system.file("extdata", "hprc_amylase.paf", package = "ggjbrowse"),
    "HG01361#1#CM089019.1:103,831,844-104,049,351",
    paste0("GRCh38#0#chr1:", span))
  genes <- jbrowse_features(bed, paste0("chr1:", span))
  expect_s3_class(autoplot(amylase, below = genes), "patchwork")
  expect_error(autoplot(amylase, above = genes), "top row.s regions")
})

test_that("tracks over each row stack around the band", {
  genes <- jbrowse_features(gff, target, display = list(filter = "geneLike"))
  fig <- autoplot(s, below = genes)
  expect_equal(length(fig$patches$plots) + 1, 2)
  expect_equal(fig$patches$layout$heights[1], s$display$height)
  expect_gt(jbrowse_height(fig), 1)
  expect_error(autoplot(s, above = genes), "top row.s regions")
  titled <- autoplot(s, below = list("target genes" = genes))
  titles <- lapply(c(titled$patches$plots, list(titled)),
    function(p) p$labels$title)
  expect_equal(unlist(titles), "target genes")
  expect_null(unlist(lapply(c(fig$patches$plots, list(fig)),
    function(p) p$labels$title)))
  expect_error(jbrowse_stack(genes, s), "jbrowse_synteny result lays out several")
  expect_error(jbrowse_stack(s), "autoplot\\(x, above")
  expect_error(jbrowse_stack(jbrowse_dotplot(paf, query, target)),
    "jbrowse_dotplot result")
})

test_that("a PAF reads as the dotplot lays out and colors it", {
  d <- jbrowse_dotplot(paf, query, target)
  expect_equal(nrow(d$alignments), 7)
  expect_gt(nrow(d$segments), 7)
  expect_equal(unique(as.character(d$segments$color)), "#000000")
  expect_equal(d$display$lineWidth, 2.5)
  expect_equal(d$display$encoding$opacity$value, 1)
  expect_equal(d$skipped$count, 0)
  expect_identical(d$skipped$x_chroms, character(0))
  built <- ggplot2::ggplot_build(autoplot(d))
  expect_equal(nrow(built$data[[3]]), nrow(d$segments))
  plain <- jbrowse_dotplot(paf, query, target,
    display = list(indels = list(show = FALSE),
      encoding = list(color = list(field = "strand"))))
  expect_equal(plain$segments$op, rep("match", 7))
  expect_equal(length(unique(plain$segments$color)), 2)
})

test_that("two regions on an axis lay end to end, each ribbon on its own", {
  halves <- c("ctgA:1-25,000", "ctgA:25,001-50,001")
  two <- jbrowse_synteny(paf, query, halves)
  expect_setequal(unique(two$ribbons$target_region), 2:3)
  axis <- on_axis(two)$ribbons
  expect_true(all(axis$target_x1 >= 0 & axis$target_x1 <= two$width))
  d <- jbrowse_dotplot(paf, query, halves)
  moved <- on_axis(d)$segments
  second <- moved$y_region == 3
  expect_true(any(second))
  expect_true(all(moved$y_start[second] >= d$regions$offset[3]))
  expect_equal(length(layout_seams(on_axis_of(d$regions, "y"))), 1)
})

test_that("one regions frame lays out every axis, and the tables index its rows", {
  halves <- c("ctgA:1-25,000", "ctgA:25,001-50,001")
  two <- jbrowse_synteny(paf, query, halves)
  expect_named(two$regions, c("axis", "assembly", "chrom", "start", "end",
    "offset", "cum_start", "cum_end", "missing"))
  expect_equal(two$regions$axis, c("query", "target", "target"))
  expect_equal(two$regions$assembly, c("query", "target", "target"))
  expect_true(all(two$regions$axis[two$ribbons$query_region] == "query"))
  expect_true(all(two$regions$axis[two$ribbons$target_region] == "target"))
  inside <- function(region, start, end) {
    r <- two$regions[region, ]
    pmin(start, end) >= r$start & pmax(start, end) <= r$end
  }
  expect_true(all(inside(two$ribbons$target_region, two$ribbons$target_start,
    two$ribbons$target_end)))
  expect_false(any(c("query", "target") %in% names(two)))
  d <- jbrowse_dotplot(paf, query, halves)
  expect_equal(d$regions$axis, c("x", "y", "y"))
  expect_false(any(c("x", "y") %in% names(d)))
  expect_true(all(d$regions$axis[d$segments$y_region] == "y"))
})

test_that("drawing places tables on the axis once, marked by an attribute", {
  placed <- on_axis(s)
  expect_true(isTRUE(attr(placed$ribbons, "on_axis")))
  expect_null(placed$ribbons$.on_axis)
  expect_identical(on_axis(placed)$ribbons, placed$ribbons)
  d <- jbrowse_dotplot(paf, query, c("ctgA:1-25,000", "ctgA:25,001-50,001"))
  once <- on_axis(d)
  expect_null(once$segments$.on_axis)
  expect_equal(on_axis(once)$segments, once$segments)
})

test_that("the display slot holds the view's settings as the engine resolves them", {
  expect_equal(s$display[c("filter", "axis", "height")],
    list(filter = list(), axis = list(grid = FALSE), height = 100L))
  expect_true(s$display$indels$show)
  expect_null(s$display$render$antialias)
  short <- jbrowse_synteny(paf, query, target,
    display = list(filter = list(list(field = "length", gte = 1e9))))
  expect_equal(short$display$filter[[1]]$gte, 1e9)
  expect_equal(nrow(short$ribbons), 0)
  expect_equal(s$display$encoding$color$field, "")
  strand <- jbrowse_synteny(paf, query, target,
    display = list(encoding = list(color = list(field = "strand")),
      indels = list(show = FALSE)))
  expect_equal(strand$display$encoding$color$field, "strand")
  expect_false(strand$display$indels$show)
  expect_null(strand[["field"]])
  expect_null(strand$alpha)
  expect_null(strand$height)
  ref <- jbrowse_synteny(paf, query, target,
    display = list(encoding = list(color = list(field = "reference"))))
  expect_equal(ref$display$encoding$color$field, "reference")
  faded <- jbrowse_synteny(paf, query, target,
    display = list(encoding = list(opacity = list(field = "identity"))))
  expect_equal(faded$display$encoding$opacity$field, "identity")
  d <- jbrowse_dotplot(paf, query, target, display = list(encoding = list(color = list(value = "grey"))))
  expect_equal(d$height, 1500)
  expect_equal(jbrowse_dotplot(paf, query, target, width = 900)$height, 900)
  expect_equal(d$display[c("filter", "lineWidth")],
    list(filter = list(), lineWidth = 2.5))
  expect_true(d$display$indels$show)
  expect_equal(d$display$encoding$color$value, "grey")
  expect_null(d$line_width)
  expect_error(jbrowse_synteny(paf, query, target, view = list()),
    "unused argument")
})

test_that("a display key the view does not take is an error naming the keys it takes", {
  expect_error(jbrowse_synteny(paf, query, target,
    display = list(color = "red")), "view takes no color; its keys are encoding")
  expect_error(jbrowse_dotplot(paf, query, target,
    display = list(opacity = 0.5)), "view takes no opacity.*lineWidth")
  lifted <- jbrowse_synteny(paf, query, target, display = list(alpha = 0.6))
  expect_equal(lifted$display$encoding$opacity$value, 0.6)
})

test_that("a comparative result holds the slots every result holds", {
  results <- list(s, jbrowse_dotplot(paf, query, target),
    jbrowse_multiway(system.file("extdata", "volvox_all_vs_all.paf",
      package = "ggjbrowse"), "ctgA:1-50,001", "volvox"))
  for (x in results) {
    expect_true(all(c("regions", "width", "display", "keys", "ramps",
      "y_scale", "fields", "warnings") %in% names(x)))
    expect_equal(x$width, 1500)
    expect_null(x$y_scale)
    expect_equal(x$fields, list())
    expect_equal(x$warnings, character(0))
    expect_false(any(c("legend", "field", "alpha", "line_width", "curves",
      "query", "target", "x", "y", "anchor") %in% names(x)))
  }
})

test_that("warnings the engine raises land in warnings", {
  real <- call_engine
  local_mocked_bindings(call_engine = function(table, args) {
    if (table == "synteny") warning("the engine says so", call. = FALSE)
    real(table, args)
  })
  expect_warning(w <- jbrowse_synteny(paf, query, target), "engine says so")
  expect_equal(w$warnings, "the engine says so")
})

test_that("assigning alignments drops the ribbons and segments of the blocks it leaves out", {
  expect_equal(s$alignments$alignment, seq_len(nrow(s$alignments)))
  forward <- s
  forward$alignments <- subset(s$alignments, strand == 1)
  expect_true(all(forward$ribbons$alignment %in% forward$alignments$alignment))
  expect_equal(nrow(forward$ribbons),
    sum(s$alignments$strand[s$ribbons$alignment] == 1))
  expect_equal(attr(forward, "filtered"), "alignments")
  expect_equal(nrow(forward$offscreen), nrow(s$offscreen))
  built <- ggplot2::layer_data(autoplot(forward), 1)
  expect_equal(length(unique(built$group)), sum(!forward$ribbons$thin))
  d <- jbrowse_dotplot(paf, query, target)
  d$alignments <- d$alignments[d$alignments$strand == -1, ]
  expect_true(all(d$alignments$strand[match(d$segments$alignment,
    d$alignments$alignment)] == -1))
  expect_gt(nrow(d$segments), 0)
})

test_that("an unknown extension and a missing contig say so", {
  expect_error(jbrowse_synteny("aln.tsv", query, target), "expected .paf")
  expect_error(jbrowse_synteny(paf, "ctgY:1-1,000", "ctgZ:1-1,000"),
    "ctgY is not a contig of this file, whose contigs are ctgA",
    class = "ggjbrowse_missing_contig")
  expect_error(jbrowse_dotplot(paf, "ctgY:1-1,000", "ctgZ:1-1,000"),
    class = "ggjbrowse_missing_contig")
  expect_warning(empty <- jbrowse_synteny(paf, query, "ctgZ:1-1,000"),
    "ctgZ is not a contig of this file")
  expect_equal(nrow(empty$ribbons), 0)
  expect_warning(beside <- jbrowse_synteny(paf, query,
    c(target, "ctgZ:1-1,000")), "ctgZ is not a contig")
  expect_equal(beside$regions$missing[1:2], c("", ""))
  expect_match(beside$regions$missing[3], "ctgZ is not a contig")
  expect_match(beside$warnings, "ctgZ is not a contig")
  expect_equal(nrow(beside$alignments), 7)
  expect_error(jbrowse_synteny(paf, "ctgZ", target),
    class = "ggjbrowse_bad_region")
})

test_that("each axis takes every region form a linear reader takes", {
  contigs <- jbrowse_contigs(paf)
  whole <- jbrowse_synteny(paf, contigs, contigs)
  expect_equal(whole$regions[c("assembly", "chrom", "start", "end")],
    contigs[c("assembly", "chrom", "start", "end")], ignore_attr = TRUE)
  expect_equal(jbrowse_synteny(paf, whole$regions, whole$regions)$regions,
    whole$regions)
  expect_equal(jbrowse_synteny(paf)$regions, whole$regions)
  expect_equal(jbrowse_synteny(paf, "ctgA", factor("ctgA"))$regions,
    whole$regions)
  frame <- data.frame(chrom = "ctgA", start = 0, end = 49186)
  expect_equal(jbrowse_synteny(paf, frame, tibble::tibble(chrom = "ctgA",
    start = 0, end = 50001))$regions, whole$regions)
  expect_error(jbrowse_synteny(paf, data.frame(assembly = "grape",
    chrom = "ctgA", start = 0, end = 10)), "none of them this axis's query",
    class = "ggjbrowse_bad_region")
  expect_error(jbrowse_synteny(paf, data.frame(chrom = "ctgA", start = 1,
    end = 10, width = 10)), class = "ggjbrowse_bad_region")
  skip_if_not_installed("GenomicRanges")
  g <- GenomicRanges::GRanges("ctgA", IRanges::IRanges(1, 49186))
  expect_equal(jbrowse_synteny(paf, g, target)$regions$end[1], 49186)
})

test_that("an indel is a gap unless the view paints indels", {
  gaps <- jbrowse_synteny(paf, query, target,
    display = list(indels = list(encoding = list(opacity = 0))))
  expect_equal(gaps$ribbons, s$ribbons)
  expect_equal(gaps$display$indels$encoding$opacity$value, 0)
  colored <- jbrowse_synteny(paf, query, target,
    display = list(indels = list(encoding = list(opacity = 1))))
  expect_true(all(c("insertion", "deletion") %in% colored$ribbons$kind))
  expect_equal(sum(colored$ribbons$kind == "match"), nrow(colored$alignments))
  expect_gt(nrow(s$ribbons), sum(colored$ribbons$kind == "match"))
  expect_true("insertion" %in% jbrowse_dotplot(paf, query, target)$segments$op)
  dots <- jbrowse_dotplot(paf, query, target,
    display = list(indels = list(encoding = list(opacity = 0))))
  expect_equal(unique(dots$segments$op), "match")
})

test_that("identity keys as a bar from 0% to 100%, and mapq as chips", {
  id <- jbrowse_synteny(paf, query, target,
    display = list(encoding = list(color = list(field = "identity"))))
  expect_length(id$ramps, 1)
  expect_equal(attr(id$ramps[[1]], "title"), "Identity")
  expect_equal(attr(id$ramps[[1]], "labels"), c("0%", "100%"))
  g <- ggplot2::ggplotGrob(autoplot(id))
  expect_false(inherits(g$grobs[[which(g$layout$name == "guide-box-right")]],
    "zeroGrob"))
  d <- jbrowse_dotplot(paf, query, target,
    display = list(encoding = list(color = list(field = "identity"))))
  expect_equal(d$ramps, id$ramps)
  mapq <- jbrowse_synteny(paf, query, target,
    display = list(encoding = list(color = list(field = "mapq"))))
  expect_length(mapq$ramps, 0)
  expect_gt(nrow(mapq$keys$ribbons), 1)
})

swap <- system.file("extdata", "volvox_contig_swap.paf", package = "ggjbrowse")

test_that("the off-screen strip draws as the band paints it and keys its contigs", {
  skip_if(swap == "")
  expect_warning(o <- jbrowse_synteny(swap, "ctgA:1-50,001", "ctgC:1-1,000"),
    "ctgC is not a contig")
  expect_equal(o$offscreen$mate_chrom, "ctgB")
  expect_true(o$offscreen$drawn)
  expect_equal(o$offscreen_contigs$label, "ctgB · 6.08Kbp in 1 alignments")
  expect_equal(o$offscreen_strip$marks$height, 6)
  expect_equal(o$offscreen_strip$labels$label, "ctgB")
  t <- suppressWarnings(jbrowse_synteny(swap, "ctgA:1-50,001", "ctgC:1-1,000",
    display = list(encoding = list(color = list(field = "target")))))
  expect_false(identical(t$offscreen$color, o$offscreen$color))
  built <- ggplot2::ggplot_build(autoplot(t))
  rects <- built$data[[3]]
  expect_equal(rects$ymax, 1)
  expect_equal(rects$ymin, 1 - 6 / t$display$height)
  expect_equal(as.character(rects$fill), as.character(t$offscreen$color))
  expect_equal(names(t$keys), c("ribbons", "offscreen_query"))
  expect_equal(t$keys$offscreen_query$label, t$offscreen_contigs$label[
    t$offscreen_contigs$axis == "query"])
  expect_true("Off-screen mates, query row" %in%
    names(drawn_guides(autoplot(t))))
  expect_equal(names(s$keys), "ribbons")
  text <- ggplot2::layer_grob(ggplot2::ggplot(o) +
    geom_jbrowse_offscreen_mates(), 2)[[1]]
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  drawn <- grid::makeContent(text)$children
  expect_length(drawn, 9)
  expect_equal(drawn[[1]]$gp$col, o$offscreen_strip$labels$halo)
  expect_equal(drawn[[9]]$label, "ctgB")
})

test_that("a file's contigs list with their lengths, and an axis with no regions shows them all", {
  contigs <- jbrowse_contigs(paf)
  expect_named(contigs, c("assembly", "chrom", "start", "end"))
  expect_equal(contigs$assembly, c("query", "target"))
  expect_equal(contigs$chrom, c("ctgA", "ctgA"))
  expect_equal(contigs$end, c(49186, 50001))
  whole <- jbrowse_synteny(paf)
  expect_equal(whole$regions$end, c(49186, 50001))
  expect_equal(nrow(whole$alignments), 7)
  grape <- system.file("extdata", "peach_grape.paf.gz", package = "ggjbrowse")
  d <- jbrowse_dotplot(grape)
  h <- on_axis_of(d$regions, "x")
  v <- on_axis_of(d$regions, "y")
  expect_equal(nrow(h), 13)
  expect_equal(h$chrom[1:3], c("Pp01", "Pp02", "Pp03"))
  expect_equal(v$chrom[c(1, 2, 10)], c("chr1", "chr2", "chr10"))
  expect_equal(nrow(v), 24)
  expect_gt(nrow(d$segments), 100)
  built <- ggplot2::ggplot_build(autoplot(d))
  labels <- built$layout$panel_params[[1]]$x$get_labels()
  expect_true(all(labels %in% h$chrom))
  named <- jbrowse_dotplot(grape, "Pp01", "chr1")
  expect_equal(named$regions$end[1], jbrowse_contigs(grape)$end[
    jbrowse_contigs(grape)$chrom == "Pp01"])
  expect_equal(named$regions$axis, c("x", "y"))
})

test_that("a contig shown alone keeps the color its whole genome gives it", {
  grape <- system.file("extdata", "peach_grape.paf.gz", package = "ggjbrowse")
  by_contig <- list(encoding = list(color = list(field = "query")))
  color_of <- function(r, column) unique(r$alignments$color[
    r$alignments[[column]] == "Pp02"])
  whole <- color_of(jbrowse_synteny(grape, display = by_contig), "query_chrom")
  expect_length(whole, 1)
  expect_equal(color_of(jbrowse_synteny(grape, "Pp02", display = by_contig),
    "query_chrom"), whole)
  expect_equal(color_of(jbrowse_dotplot(grape, display = by_contig),
    "x_chrom"), whole)
  expect_equal(color_of(jbrowse_dotplot(grape, "Pp02", display = by_contig),
    "x_chrom"), whole)
})

test_that("an assembly lays a whole-genome axis and deals contig colors in its own order", {
  grape <- system.file("extdata", "peach_grape.paf.gz", package = "ggjbrowse")
  sizes <- jbrowse_contigs(grape)
  sizes <- sizes[sizes$assembly == "target", ]
  listed <- sort(sizes$chrom, method = "radix")
  fa <- tempfile(fileext = ".fa")
  file.create(fa)
  writeLines(sprintf("%s\t%d\t0\t60\t61", listed,
    as.integer(sizes$end[match(listed, sizes$chrom)])), paste0(fa, ".fai"))
  grape_assembly <- jbrowse_assembly(fa, name = "grape")
  by_contig <- list(encoding = list(color = list(field = "target")))
  chr2 <- function(x, column) unique(x$alignments$color[
    x$alignments[[column]] == "chr2"])
  natural <- jbrowse_dotplot(grape, display = by_contig)
  ordered <- jbrowse_dotplot(grape, assemblies = list("peach", grape_assembly),
    display = by_contig)
  expect_equal(on_axis_of(natural$regions, "y")$chrom[1:3],
    c("chr1", "chr2", "chr3"))
  expect_equal(on_axis_of(ordered$regions, "y")$chrom, listed)
  expect_equal(ordered$assemblies, c("peach", "grape"))
  expect_equal(unique(ordered$regions$assembly), c("peach", "grape"))
  expect_length(chr2(ordered, "y_chrom"), 1)
  expect_false(chr2(ordered, "y_chrom") == chr2(natural, "y_chrom"))
  alone <- jbrowse_synteny(grape, NULL, "chr2",
    assemblies = list("peach", grape_assembly), display = by_contig)
  expect_equal(chr2(alone, "target_chrom"), chr2(ordered, "y_chrom"))
  swapped <- jbrowse_dotplot(grape, assemblies = list("peach", grape_assembly),
    swap = TRUE)
  expect_equal(on_axis_of(swapped$regions, "x")$chrom, listed)
  expect_error(jbrowse_dotplot(grape, assemblies = grape_assembly),
    "a list of two assemblies")
})

test_that("labels name each axis's assembly in its title", {
  grape <- system.file("extdata", "peach_grape.paf.gz", package = "ggjbrowse")
  named <- c(query = "peach", target = "grape")
  d <- jbrowse_dotplot(grape, labels = named)
  expect_equal(d$assemblies, c("peach", "grape"))
  expect_equal(jbrowse_dotplot(grape, labels = c("peach", "grape"))$assemblies,
    c("peach", "grape"))
  title <- function(p) ggplot2::ggplot_build(p)$layout$resolve_label(
    ggplot2::ggplot_build(p)$layout$panel_scales_x[[1]], p$labels)$primary
  expect_match(title(autoplot(d)), "^peach, 13 regions")
  swapped <- jbrowse_dotplot(grape, swap = TRUE, labels = named)
  expect_equal(swapped$assemblies, c("grape", "peach"))
  expect_equal(jbrowse_synteny(paf, labels = c(target = "volvox"))$assemblies,
    c("query", "volvox"))
  expect_error(jbrowse_dotplot(grape, labels = "peach"), "named vector")
})

test_that("swap puts the file's target on the top row and the x axis", {
  swapped <- jbrowse_synteny(paf, swap = TRUE)
  expect_equal(swapped$assemblies, c("target", "query"))
  expect_equal(on_axis_of(swapped$regions, "query")$end, 50001)
  expect_equal(on_axis_of(swapped$regions, "query")$assembly, "target")
  expect_equal(nrow(swapped$alignments), 7)
  expect_error(jbrowse_synteny(list(type = "PAFAdapter",
    pafLocation = list(uri = paf), assemblyNames = "one"), swap = TRUE),
    "two assembly names")
  d <- jbrowse_dotplot(paf, swap = TRUE)
  expect_equal(on_axis_of(d$regions, "x")$end, 50001)
})

test_that("comparative axes lay their regions end to end with no gap, as the browser does", {
  halves <- c("ctgA:1-25,000", "ctgA:25,001-50,001")
  two <- jbrowse_synteny(paf, query, halves)
  expect_equal(two$regions$cum_start[3], two$regions$cum_end[2])
  genes <- jbrowse_features(gff, halves)
  fig <- autoplot(two, below = genes)
  expect_equal(length(fig$patches$plots) + 1, 2)
})

test_that("a binned key lists every bin, present in the data or not", {
  mapq <- jbrowse_synteny(paf, query, target,
    display = list(encoding = list(color = list(field = "mapq"))))
  expect_equal(nrow(mapq$keys$ribbons), 4)
  expect_equal(length(unique(mapq$alignments$color)), 1)
  key <- drawn_guides(autoplot(mapq))[[attr(mapq$keys$ribbons, "title")]]
  expect_equal(key$color, mapq$keys$ribbons$color)
})

test_that("a curved edge traces the display's Bezier, control points at mid height", {
  e <- edge_points(0, 100, 0, 1, curves = TRUE, n = 5)
  t <- c(0, 0.25, 0.5, 0.75, 1)
  expect_equal(as.vector(e$x), 100 * (3 * t^2 - 2 * t^3))
  expect_equal(as.vector(e$y), 1.5 * t * (1 - t) + t^3)
})

test_that("a ribbon's pieces carry every column of their ribbon", {
  pieces <- ribbon_polygons(s$ribbons, FALSE)
  expect_true(all(setdiff(names(s$ribbons), "ribbon") %in% names(pieces)))
  expect_equal(pieces$query_chrom, s$ribbons$query_chrom[pieces$ribbon])
  none <- ribbon_lines(s$ribbons[0, ], FALSE)
  expect_true(all(c("kind", "alignment", "query_chrom") %in% names(none)))
})

test_that("an axis on an assembly a multi-genome file's sides leave out takes the assembly's contigs", {
  dir <- withr::local_tempdir()
  fasta <- function(name, length) {
    path <- file.path(dir, paste0(name, ".fa"))
    writeLines(c(">chr", strrep("A", length)), path)
    writeLines(sprintf("chr\t%d\t5\t%d\t%d", length, length, length + 1),
      paste0(path, ".fai"))
    jbrowse_assembly(path, name = name)
  }
  a <- fasta("A", 1000)
  c3 <- fasta("C", 1200)
  paf <- file.path(dir, "all.paf")
  hit <- function(q, ql, t, tl) paste(q, ql, 100, 900, "+", t, tl, 100, 900,
    800, 800, 60, sep = "\t")
  writeLines(c(hit("A#1#chr", 1000, "B#1#chr", 1100),
    hit("A#1#chr", 1000, "C#1#chr", 1200),
    hit("B#1#chr", 1100, "C#1#chr", 1200)), paf)
  ava <- list(type = "MultiGenomePAFAdapter", uri = paf,
    assemblyNames = c("A", "B", "C"))
  whole <- jbrowse_synteny(ava, assemblies = list(a, c3))
  expect_equal(whole$regions$assembly, c("A", "C"))
  expect_equal(whole$regions$end, c(1000, 1200))
  expect_gt(nrow(whole$ribbons), 0)
  framed <- jbrowse_synteny(ava, jbrowse_contigs(a), jbrowse_contigs(c3),
    assemblies = c("A", "C"))
  expect_equal(framed$regions[c("chrom", "start", "end")],
    whole$regions[c("chrom", "start", "end")])
  expect_error(jbrowse_synteny(ava, assemblies = c("A", "C")),
    "does not state the length", class = "ggjbrowse_bad_region")
})

test_that("a gzipped chain reads as the plain one does", {
  plain <- system.file("extdata", "hg002_chr8.chain", package = "ggjbrowse")
  zipped <- withr::local_tempfile(fileext = ".chain.gz")
  out <- gzfile(zipped, "wb")
  writeLines(readLines(plain), out)
  close(out)
  read <- function(file) jbrowse_synteny(file,
    "chr8_PATERNAL:5,250,001-14,250,000", "chr8_MATERNAL:5,250,001-14,250,000")
  expect_equal(synteny_adapter(zipped, NULL)$type, "ChainAdapter")
  expect_gt(nrow(read(plain)$ribbons), 0)
  expect_equal(read(zipped)$ribbons, read(plain)$ribbons)
})

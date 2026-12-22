extdata <- function(f) system.file("extdata", f, package = "ggjbrowse")
bam <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000")

test_that("a BAM region reads as JBrowse lays it out", {
  expect_equal(nrow(bam$reads), 982)
  for (r in split(bam$reads, bam$reads$row)) {
    r <- r[order(r$start), ]
    expect_true(all(utils::tail(r$start, -1) >= utils::head(r$end, -1)))
  }
  m <- bam$mismatches
  read <- of(m, bam$reads, "read")
  expect_true(all(m$position >= read$start & m$position < read$end))
  expect_null(m$row)
  expect_equal(on_axis(bam)$mismatches$row, read$row)
  expect_setequal(unique(m$base), c("A", "C", "G", "T"))
  expect_true(all(m$frequency >= 0 & m$frequency <= 1))
  expect_gt(max(bam$coverage$depth), 20)
})

test_that("a CRAM reads as the same tables as its BAM", {
  cram <- jbrowse_alignments(extdata("volvox-sorted.cram"), "ctgA:1,001-6,000",
    assembly = extdata("volvox.fa"))
  key <- function(x) sort(paste(x$reads$name, x$reads$start, x$reads$end,
    x$reads$row))
  expect_equal(key(cram), key(bam))
  mm <- function(x) sort(paste(x$mismatches$position, x$mismatches$base,
    of(x$mismatches, x$reads, "read")$name))
  expect_equal(mm(cram), mm(bam))
})

test_that("insertions and clips sit on their reads, in the track's layers", {
  l <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"), "ctgA:1,001-20,000")
  expect_gt(nrow(l$insertions), 0)
  read <- of(l$insertions, l$reads, "read")
  expect_true(all(l$insertions$position >= read$start &
    l$insertions$position <= read$end))
  expect_equal(nchar(l$insertions$sequence), l$insertions$length)
  expect_setequal(unique(l$clips$type), c("soft", "hard"))
  expect_equal(on_axis(l)$clips$row, of(l$clips, l$reads, "read")$row)
  p <- ggplot2::ggplot_build(ggplot2::autoplot(l, "pileup"))
  layers <- vapply(p$data, nrow, 1L)
  expect_equal(layers[8], nrow(l$insertions))
  expect_equal(layers[9], nrow(l$clips))
  faded <- p$data[[7]]$alpha
  expect_equal(length(faded), nrow(l$mismatches))
  expect_true(any(faded < 1))
  expect_true(all(faded > 0 & faded <= 1))
  l$mismatches$fade <- 1
  opaque <- ggplot2::ggplot_build(ggplot2::autoplot(l, "pileup"))$data[[7]]$alpha
  expect_true(all(opaque >= faded))
  expect_gt(mean(opaque), mean(faded))
})

test_that("insertions fade and widen as the display's insertion shader draws them", {
  l <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"), "ctgA:1,001-20,000")
  px <- 1500 / 19000
  ins <- ggplot2::layer_data(ggplot2::autoplot(l, "pileup"), 8)
  short <- l$insertions$length < 10
  expect_true(all(ins$alpha[short] <= px * l$insertions$length[short] + 1e-9))
  expect_equal(ins$alpha[!short], pmin(1, l$insertions$length[!short] * px))
  bp <- diff(xlim_of(l))
  widths <- function(x) mark_alpha(x, bp, "insertions",
    data.frame(length = c(1, 9, 12, 30, 200), fade = 1))$widthPx
  expect_equal(widths(l), c(1, 1, 4, 22, 28))
  l$read_pitch$featureHeight <- 4
  expect_equal(widths(l)[5], 5)
  expect_equal(mark_alpha(l, bp, "deletions",
    data.frame(length = c(0.001, 0.5, 3), fade = 1))$alpha, c(0, 0.5, 1))
  expect_equal(mark_alpha(l, bp, "clips", data.frame(fade = numeric()))$alpha,
    numeric())
})

test_that("mismatches fade by base quality where the display does", {
  q <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700",
    display = list(pileup = list(mismatches = list(
      encoding = list(opacity = "baseQuality")))))
  q$mismatches$fade <- 1
  drawn <- ggplot2::layer_data(ggplot2::ggplot(q) + geom_jbrowse_mismatches())
  by_quality <- drawn$alpha[order(q$mismatches$quality)]
  expect_true(all(diff(by_quality) >= 0))
  expect_lt(min(drawn$alpha), max(drawn$alpha))
})

test_that("mismatches$show off drops the mismatches and indels and keeps the skips", {
  off <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700",
    display = list(pileup = list(mismatches = list(show = FALSE))))
  expect_equal(nrow(off$mismatches), 0)
  expect_equal(nrow(off$insertions), 0)
  expect_gt(nrow(off$gaps), 0)
  expect_equal(unique(off$gaps$type), "skip")
  expect_gt(nrow(off$clips), 0)
})

test_that("the coverage band stacks each position's alleles as the display does", {
  a <- bam$allele_coverage
  expect_gt(nrow(a), 0)
  hidden <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(coverage = list(alleles = list(show = FALSE))))
  expect_equal(nrow(hidden$allele_coverage), 0)
  expect_true(all(a$position %in% bam$mismatches$position))
  expect_true(all(a$from >= 0 & a$to > a$from & a$to <= 1 + 1e-6))
  cov <- ggplot2::ggplot_build(ggplot2::autoplot(bam, "coverage"))
  alleles <- cov$data[[2]]
  expect_equal(nrow(alleles), nrow(a))
  expect_true(all(alleles$ymin >= 0 & alleles$ymax > alleles$ymin))
  depth <- bam$coverage$depth[findInterval(alleles$xmin, bam$coverage$start)]
  expect_true(all(alleles$ymax <= depth + 1e-6))
  strict <- bam
  strict$allele_coverage$shown <- with(strict$allele_coverage, to - from >= 0.5)
  strict <- ggplot2::ggplot_build(ggplot2::autoplot(strict, "coverage"))$data[[2]]
  expect_lt(nrow(strict), nrow(alleles))
  expect_true(all((strict$ymax - strict$ymin) /
    bam$coverage$depth[findInterval(strict$xmin, bam$coverage$start)] >= 0.5))
})

sv <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"), "ctgA:1,001-20,000")

test_that("the interbase tables count the reads' insertions and clips", {
  ib <- sv$interbase_coverage
  expect_setequal(unique(ib$type), c("insertion", "softclip", "hardclip"))
  events <- c(paste(sv$insertions$position, "insertion"),
    paste(sv$clips$position, ifelse(sv$clips$type == "soft", "softclip",
      "hardclip")))
  expect_equal(as.vector(table(events)[paste(ib$position, ib$type)]),
    ib$to - ib$from)
  expect_equal(sv$indicators$type, "softclip")
  expect_equal(sv$keys$interbase$label,
    c("Insertion", "Soft clip", "Hard clip"))
  deep <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"),
    "ctgA:1,001-20,000", display = list(coverage = list(interbase = list(
      filter = list(list(field = "depth", gte = 1e6))))))
  expect_equal(nrow(deep$indicators), 0)
  expect_equal(deep$interbase_coverage, sv$interbase_coverage)
})

test_that("the coverage band draws on the display's depth axis, inset as the display insets it", {
  scale <- sv$y_scale
  built <- ggplot2::ggplot_build(ggplot2::autoplot(sv, "coverage"))
  y <- built$layout$panel_params[[1]]$y
  expect_equal(y$breaks[!is.na(y$breaks)], scale$ticks)
  inset <- sv$glyph$coverageInset / (sv$display$coverage$height -
    2 * sv$glyph$coverageInset)
  span <- diff(scale$domain)
  expect_equal(y$continuous_range,
    scale$domain + c(-1, 1) * inset * span)

  hidden <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"), "ctgA:1,001-20,000",
     display = list(coverage = list(interbase = list(show = FALSE))))
  expect_length(ggplot2::ggplot_build(ggplot2::autoplot(hidden,
    "coverage"))$data, 3)
})

test_that("with the pileup hidden, the coverage band takes the height the engine fits it to", {
  read <- function(...) jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700", display = list(pileup = list(show = FALSE),
      ...))
  a <- read()
  bare <- read(junctions = list(show = FALSE))
  fitted <- a$y_scale$height_px
  expect_equal(a$display$coverage$height, 45)
  expect_gt(bare$y_scale$height_px, 45)
  expect_equal(fitted, bare$y_scale$height_px - a$band_stack[["junctions"]])
  expect_equal(alignment_px(on_axis(a), alignment_options(a))[["coverage"]],
    fitted)
  built <- ggplot2::ggplot_build(ggplot2::autoplot(a, "coverage"))
  inset <- a$glyph$coverageInset / (fitted - 2 * a$glyph$coverageInset)
  expect_equal(built$layout$panel_params[[1]]$y$continuous_range,
    a$y_scale$domain + c(-1, 1) * inset * diff(a$y_scale$domain))
})

# The panel the band draws in, 1 inch tall, and where the grob's `y` lands in
# it, in points from the bottom
grob_y_pt <- function(grob, y) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grid::pushViewport(grid::viewport(height = grid::unit(1, "in")))
  grid::convertY(y, "pt", valueOnly = TRUE)
}

test_that("a stack hangs from the triangles' tip, as deep a share of the depth area as the domain's top is twice", {
  b <- ggplot2::ggplot_build(ggplot2::ggplot(sv) + geom_jbrowse_interbase() +
    geom_jbrowse_coverage())
  d <- b$data[[1]]
  ib <- sv$interbase_coverage
  top <- 2 * sv$y_scale$domain[2]
  expect_equal(d$hang, ib$from / top)
  expect_equal(d$hang_end, ib$to / top)
  grob <- ggplot2::layer_grob(ggplot2::ggplot(sv) + geom_jbrowse_interbase() +
    geom_jbrowse_coverage(), 1)[[1]]
  # in a 1 inch panel: 72.27 points, a display px 1/96 of an inch
  inch <- 72.27
  pt <- function(px) px / 96 * inch
  deepest <- which.max(ib$to)
  expect_equal(grob_y_pt(grob, grob$y)[deepest],
    inch - pt(4) - ib$from[deepest] / top * (inch - 2 * pt(5)))
  expect_equal(grob_y_pt(grob, grob$height)[deepest],
    (ib$to - ib$from)[deepest] / top * (inch - 2 * pt(5)))
})

test_that("a log depth axis leaves the hang linear", {
  log <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"), "ctgA:1,001-20,000",
     display = list(coverage = list(encoding = list(y = list(
       scale = list(type = "log"))))))
  expect_equal(log$y_scale$domain[1], 1)
  built <- ggplot2::ggplot_build(ggplot2::autoplot(log, "coverage"))
  hang <- built$data[[4]]
  expect_equal(hang$hang, log$interbase_coverage$from /
    (2 * log$y_scale$domain[2]))
  # an allele keeps its share of the bar's drawn height from the bar's base,
  # one read: on a log axis its top is at depth^to
  a <- ggplot2::layer_data(ggplot2::ggplot(log) + geom_jbrowse_alleles())
  alleles <- log$allele_coverage
  expect_gt(nrow(alleles), 0)
  expect_equal(a$ymax, alleles$depth^alleles$to)
  expect_equal(a$ymin, alleles$depth^alleles$from)
})

test_that("every section shares the display's one depth axis", {
  s <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"), "ctgA:1,001-20,000",
     display = list(facet = "strand"))
  expect_gt(length(unique(s$interbase_coverage$section)), 1)
  built <- ggplot2::ggplot_build(ggplot2::autoplot(s, "coverage"))
  ranges <- lapply(built$layout$panel_params, function(p) p$y$continuous_range)
  expect_true(all(vapply(ranges, identical, TRUE, ranges[[1]])))
  expect_gte(s$y_scale$domain[2], max(s$coverage$depth))
})

test_that("several regions' indicators land on the axis that lays them end to end", {
  m <- jbrowse_alignments(extdata("volvox-long-reads-sv.bam"),
    c("ctgA:2600-2800", "ctgA:2690-2710"))
  expect_equal(m$indicators$position, c(2700, 2700))
  drawn <- ggplot2::layer_data(ggplot2::ggplot(m) + geom_jbrowse_indicators())
  expect_equal(sort(drawn$x),
    sort(2700 - m$regions$start + m$regions$offset))
})

test_that("the display's sort object lays the rows out", {
  m <- bam$mismatches[bam$mismatches$position >= 1000 &
    bam$mismatches$position < 6000, ]
  by_count <- as.numeric(names(sort(table(m$position), decreasing = TRUE)))
  site <- Find(function(p) sum(bam$reads$start <= p & bam$reads$end > p) >
    length(unique(m$read[m$position == p])), by_count)
  s <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(sort = list(field = "base", pos = site)))
  covering <- which(s$reads$start <= site & s$reads$end > site)
  mismatched <- unique(s$mismatches$read[s$mismatches$position == site])
  expect_gt(length(mismatched), 0)
  expect_gt(length(setdiff(covering, mismatched)), 0)
  expect_lt(max(s$reads$row[mismatched]),
    min(s$reads$row[setdiff(covering, mismatched)]))
  l <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(sort = list(field = "length")))
  expect_false(identical(l$reads$row, bam$reads$row))
  named <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(sort = "length"))
  expect_identical(named$reads$row, l$reads$row)
})

test_that("splice junctions arc above the coverage, counted and stranded", {
  s <- jbrowse_alignments(extdata("spliced.bam"), "ctgA:401-1,300",
    assembly = extdata("volvox.fa"))
  expect_equal(nrow(s$junctions), 2)
  expect_equal(sum(s$junctions$count), sum(s$gaps$type == "skip"))
  expect_true(all(s$junctions$strand %in% c(1, -1, 0)))
  s$junctions$shown <- s$junctions$count >= 1
  arcs <- ggplot2::ggplot_build(ggplot2::autoplot(s, "junctions"))
  expect_equal(length(unique(arcs$data[[1]]$group)), 2)
  expect_length(arcs$data, 1)
  counted <- jbrowse_alignments(extdata("spliced.bam"), "ctgA:401-1,300",
    assembly = extdata("volvox.fa"),
    display = list(junctions = list(labels = list(show = TRUE))))
  counted$junctions$shown <- TRUE
  counts <- ggplot2::layer_data(ggplot2::autoplot(counted, "junctions"), 2)
  expect_equal(nrow(counts), 2)
  track <- ggplot2::autoplot(s)
  expect_s3_class(track, "patchwork")
  expect_s3_class(ggplot2::autoplot(bam), "patchwork")
})

test_that("base modifications paint under the layer, keyed and tinted as the display paints them", {
  bam <- extdata("methylation_clip.bam")
  plain <- jbrowse_alignments(bam, "20:10,001-20,000")
  expect_equal(nrow(plain$modifications), 0)
  m <- jbrowse_alignments(bam, "20:10,001-20,000",
    assembly = extdata("hg38_clip.fa"),
    display = list(pileup = list(bases = list(show = TRUE, encoding = list(color = "modifications")))))
  expect_gt(nrow(m$modifications), 100)
  expect_setequal(unique(m$modifications$name), "5mC")
  expect_equal(on_axis(m)$modifications$row,
    of(m$modifications, m$reads, "read")$row)
  expect_true(all(m$modifications$opacity >= 0.1 & m$modifications$opacity <= 1))
  expect_true("5mC" %in% m$keys$reads$label)
  expect_setequal(unique(m$reads$level), "")
  expect_setequal(m$modifications$context, "")
  expect_gt(nrow(m$modification_coverage), 0)
  sure <- jbrowse_alignments(bam, "20:10,001-20,000",
    assembly = extdata("hg38_clip.fa"),
    display = list(pileup = list(bases = list(show = TRUE,
      encoding = list(color = "modifications"),
      filter = list(list(field = "probability", gte = 0.9))))))
  expect_gt(nrow(sure$modifications), 0)
  expect_lt(nrow(sure$modifications), nrow(m$modifications))
  expect_true(all(sure$modifications$probability >= 0.9))
  band <- ggplot2::ggplot_build(ggplot2::autoplot(m, "coverage"))$data[[3]]
  expect_equal(nrow(band), nrow(m$modification_coverage))
  p <- ggplot2::ggplot_build(ggplot2::autoplot(m, "pileup"))
  expect_equal(nrow(p$data[[6]]), nrow(m$modifications))
  expect_true(all(p$data[[6]]$fill %in% m$keys$reads$color))
  expect_false(any(m$modifications$unmodified))
  every <- jbrowse_alignments(bam, "20:10,001-20,000",
    display = list(pileup = list(bases = list(show = TRUE,
      encoding = list(color = "modifications"), unmodified = list(show = TRUE)))))
  expect_gt(sum(every$modifications$unmodified), 100)
  expect_setequal(every$modifications$context, "CG")
  expect_gt(nrow(every$modifications), nrow(m$modifications))
})

test_that("modification coloring greys the mismatched bases and drops their key", {
  bam <- extdata("methylation_clip.bam")
  fa <- extdata("hg38_clip.fa")
  plain <- jbrowse_alignments(bam, "20:10,001-12,000", assembly = fa)
  expect_gt(length(unique(plain$mismatches$color)), 1)
  expect_setequal(as.character(plain$keys$bases$color),
    unique(as.character(c(plain$mismatches$color,
      plain$allele_coverage$color))))
  m <- jbrowse_alignments(bam, "20:10,001-12,000", assembly = fa,
    display = list(pileup = list(bases = list(show = TRUE, encoding = list(color = "modifications")))))
  expect_gt(nrow(m$mismatches), 0)
  expect_setequal(as.character(m$mismatches$color), "#888888")
  expect_setequal(as.character(m$allele_coverage$color), "#888888")
  expect_equal(nrow(m$keys$bases), 0)
})

test_that("bisulfite reads paint their methylated cytosines by context", {
  bam <- extdata("arabidopsis_wgbs.bam")
  fa <- extdata("arabidopsis_tair10.fa.gz")
  locus <- "NC_003070.9:4,406,001-4,408,000"
  bisulfite <- function(...) jbrowse_alignments(bam, locus, assembly = fa,
    display = list(pileup = list(bases = list(show = TRUE,
      encoding = list(color = "bisulfite"), ...))))
  cg <- bisulfite()
  expect_gt(nrow(cg$modifications), 100)
  expect_false(any(cg$modifications$unmodified))
  expect_setequal(cg$modifications$probability, 1)
  expect_equal(on_axis(cg)$modifications$row,
    of(cg$modifications, cg$reads, "read")$row)
  expect_true(any(startsWith(cg$keys$reads$label, "5mC")))
  expect_gt(nrow(cg$modification_coverage), 0)
  expect_setequal(as.character(cg$mismatches$color), "#888888")
  expect_equal(nrow(cg$keys$bases), 0)
  seq <- jbrowse_sequence(fa, "NC_003070.9:4,406,001-4,408,000")
  base_at <- function(p, offset) toupper(substring(seq, p - 4406000 + 1 +
    offset, p - 4406000 + 1 + offset))
  forward <- cg$modifications[base_at(cg$modifications$position, 0) == "C", ]
  expect_gt(nrow(forward), 0)
  expect_setequal(base_at(forward$position, 1), "G")
  chh <- bisulfite(filter = list(list(field = "context", oneOf = "CHH")))
  expect_false(any(chh$modifications$position %in% cg$modifications$position))
  chg <- bisulfite(filter = list(list(field = "context", oneOf = "CHG")))
  non_cpg <- bisulfite(filter = list(list(field = "context",
    oneOf = c("CHG", "CHH"))))
  calls_of <- function(x) paste(x$modifications$read, x$modifications$position)
  expect_gt(nrow(chg$modifications), 0)
  expect_gt(nrow(chh$modifications), 0)
  expect_setequal(calls_of(non_cpg), c(calls_of(chg), calls_of(chh)))
  single <- list(CG = cg, CHG = chg, CHH = chh)
  for (level in names(single)) {
    expect_setequal(single[[level]]$modifications$context, level)
  }
  every <- bisulfite(filter = list(list(field = "context")))
  by_level <- split(calls_of(every), every$modifications$context)
  expect_setequal(names(by_level), names(single))
  for (level in names(single)) {
    expect_setequal(by_level[[level]], calls_of(single[[level]]))
  }
  expect_false(any(non_cpg$modifications$position %in% cg$modifications$position))
  calls <- bisulfite(unmodified = list(show = TRUE))
  expect_gt(sum(calls$modifications$unmodified), 0)
  expect_equal(sum(!calls$modifications$unmodified), nrow(cg$modifications))
  expect_true("Unmethylated" %in% calls$keys$reads$label)
  p <- ggplot2::ggplot_build(ggplot2::autoplot(cg, "pileup"))
  expect_true(any(vapply(p$data, nrow, 0) == nrow(cg$modifications)))
  expect_error(jbrowse_alignments(bam, locus,
    display = list(pileup = list(bases = list(show = TRUE, encoding = list(color = "bisulfite"))))), "reference")
})

test_that("base quality paints each aligned base on its read, keyed as a bar", {
  bam <- extdata("methylation_clip.bam")
  q <- jbrowse_alignments(bam, "20:10,001-10,300",
    display = list(pileup = list(bases = list(show = TRUE, encoding = list(color = "baseQuality")))))
  expect_gt(nrow(q$qualities), 1000)
  expect_equal(on_axis(q)$qualities$row,
    of(q$qualities, q$reads, "read")$row)
  colors <- tapply(as.character(q$qualities$color), q$qualities$score,
    function(x) length(unique(x)))
  expect_true(all(colors == 1))
  expect_equal(vapply(q$ramps, attr, "", "title"), "Base quality")
  expect_equal(attr(q$ramps[[1]], "labels")[1], "0")
  p <- ggplot2::ggplot_build(ggplot2::autoplot(q, "pileup"))
  expect_equal(nrow(p$data[[3]]), nrow(q$qualities))
  expect_equal(nrow(jbrowse_alignments(bam, "20:10,001-10,300")$qualities), 0)
})

test_that("a bgzipped FASTA reads as a reference, and MD tags stand in for one", {
  fa <- extdata("gapdh_hg38.fa.gz")
  expect_equal(jbrowse_sequence(fa, "chr12:6,499,991-6,500,000"),
    strrep("N", 10))
  expect_match(jbrowse_sequence(fa, "chr12:6,534,501-6,534,600"),
    "^[ACGTacgt]{100}$")
  bam <- extdata("gapdh_direct_rna.bam")
  locus <- "chr12:6,534,201-6,538,700"
  tagged <- jbrowse_alignments(bam, locus)
  expect_gt(nrow(tagged$mismatches), 1000)
  expect_true(all(tagged$junctions$motif == ""))
  read <- jbrowse_alignments(bam, locus, assembly = fa)
  expect_equal(read$mismatches, tagged$mismatches)
  common <- read$junctions[read$junctions$count >= 10, ]
  expect_gt(nrow(common), 5)
  expect_true(all(common$motif == "GT-AG (canonical)"))
})

test_that("the reference reads as its bases, drawn as a band only when asked", {
  fa <- extdata("volvox.fa")
  seq <- jbrowse_sequence(fa, "ctgA:1,001-1,020")
  expect_match(seq, "^[ACGTNacgtn]{20}$")
  z <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-1,100",
    assembly = fa)
  expect_equal(nchar(jbrowse_sequence(fa, "ctgA:1,001-1,100")), 100)
  expect_equal(nchar(jbrowse_sequence(fa, c("ctgB", "ctgA:1-10"))),
    c(6079, 10))
  s <- ggplot2::ggplot_build(ggplot2::autoplot(z, "sequence"))
  expect_equal(nrow(s$data[[2]]), 100)
  track <- ggplot2::autoplot(z)
  expect_s3_class(track, "patchwork")
  expect_equal(length(track$patches$plots) + 1, 2)
})

test_that("the sequence band reads each region's own bases at its offset", {
  fa <- extdata("volvox.fa")
  two <- jbrowse_alignments(extdata("volvox-sorted.bam"),
    c("ctgA:1,001-1,040", "ctgA:3,001-3,040"), assembly = fa)
  band <- ggplot2::ggplot_build(ggplot2::autoplot(two, "sequence"))$data[[2]]
  second <- band[band$x > two$regions$offset[2], ]
  second <- second[order(second$x), ]
  expect_equal(paste(second$label, collapse = ""),
    toupper(jbrowse_sequence(fa, "ctgA:3,001-3,040")))
  expect_equal(min(second$x), two$regions$offset[2] + 0.5)
  past_end <- jbrowse_alignments(extdata("volvox-sorted.bam"),
    "ctgA:49,901-50,100", assembly = fa)
  tail_band <- ggplot2::ggplot_build(ggplot2::autoplot(past_end,
    "sequence"))$data[[2]]
  expect_equal(nrow(tail_band), 101)
})

test_that("a region the assembly holds too few bases of warns", {
  fa <- extdata("volvox.fa")
  expect_warning(s <- jbrowse_sequence(fa, "ctgB:6,070-6,090"),
    "holds 10 of the 21 bases of ctgB:6,070-6,090")
  expect_equal(nchar(s), 10)
  expect_warning(other <- jbrowse_alignments(extdata("volvox-sorted.bam"),
    "ctgA:1,001-1,100", assembly = extdata("gapdh_hg38.fa.gz")),
    "holds no bases of ctgA:1,001-1,100")
  band <- ggplot2::ggplot_build(ggplot2::autoplot(other, "sequence"))
  expect_equal(nrow(band$data[[2]]), 0)
})

test_that("a spliced read splits into its blocks at its skips", {
  s <- jbrowse_alignments(extdata("spliced.bam"), "ctgA:401-1,300")
  skips <- s$gaps[s$gaps$type == "skip", ]
  expect_gt(nrow(skips), 0)
  blocks <- ggjbrowse:::read_blocks(s)
  covered <- tapply(blocks$end - blocks$start, blocks$read, sum)
  skipped <- tapply(skips$end - skips$start, skips$read, sum)
  span <- s$reads$end - s$reads$start
  i <- seq_len(nrow(s$reads))
  gap <- ifelse(is.na(skipped[as.character(i)]), 0, skipped[as.character(i)])
  expect_equal(as.vector(covered[as.character(i)] + gap), span)
  kept <- s
  kept$reads <- s$reads[s$reads$read %% 2 == 0, ]
  expect_equal(ggjbrowse:::read_blocks(kept),
    blocks[blocks$read %% 2 == 0, ], ignore_attr = TRUE)
  drawn <- ggplot2::layer_data(ggplot2::ggplot(kept) + geom_jbrowse_reads())
  expect_equal(nrow(drawn), sum(blocks$read %% 2 == 0))
})

test_that("the pileup and coverage draw in the display's colors", {
  expect_setequal(names(base_colors()), c("A", "C", "G", "T", "N"))
  expect_equal(bam$keys$reads$label, "Reads")
  expect_equal(unique(as.character(bam$reads$color)), bam$keys$reads$color)
  p <- ggplot2::ggplot_build(ggplot2::autoplot(bam))
  expect_equal(unique(p$data[[1]]$fill), bam$keys$reads$color)
  expect_equal(nrow(p$data[[7]]), nrow(bam$mismatches))
  cov <- ggplot2::ggplot_build(ggplot2::autoplot(bam, "coverage"))
  expect_equal(nrow(cov$data[[1]]), nrow(bam$coverage))
})

test_that("every mark takes the engine's color, and every key the browser's wording", {
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700")
  for (table in c("mismatches", "gaps", "insertions", "clips", "coverage",
    "allele_coverage", "interbase_coverage", "indicators", "junctions")) {
    expect_type(a[[table]]$color, "character")
    expect_false(anyNA(a[[table]]$color))
  }
  expect_false(identical(unique(a$gaps$color[a$gaps$type == "skip"]),
    unique(a$gaps$color[a$gaps$type == "deletion"])))
  expect_equal(attr(a$keys$junctions, "title"), "Aggregate arcs")
  expect_equal(a$keys$junctions$label, "Forward transcript strand")
  expect_equal(attr(a$keys$interbase, "title"), "Insertions and clips")
  expect_equal(attr(a$keys$bases, "title"), "Base")
  expect_setequal(as.character(a$keys$bases$color),
    unique(as.character(c(a$mismatches$color, a$allele_coverage$color))))
})

test_that("reads fill as the display's color object paints them, with its key", {
  s <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(encoding = list(color = list(field = "strand"))))
  expect_equal(attr(s$keys$reads, "title"), "Read colors")
  expect_equal(s$keys$reads$label, c("Forward strand", "Reverse strand"))
  expect_equal(unique(s$reads$color[s$reads$strand == 1]), s$keys$reads$color[1])
  expect_equal(unique(s$reads$color[s$reads$strand == -1]), s$keys$reads$color[2])
  expect_equal(unique(s$reads$level[s$reads$strand == 1]), "1")
  expect_equal(unique(s$reads$level[s$reads$strand == -1]), "-1")
  p <- ggplot2::ggplot_build(ggplot2::autoplot(s))
  expect_setequal(unique(p$data[[1]]$fill), s$keys$reads$color)

  own <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(encoding = list(color = list(field = "strand",
      scale = list(range = c("#ff0000", "#0000ff")),
      legend = list(title = "Mine")))))
  expect_equal(unique(own$reads$color[own$reads$strand == 1]), "#ff0000")
  expect_equal(attr(own$keys$reads, "title"), "Mine")

  m <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(encoding = list(color = list(field = "mapq"))))
  expect_equal(attr(m$keys$reads, "title"), "Mapping quality")
  expect_true(all(m$reads$color %in% m$keys$reads$color))
  expect_equal(m$reads$level, as.character(m$reads$mapq))
})

test_that("the display's filter list keeps the reads it keeps", {
  r <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
    display = list(filter = list(list(field = "flags.REVERSE", equal = TRUE))))
  expect_true(all(r$reads$strand == -1))
  expect_gt(nrow(r$reads), 0)
  expect_lt(nrow(r$reads), nrow(bam$reads))
})

test_that("svSignal only and exclude split the reads between them", {
  locus <- "chr3:25,357,600-25,361,000"
  bam <- extdata("colo829_tumor_der3.bam")
  read <- function(equal) jbrowse_alignments(bam, locus,
    display = list(filter = list(list(field = "svSignal", equal = equal))))
  all <- jbrowse_alignments(bam, locus)
  only <- read(TRUE)
  none <- read(FALSE)
  expect_gt(nrow(only$reads), 0)
  expect_gt(nrow(none$reads), 0)
  expect_equal(nrow(only$reads) + nrow(none$reads), nrow(all$reads))
})

test_that("a remote BAM reads over HTTP", {
  skip_on_cran()
  skip_if_offline("jbrowse.org")
  u <- "https://jbrowse.org/code/jb2/main/test_data/volvox/volvox-sorted.bam"
  r <- jbrowse_alignments(u, "ctgA:1,001-2,000")
  expect_gt(nrow(r$reads), 100)
})

test_that("a file overwritten in place is read again", {
  dir <- tempfile()
  dir.create(dir)
  path <- file.path(dir, "x.bam")
  put <- function(f) {
    file.copy(extdata(f), path, overwrite = TRUE)
    file.copy(extdata(paste0(f, ".bai")), paste0(path, ".bai"), overwrite = TRUE)
  }
  put("volvox-sorted.bam")
  first <- jbrowse_alignments(path, "ctgA:401-1,300")
  Sys.sleep(1.1)
  put("spliced.bam")
  second <- jbrowse_alignments(path, "ctgA:401-1,300")
  fresh <- jbrowse_alignments(extdata("spliced.bam"), "ctgA:401-1,300")
  expect_false(nrow(first$reads) == nrow(second$reads))
  expect_equal(second$reads$name, fresh$reads$name)
})

test_that("a path with %, ? and # in it reads", {
  odd <- if (.Platform$OS.type == "windows") "dir 50%41 a#c" else "dir 50%41 a?b#c"
  dir <- file.path(tempfile(), odd)
  dir.create(dir, recursive = TRUE)
  path <- file.path(dir, "x.bam")
  file.copy(extdata("volvox-sorted.bam"), path)
  file.copy(extdata("volvox-sorted.bam.bai"), paste0(path, ".bai"))
  expect_equal(nrow(jbrowse_alignments(path, "ctgA:1,001-6,000")$reads), 982)
})

test_that("a region over a limit is refused naming R's argument", {
  bam <- extdata("volvox-sorted.bam")
  expect_error(jbrowse_alignments(bam, "ctgA:1-50,000", byte_limit = 1000),
    "ctgA:1-50,000 needs [0-9,]+ bytes of alignments, past `byte_limit` \\(1,000 bytes\\)",
    class = "ggjbrowse_too_large")
  expect_error(jbrowse_alignments(bam, c("ctgA:1-20,000", "ctgA:30,001-40,000"),
    span_limit = 1000), paste0("ctgA:1-20,000, ctgA:30,001-40,000 span 30,000 ",
      "bp of alignments in total, past `span_limit` \\(1,000 bp\\)"),
    class = "ggjbrowse_too_large")
  limit <- tryCatch(jbrowse_features(extdata("volvox.sort.gff3.gz"),
    "ctgA:1-50,000", byte_limit = 10), error = identity)
  expect_s3_class(limit, "ggjbrowse_too_large")
  expect_equal(limit$limit, "byte_limit")
})

test_that("a display slot the schema refuses is named", {
  expect_error(jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1-400",
    display = list(unit = "bogus")), "`display\\$unit` is \"bogus\"",
    class = "ggjbrowse_bad_display")
  expect_error(jbrowse_features(extdata("volvox.sort.gff3.gz"), "ctgA:1-400",
    display = list(compactness = "huge")), "`display\\$compactness`",
    class = "ggjbrowse_bad_display")
})

test_that("a whole file reads the contigs its index shows reads on, to the assembly's lengths", {
  cram <- extdata("gapdh_direct_rna.cram")
  fa <- extdata("gapdh_hg38.fa.gz")
  listed <- file_contigs(alignments_adapter(cram, NULL), assembly_config(fa))
  listed <- listed[!listed$has_data %in% FALSE, ]
  expect_equal(listed$chrom, "chr12")
  expect_equal(listed$end, 6570000)
  whole <- jbrowse_alignments(cram, assembly = fa)
  expect_equal(max(whole$regions$end), 6570000)
  expect_equal(nrow(whole$reads), nrow(jbrowse_alignments(cram,
    "chr12:1-6,570,000", assembly = fa)$reads))
})

test_that("a whole file spanning past span_limit is refused before any read", {
  expect_error(jbrowse_alignments(extdata("gapdh_direct_rna.bam")),
    "the whole file spans 3,217,346,917 bp over 3366 contigs, past `span_limit`")
})

test_that("regions spanning past span_limit in all are refused", {
  loci <- c("ctgA:1-3,000", "ctgA:10,001-13,000")
  expect_error(jbrowse_alignments(extdata("volvox-sorted.bam"), loci,
    span_limit = 5000), "6,000 bp of alignments in total, past `span_limit`")
  expect_no_error(jbrowse_alignments(extdata("volvox-sorted.bam"), loci,
    span_limit = 6000))
})

test_that("reads draw at the display's read height, and the pileup band is as tall as its rows", {
  bam <- extdata("volvox-sorted.bam")
  read_at <- function(h) jbrowse_alignments(bam, "ctgA:1,001-9,000",
    display = list(pileup = list(mark = list(height = h))))
  normal <- read_at(7)
  compact <- read_at(3)
  expect_equal(compact$display$pileup$mark$height, 3)
  body <- function(x) {
    d <- ggplot2::layer_data(ggplot2::ggplot(x) + geom_jbrowse_reads(), 1)
    unique(round(d$ymax - d$ymin, 6))
  }
  expect_equal(body(normal), 7 / 9, tolerance = 1e-5)
  expect_equal(body(compact), 1)
  rows <- max(normal$reads$row) + 1
  tall <- jbrowse_stack(normal)
  short <- jbrowse_stack(compact)
  expect_equal(tall$patches$layout$heights, c(45, rows * 9))
  expect_equal(short$patches$layout$heights, c(45, rows * 3))
  expect_lt(jbrowse_height(short), jbrowse_height(tall))
})

test_that("a short pileup's figure is still tall enough for its keys", {
  r <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-1,400",
    display = list(pileup = list(mark = list(height = 1)), encoding = list(color = list(field = "strand"))))
  fig <- jbrowse_stack(r)
  bands <- sum(fig$patches$layout$heights) / PX_PER_INCH + 0.86
  expect_lt(bands, 2)
  expect_gt(jbrowse_height(fig), 2.2)
  expect_equal(jbrowse_height(fig & ggplot2::theme_classic()),
    jbrowse_height(fig), tolerance = 0.2)
})

test_that("a base modification call draws at least a display pixel wide", {
  m <- jbrowse_alignments(extdata("methylation_clip.bam"), "20:10,001-22,000",
    assembly = extdata("hg38_clip.fa"),
    display = list(pileup = list(bases = list(show = TRUE, encoding = list(color = "modifications")))))
  d <- ggplot2::layer_data(ggplot2::ggplot(m) + geom_jbrowse_modifications(), 1)
  expect_true(all(d$xmax - d$xmin >= 12000 / 1500 - 1e-9))
})

test_that("a chain's same-strand overlapping segments keep one row and come back as overlap spans", {
  dup <- extdata("volvox-tandem-dup.bam")
  locus <- "ctgA:501-4,500"
  chained <- jbrowse_alignments(dup, locus, display = list(unit = "chain"))
  expect_equal(nrow(unique(chained$reads[c("name", "row")])), 2)
  expect_gt(nrow(chained$overlaps), 0)
  expect_true(all(chained$overlaps$end > chained$overlaps$start))
  expect_setequal(chained$overlaps$row, chained$reads$row)
  expect_equal(unique(chained$overlaps[c("start", "end")]),
    data.frame(start = 2000, end = 3000))
  key <- chained$keys$reads
  overlap_rows <- grepl("overlap here$", key$label)
  expect_true(any(overlap_rows))
  expect_true(all(which(overlap_rows) > sum(!overlap_rows)))
  expect_setequal(key$color[overlap_rows], unique(chained$overlaps$color))
  expect_equal(nrow(jbrowse_alignments(dup, locus)$overlaps), 0)
  thin <- jbrowse_alignments(dup, locus, display = list(unit = "chain",
    pileup = list(mark = list(height = 2))))
  expect_equal(nrow(thin$overlaps), 0)
  expect_false(any(grepl("overlap here$", thin$keys$reads$label)))
})

test_that("a read that folds back over itself puts its arms on two rows joined by elbows", {
  folds <- jbrowse_alignments(extdata("colo829_tumor_der3.bam"),
    "chr3:25,358,500-25,359,800",
    display = list(unit = "chain", filter = list(list(field = "split", equal = TRUE))))
  expect_equal(nrow(folds$overlaps), 0)
  reads <- folds$reads
  expect_true(all(tapply(reads$strand, reads$row,
    function(s) length(unique(s))) == 1))
  joins <- folds$connectors
  expect_gt(nrow(joins), 0)
  from <- reads[match(joins$read, reads$read), ]
  to <- reads[match(joins$mate, reads$read), ]
  expect_equal(from$name, to$name)
  expect_equal(joins$row, from$row)
  expect_equal(joins$end_row, to$row)
  expect_true(all(from$row != to$row))
  expect_equal(from$strand, -to$strand)
  expect_setequal(joins$kind, c("elbowAlongRow", "elbowAlongEndRow"))
  path <- ggplot2::layer_data(ggplot2::ggplot(folds) +
    geom_jbrowse_connectors(), 1)
  nearest <- function(i, corner) {
    p <- path[path$group == i, ]
    along <- (p$x - joins$start[i]) / (joins$end[i] - joins$start[i])
    down <- (p$y - 0.5 - joins$row[i]) / (joins$end_row[i] - joins$row[i])
    min(sqrt((along - corner[1])^2 + (down - corner[2])^2))
  }
  turn <- function(kind) if (kind == "elbowAlongRow") c(1, 0) else c(0, 1)
  for (i in seq_len(nrow(joins))) {
    expect_lt(nearest(i, turn(joins$kind[i])), 0.25)
    expect_gt(nearest(i, rev(turn(joins$kind[i]))), 0.5)
  }
})

test_that("a paired read split by an inversion paints the tint of its junction's pair color, keyed under it", {
  a <- jbrowse_alignments(extdata("volvox-simple-inv-paired.bam"),
    "ctgA:18,001-32,000", display = list(unit = "chain"))
  split <- a$reads[a$reads$level == "splitInversionLL", ]
  expect_gt(nrow(split), 0)
  expect_equal(unique(split$color), "#94c294")
  expect_false("splitInverted" %in% a$reads$level)
  key <- a$keys$reads
  expect_equal(key$label[1:2], c("LL - Both mates forward strand",
    "Split paired-end read (LL-type)"))
  expect_equal(key$color[2], "#94c294")
  drawn <- ggplot2::layer_data(ggplot2::autoplot(a, "pileup"), 1)
  expect_true("#94c294" %in% drawn$fill)
})

test_that("a chain with no color field set is colored by insert size and orientation", {
  colo <- extdata("colo829_tumor_der3.bam")
  locus <- "chr3:25,358,500-25,359,800"
  alone <- jbrowse_alignments(colo, locus, display = list(unit = "chain"))
  written <- jbrowse_alignments(colo, locus, display = list(unit = "chain",
    encoding = list(color = list(field = "insertSizeAndOrientation"))))
  expect_gt(length(unique(alone$reads$color)), 1)
  expect_equal(alone$reads$color, written$reads$color)
  expect_equal(alone$keys$reads, written$keys$reads)
  plain <- jbrowse_alignments(colo, locus)
  expect_equal(length(unique(plain$reads$color)), 1)
})

test_that("folded reads stack in two blocks by the strand on their upper row", {
  folds <- jbrowse_alignments(extdata("colo829_tumor_der3.bam"),
    "chr3:25,358,500-25,359,800",
    display = list(unit = "chain", filter = list(list(field = "split", equal = TRUE))))
  reads <- folds$reads
  upper <- tapply(seq_len(nrow(reads)), reads$name, function(i) {
    if (length(unique(reads$row[i])) > 1) reads$strand[i][which.min(reads$row[i])] else NA
  })
  top_row <- tapply(reads$row, reads$name, min)
  stacked <- !is.na(upper)
  down_the_pile <- upper[stacked][order(top_row[stacked])]
  expect_gt(length(down_the_pile), 4)
  expect_equal(sum(diff(down_the_pile) != 0), 1)
  expect_equal(unname(down_the_pile[1]), 1)
})

test_that("a stacked pileup draws at the width its stack's tracks were read at", {
  locus <- "chr12:6,534,201-6,538,700"
  reads <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), locus)
  genes <- jbrowse_features(extdata("gapdh_gencode.gff3.gz"), locus,
    width = 2500)
  built <- function(p) lapply(ggplot2::ggplot_build(p)$data, function(d)
    d[setdiff(names(d), c("PANEL", "group"))])
  pileup <- built(jbrowse_stack(genes, reads))
  expect_equal(pileup, built(autoplot(reads, "pileup", width = 2500)))
  expect_false(identical(pileup, built(autoplot(reads, "pileup"))))
})

test_that("an empty display slot reads as the display's defaults", {
  bam <- extdata("arabidopsis_wgbs.bam")
  fa <- extdata("arabidopsis_tair10.fa.gz")
  locus <- "NC_003070.9:4,406,001-4,407,000"
  read <- function(unmodified) jbrowse_alignments(bam, locus,
    assembly = fa, display = list(pileup = list(bases = list(show = TRUE,
      encoding = list(color = "bisulfite"), unmodified = unmodified))))
  expect_no_warning(empty <- read(list()))
  expect_equal(empty$modifications, read(NULL)$modifications)
  expect_error(read(I(list())), "not \\[\\]")
})

test_that("the sequence band asks for the reference it draws", {
  a <- jbrowse_alignments(extdata("arabidopsis_wgbs.bam"),
    "NC_003070.9:4,406,001-4,406,300")
  expect_error(autoplot(a, "sequence"), "assembly =")
})

test_that("every section keys the track's read colors, insertions and clips", {
  a <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
    "chr1:197,786,900-197,789,700", display = list(unit = "chain", encoding = list(color = list(field = "insertSizeAndOrientation")), facet = list(field = "split")))
  flat <- function(p) c(if (inherits(p, "patchwork"))
    unlist(lapply(p$patches$plots, flat), recursive = FALSE), list(p))
  keyed <- lapply(flat(autoplot(a)), function(p)
    unlist(lapply(drawn_guides(p), `[[`, "color")))
  for (key in a$keys[c("reads", "interbase")]) {
    sections <- Filter(function(k) any(k %in% key$color), keyed)
    expect_length(sections, 2)
    for (k in sections) expect_true(all(key$color %in% k))
  }
})

test_that("a stack draws a key two tracks share once, with every entry either holds", {
  locus <- "chr1:197,786,900-197,789,700"
  tumor <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"), locus)
  normal <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"), locus,
    display = list(filter = list(
      list(field = "flags.SUPPLEMENTARY", equal = FALSE))))
  expect_true("Hard clip" %in% tumor$keys$interbase$label)
  expect_false("Hard clip" %in% normal$keys$interbase$label)
  collected <- function(fig) {
    grob <- patchwork::patchworkGrob(fig)
    text <- character(0)
    walk <- function(g) {
      if (inherits(g, "text") || inherits(g, "titleGrob")) {
        text <<- c(text, g$label)
      }
      for (child in c(g$children, g$grobs)) walk(child)
    }
    for (box in grob$grobs[startsWith(grob$layout$name, "guide-box")]) {
      walk(box)
    }
    text
  }
  for (fig in list(jbrowse_stack(tumor, normal), jbrowse_stack(normal, tumor))) {
    text <- collected(fig)
    expect_equal(sum(text == "Insertions and clips"), 1)
    expect_equal(sum(text == "Hard clip"), 1)
    expect_equal(sum(text == "Base"), 1)
  }

  locus <- "chr12:6,534,201-6,538,700"
  forward <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), locus,
    display = list(pileup = list(show = FALSE)))
  expect_equal(unique(forward$junctions$strand), 1)
  reverse <- forward
  reverse$junctions$strand <- -1
  reverse$junctions$color <- "#8f8fd8"
  reverse$keys$junctions <- key_frame("Reverse transcript strand", "#8f8fd8",
    "Aggregate arcs")
  text <- collected(jbrowse_stack(forward, reverse))
  expect_equal(sum(text == "Aggregate arcs"), 1)
  expect_equal(sum(text %in% c("Forward transcript strand",
    "Reverse transcript strand")), 2)
})

test_that("the junction band draws the junctions the display shows, at its heights and strokes", {
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700")
  j <- a$junctions
  expect_gt(sum(!j$shown), 0)
  drawn <- ggplot2::layer_data(ggplot2::ggplot(a) + geom_jbrowse_junctions())
  expect_equal(length(unique(drawn$group)), sum(j$shown))
  shown <- j[j$shown, ]
  expect_equal(tapply(drawn$y, drawn$group, max), shown$arc_height,
    tolerance = 1e-3, ignore_attr = TRUE)
  expect_equal(tapply(drawn$linewidth, drawn$group, unique),
    shown$stroke_width / PX_PER_INCH * 96 / ggplot2::.pt,
    ignore_attr = TRUE)
  a$junctions$shown <- TRUE
  every <- ggplot2::layer_data(ggplot2::ggplot(a) + geom_jbrowse_junctions())
  expect_equal(length(unique(every$group)), nrow(j))
})

test_that("a junction's stroke and opacity are the engine's, 1 to 6 px on a log scale of its reads, a wider one more see-through", {
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700")
  j <- a$junctions
  expect_equal(j$stroke_width, pmin(6, pmax(1, 1.25 * log10(j$count + 1))))
  expect_equal(j$opacity, 1 - 0.45 * (j$stroke_width - 1) / 5)
  expect_equal(j$opacity[j$stroke_width == 1], rep(1, sum(j$stroke_width == 1)))
  expect_lt(min(j$opacity), 1)
  drawn <- ggplot2::layer_data(ggplot2::ggplot(a) + geom_jbrowse_junctions())
  expect_equal(tapply(drawn$alpha, drawn$group, unique), j$opacity[j$shown],
    ignore_attr = TRUE)
})

test_that("a split junction's arc ends in two breakend feet, each the engine's length and running the way its class says, and each arc paints before its own feet in the rows' order", {
  a <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
    "chr1:197,786,900-197,789,700", display = list(unit = "chain"))
  j <- a$junctions[a$junctions$shown, ]
  expect_setequal(paste(j$level, j$start_foot, j$end_foot),
    c("LL -1 -1", "RR 1 1"))
  drawn <- ggplot2::layer_data(ggplot2::ggplot(a) +
    geom_jbrowse_junctions(width = 1400))
  points <- table(drawn$group)
  expect_equal(as.vector(points), rep(c(48, 2, 2), nrow(j)))
  per <- function(d, column, f) as.vector(tapply(d[[column]], d$group, f))
  arcs <- drawn[drawn$group %in% names(points)[points == 48], ]
  expect_equal(per(arcs, "colour", unique), j$color)
  feet <- drawn[drawn$group %in% names(points)[points == 2], ]
  reach <- a$glyph$footPx / px_of(a, 1400)
  expect_equal(a$glyph$footPx, 20)
  expect_equal(per(feet, "x", function(x) x[1]),
    as.vector(rbind(j$start, j$end)))
  expect_equal(per(feet, "x", diff),
    as.vector(rbind(j$start_foot, j$end_foot)) * reach)
  expect_equal(per(feet, "linewidth", unique),
    rep(px_to_linewidth(j$stroke_width), each = 2))
  expect_equal(per(feet, "colour", unique), rep(j$color, each = 2))
  expect_equal(per(feet, "y", unique),
    rep(j$stroke_width / 2 * JUNCTION_BAND_TOP / a$band_stack[["junctions"]],
      each = 2))
})

test_that("junctions come in the order the band paints them, so the better supported of two on one pair of feet draws last, and a section's joins between contigs after its junctions within one", {
  a <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
    "chr1:197,786,900-197,789,700", display = list(unit = "chain"))
  j <- a$junctions
  join <- j$end_chrom != j$chrom
  expect_true(any(join))
  expect_false(any(tapply(join, j$section, is.unsorted)))
  expect_false(any(tapply(j$count, paste(j$section, join), is.unsorted)))
  twins <- j[j$start == 197787658 & j$end == 197788854, ]
  expect_setequal(twins$level, c("RR", "LL"))
  expect_equal(twins$count, c(10, 10))
})

test_that("a foot stops at the edge of its region, one where two regions meet hangs from the region it runs into, one at a gap draws nothing, and a junction with a foot on no region of several is not drawn", {
  feet_at <- function(cut, resume = cut + 1) {
    a <- on_axis(jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
      c(sprintf("chr1:197,786,900-%d", cut), sprintf("chr1:%d-197,789,700",
        resume)), display = list(unit = "chain")))
    j <- shown_junctions(a)
    f <- breakend_feet(a, j, 1400)
    starts <- f[abs(f$id - f$arc - 1 / 3) < 1e-9, ]
    list(a = a, j = j, arc = starts$arc[c(TRUE, FALSE)],
      from = starts$x[c(TRUE, FALSE)], tip = starts$x[c(FALSE, TRUE)],
      reach = a$glyph$footPx / px_of(a, 1400))
  }
  f <- feet_at(197787668)
  expect_equal(unique(f$j$end_region), 2)
  expect_equal(f$arc, seq_len(nrow(f$j)))
  edge <- f$a$regions$cum_end[1]
  cut_short <- f$j$start_region == 1 & f$j$start_foot > 0
  expect_gt(sum(cut_short), 0)
  expect_gt(sum(!cut_short), 0)
  expect_equal(f$tip[cut_short], rep(edge, sum(cut_short)))
  expect_true(all(edge - f$from[cut_short] < f$reach))
  expect_equal((f$tip - f$from)[!cut_short],
    (f$j$start_foot * f$reach)[!cut_short])
  meeting <- feet_at(197787658)
  twins <- meeting$j[meeting$j$count == 10, ]
  expect_setequal(twins$start_foot, c(-1, 1))
  expect_equal(twins$start_region, ifelse(twins$start_foot < 0, 1, 2))
  expect_equal(meeting$arc, seq_len(nrow(meeting$j)))
  on_edge <- feet_at(197787658, 197788001)
  at_edge <- on_edge$j$start == on_edge$a$regions$cum_end[1] &
    on_edge$j$start_foot > 0
  expect_gt(sum(at_edge), 0)
  expect_equal(on_edge$arc, which(!at_edge))
  spliced <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    c("chr12:6,534,201-6,535,700", "chr12:6,537,201-6,538,700"))
  off <- is.na(spliced$junctions$start_region) |
    is.na(spliced$junctions$end_region)
  expect_gt(max(spliced$junctions$count[off]),
    min(spliced$junctions$count[spliced$junctions$shown]))
  expect_false(any(spliced$junctions$shown[off]))
})

test_that("a split read joining two contigs is one junction ending on end_chrom, drawn where regions hold both its ends as a dome half as high as its feet lie apart, held at the band's reach, its feet the way its pieces keep them", {
  bam <- extdata("volvox-translocation.bam")
  a <- jbrowse_alignments(bam, c("ctgA:19,501-20,500", "ctgB:2,501-3,500"))
  j <- a$junctions
  expect_equal(as.list(j[j$end_chrom != j$chrom,
    c("chrom", "start", "end_chrom", "end", "count", "class", "arc_height",
      "start_region", "end_region", "start_foot", "end_foot", "shown")]),
    list(chrom = "ctgA", start = 20000, end_chrom = "ctgB", end = 3000,
      count = 6, class = "translocation", arc_height = 0, start_region = 1,
      end_region = 2, start_foot = -1, end_foot = 1, shown = TRUE))
  expect_equal(sum(j$shown), 1)
  band <- a$band_stack[["junctions"]]
  stroke <- j$stroke_width[j$shown]
  feet_apart <- 21024 - 20000
  axis_bp <- 21524 - 19500
  drawn <- function(width) {
    d <- ggplot2::layer_data(ggplot2::ggplot(a) +
      geom_jbrowse_junctions(width = width))
    split(d, d$group)
  }
  narrow <- drawn(100)
  expect_equal(lengths(lapply(narrow, `[[`, "x")), c(48, 2, 2),
    ignore_attr = TRUE)
  expect_equal(range(narrow[[1]]$x), c(20000, 21024))
  reach <- band / JUNCTION_BAND_TOP
  apex <- feet_apart * 100 / axis_bp / 2 / reach
  expect_equal(max(narrow[[1]]$y), apex, tolerance = 1e-3)
  expect_equal(max(drawn(200)[[1]]$y), 2 * apex, tolerance = 1e-3)
  expect_equal(max(drawn(1500)[[1]]$y), 1 - stroke / 2 / reach,
    tolerance = 1e-3)
  expect_equal(vapply(narrow[2:3], function(f) f$x[1], 0), c(20000, 21024),
    ignore_attr = TRUE)
  expect_equal(vapply(narrow[2:3], function(f) sign(diff(f$x)), 0), c(-1, 1),
    ignore_attr = TRUE)
  label <- ggplot2::layer_data(ggplot2::ggplot(a) +
    geom_jbrowse_junction_counts(width = 100))
  expect_equal(label$label, 6)
  expect_equal(label$y, apex, tolerance = 1e-3)
  one <- jbrowse_alignments(bam, "ctgA:19,501-20,500")
  expect_equal(one$junctions$end_chrom, "ctgB")
  expect_false(one$junctions$shown)
  expect_equal(nrow(ggplot2::layer_data(ggplot2::ggplot(one) +
    geom_jbrowse_junctions())), 0)
})

test_that("a junction whose start lies in no region keeps its own contig, names no start region, and draws in its end's", {
  a <- jbrowse_alignments(extdata("volvox-translocation.bam"),
    c("ctgB:2,501-3,500", "ctgA:1-1,000"))
  j <- a$junctions[a$junctions$end_chrom == "ctgB" & a$junctions$end == 3000, ]
  expect_equal(as.list(j[c("chrom", "start", "start_region", "end_region",
    "region", "shown")]), list(chrom = "ctgA", start = 20000,
    start_region = NA_integer_, end_region = 1L, region = 1L, shown = FALSE))
  expect_equal(nrow(bam$junctions), 0)
  expect_type(bam$junctions$start_region, "integer")
  expect_type(bam$junctions$chrom, "character")
})

test_that("a junction's chrom and end_chrom are spelled as the regions spell their contigs, and as the file does a contig no region names", {
  aliases <- withr::local_tempfile(lines = c("ctgA\tA", "ctgB\tB"))
  volvox <- jbrowse_assembly(extdata("volvox.fa"), aliases, "volvox")
  bam <- extdata("volvox-translocation.bam")
  both <- jbrowse_alignments(bam, c("A:19,501-20,500", "B:2,501-3,500"),
    assembly = volvox)$junctions
  expect_equal(both[both$end == 3000, c("chrom", "end_chrom")],
    data.frame(chrom = "A", end_chrom = "B"), ignore_attr = TRUE)
  expect_equal(both$end_chrom[both$end != 3000],
    both$chrom[both$end != 3000])
  end_only <- jbrowse_alignments(bam, "B:2,501-3,500",
    assembly = volvox)$junctions
  expect_equal(end_only[end_only$end == 3000, c("chrom", "end_chrom")],
    data.frame(chrom = "ctgA", end_chrom = "B"), ignore_attr = TRUE)
})

test_that("the read-connection band's arcs draw no breakend feet, a split read's included, as JBrowse's Per-read arcs draw none", {
  a <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
    "chr1:197,786,900-197,789,700",
    display = list(unit = "chain", readConnections = list(show = TRUE)))
  arcs <- a$arcs[a$arcs$shape == "arc", ]
  expect_true("inversion" %in% arcs$class)
  expect_false(any(c("start_foot", "end_foot") %in% names(a$arcs)))
  drawn <- ggplot2::layer_data(ggplot2::ggplot(a) +
    geom_jbrowse_arcs(width = 1400), 1)
  points <- table(drawn$group)
  expect_equal(length(points), nrow(arcs))
  expect_true(all(points > 2))
})

test_that("the junction band stands above the coverage by default, at the strip's height", {
  locus <- "chr12:6,534,201-6,538,700"
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), locus)
  expect_equal(a$display$junctions$placement, "above")
  expect_equal(names(a$band_stack)[1:2], c("junctions", "coverage"))
  expect_equal(a$band_stack[["junctions"]], 60)
  expect_equal(unique(a$junctions$band), "junctions")
  track <- ggplot2::autoplot(a)
  expect_equal(track$patches$layout$heights[1:2], c(60, 45))
  expect_s3_class(track$patches$plots[[1]]$layers[[1]]$geom,
    "GeomPath")
  short <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), locus,
    display = list(height = 100))
  expect_equal(short$band_stack[c("junctions", "coverage")],
    c(junctions = 35, coverage = 45))
  expect_equal(ggplot2::autoplot(short)$patches$layout$heights[1:2], c(35, 45))
  overlay <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), locus,
    display = list(junctions = list(placement = "overlay")))
  expect_equal(names(overlay$band_stack)[1], "coverage")
  expect_equal(overlay$band_stack[["junctions"]], 0)
  expect_equal(unique(overlay$junctions$band), "coverage")
})

test_that("a split junction draws at 1% of the depth at its feet by default, and a splice whatever its share", {
  read <- function(file, locus, gte) jbrowse_alignments(extdata(file), locus,
    display = list(filter = list(list(field = "junction.splitFraction",
      gte = gte))))
  inversion <- function(gte) read("hg00151_chr1_inversion.bam",
    "chr1:197,786,900-197,789,700", gte)
  default <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
    "chr1:197,786,900-197,789,700")
  floor <- Filter(function(p) identical(p$field, "junction.splitFraction"),
    default$display$filter)
  expect_equal(floor[[1]]$gte, 0.01)
  expect_equal(default$junctions$shown, inversion(0.01)$junctions$shown)
  raised <- inversion(0.2)
  expect_lt(sum(raised$junctions$shown), sum(default$junctions$shown))
  expect_gt(sum(raised$junctions$shown), 0)
  arcs <- function(x) sum(table(ggplot2::layer_data(
    ggplot2::ggplot(x) + geom_jbrowse_junctions())$group) > 2)
  expect_equal(arcs(raised), sum(raised$junctions$shown))
  splices <- function(x) x$junctions$shown
  locus <- "chr12:6,534,201-6,538,700"
  expect_equal(splices(read("gapdh_direct_rna.bam", locus, 0.99)),
    splices(jbrowse_alignments(extdata("gapdh_direct_rna.bam"), locus)))
})

test_that("the coverage band stacks the alleles the display shows", {
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700",
    display = list(coverage = list(alleles = list(
      filter = list(list(field = "fraction", gte = 0.2))))))
  expect_gt(sum(!a$allele_coverage$shown), 0)
  drawn <- ggplot2::layer_data(ggplot2::ggplot(a) + geom_jbrowse_alleles())
  expect_equal(nrow(drawn), sum(a$allele_coverage$shown))
  a$allele_coverage$shown <- TRUE
  every <- ggplot2::layer_data(ggplot2::ggplot(a) + geom_jbrowse_alleles())
  expect_equal(nrow(every), nrow(a$allele_coverage))
})

test_that("a result carries the display's resolved config and read pitch", {
  expect_equal(bam$display$type, "LinearAlignmentsDisplay")
  floor <- Filter(function(p) identical(p$field, "junction.reads"),
    bam$display$filter)
  expect_equal(floor[[1]]$gte, 2)
  expect_false(bam$display$readConnections$show)
  expect_equal(bam$read_pitch, list(featureHeight = 7L, featureSpacing = 2L))
  compact <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-2,000",
     display = list(pileup = list(mark = list(height = 3))))
  expect_equal(compact$read_pitch$featureSpacing, 0)
  expect_equal(read_inset(compact), 0)
})

test_that("the junction band hides non-canonical junctions where the display does", {
  read <- function(...) jbrowse_alignments(extdata("gapdh_direct_rna.bam"),
    "chr12:6,534,201-6,538,700", assembly = extdata("gapdh_hg38.fa.gz"),
    display = list(filter = list(list(field = "junction.reads", gte = 1), ...)))
  arcs <- function(x) length(unique(ggplot2::layer_data(
    ggplot2::ggplot(x) + geom_jbrowse_junctions(), 1)$group))
  shown <- read()
  odd <- shown$junctions$motif == "non-canonical" & shown$junctions$shown
  expect_gt(sum(odd), 0)
  canonical <- function(equal) list(field = "junction.canonical", equal = equal)
  expect_equal(arcs(read(canonical(TRUE))), arcs(shown) - sum(odd))
  expect_equal(arcs(read(canonical(FALSE))), sum(odd))
})

test_that("coverage stops at the region's ends, where the reads do not", {
  expect_lt(min(bam$reads$start), 1000)
  expect_gt(max(bam$reads$end), 6000)
  expect_equal(range(c(bam$coverage$start, bam$coverage$end)), c(1000, 6000))
  expect_equal(nrow(bam$coverage), 5000)
})

test_that("a band the display hides reads as an empty table", {
  hidden <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-6,000",
     display = list(coverage = list(show = FALSE)))
  expect_equal(nrow(hidden$coverage), 0)
  expect_equal(nrow(hidden$allele_coverage), 0)
  expect_equal(hidden$reads$start, bam$reads$start)
})

test_that("a read's id is its record's, where mates share a name", {
  paired <- jbrowse_alignments(extdata("volvox-simple-inv-paired.bam"),
    "ctgA:18,001-32,000")$reads
  expect_lt(length(unique(paired$name)), nrow(paired))
  expect_false(anyDuplicated(paired$id) > 0)
  later <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:3,001-6,000")$reads
  shared <- match(later$id, bam$reads$id)
  expect_gt(sum(!is.na(shared)), 100)
  expect_equal(later$start[!is.na(shared)], bam$reads$start[na.omit(shared)])
  expect_equal(later$name[!is.na(shared)], bam$reads$name[na.omit(shared)])
})

test_that("a deletion split across two regions is labelled with its whole length", {
  a <- jbrowse_alignments(
    system.file("extdata", "hg008t_cuzd1_deletion.bam", package = "ggjbrowse"),
    c("chr10:122,835,000-122,836,200", "chr10:122,836,201-122,837,500"))
  labels <- ggplot2::layer_data(ggplot2::ggplot() +
    geom_jbrowse_deletion_lengths(data = a))$label
  expect_true(all(labels > 1000))
})

test_that("a deletion's length label fades and centres on the part in view", {
  del <- extdata("hg008t_cuzd1_deletion.bam")
  one <- jbrowse_alignments(del, "chr10:122,836,801-122,837,300")
  long <- ggplot2::layer_data(ggplot2::ggplot() +
    geom_jbrowse_deletion_lengths(data = one))
  long <- long[long$label == "1798", ]
  expect_gt(nrow(long), 0)
  expect_equal(unique(long$x), (122836800 + 122837142) / 2)
  two <- jbrowse_alignments(del, c("chr10:122,835,000-122,837,135",
    "chr10:122,837,136-122,838,000"))
  pieces <- ggplot2::layer_data(ggplot2::ggplot() +
    geom_jbrowse_deletion_lengths(data = two))
  expect_true(all(pieces$x[pieces$label == "1798"] <
    two$regions$cum_end[1]))
})

test_that("a mismatch's letter fades with its box, and none draws under 5% opacity", {
  close <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-1,150")
  boxes <- ggplot2::layer_data(ggplot2::ggplot(close) +
    geom_jbrowse_mismatches())
  letters <- ggplot2::layer_data(ggplot2::ggplot(close) +
    geom_jbrowse_letters(), 1)
  expect_equal(nrow(letters), nrow(boxes))
  expect_equal(sort(letters$alpha), sort(boxes$alpha))
  faint <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-1,150",
    display = list(pileup = list(mismatches = list(encoding = list(opacity =
      list(scale = list(range = list("0", "1"))))))))
  faint$mismatches$quality <- rep(c(0, 30), length.out =
    nrow(faint$mismatches))
  kept <- ggplot2::layer_data(ggplot2::ggplot(faint) +
    geom_jbrowse_letters(), 1)
  expect_equal(nrow(kept), sum(faint$mismatches$quality == 30))
})

test_that("a filter entry the reads cannot apply warns, naming the field that asks the same", {
  bam <- extdata("volvox-sorted.bam")
  plain <- jbrowse_alignments(bam, "ctgA:1-5000")
  expect_warning(
    strand <- jbrowse_alignments(bam, "ctgA:1-5000",
      display = list(filter = list(field = "strand", equal = 1))),
    "flags.REVERSE")
  expect_equal(nrow(strand$reads), nrow(plain$reads))
})

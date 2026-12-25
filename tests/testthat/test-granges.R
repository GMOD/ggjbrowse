extdata <- function(f) system.file("extdata", f, package = "ggjbrowse")
gapdh <- "chr12:6,534,201-6,538,700"

peaks <- function() {
  GenomicRanges::GRanges("chr12", IRanges::IRanges(c(6536000, 6534500, 6537000),
    width = c(200, 300, 1)), strand = c("-", "+", "*"),
    lfc = c(-1.5, 2.25, NA), class = factor(c("lost", "gained", "gained"),
      levels = c("lost", "gained")))
}

test_that("a GRanges draws as the features it holds", {
  skip_if_not_installed("GenomicRanges")
  f <- jbrowse_features(peaks(), gapdh)$features
  f <- f[order(as.integer(f$id)), ]
  expect_equal(f$start, c(6535999, 6534499, 6536999))
  expect_equal(f$end, c(6536199, 6534799, 6537000))
  expect_equal(f$strand, c(-1, 1, 0))
  expect_equal(f$lfc, c(-1.5, 2.25, NA))
  expect_equal(f$class, peaks()$class)
})

test_that("features held in R draw as the same features in a file do", {
  held <- data.frame(chrom = "chr12", start = c(6534499, 6536999),
    end = c(6534799, 6537299), name = c("p1", "p2"), strand = c("+", "-"))
  bed <- tempfile(fileext = ".bed")
  utils::write.table(cbind(held[1:4], 0, held$strand), bed, sep = "\t",
    quote = FALSE, row.names = FALSE, col.names = FALSE)
  from_file <- jbrowse_features(bed, gapdh)
  for (strand in list(c("+", "-"), c(1, -1))) {
    held$strand <- strand
    from_r <- jbrowse_features(held, gapdh)
    expect_equal(from_r$rects, from_file$rects)
    expect_equal(from_r$labels, from_file$labels)
    expect_equal(from_r$arrows, from_file$arrows)
  }
})

test_that("a caller's columns come back as the caller holds them", {
  held <- data.frame(chrom = "chr12", start = c(6536999, 6534499),
    end = c(6537299, 6534799), id = c("b", "a"), gene = c("GAPDH", NA),
    type = c("peak", NA), day = as.Date(c("2026-01-02", NA)),
    n = c(Inf, NaN), subfeatures = "text", uniqueId = "same",
    refName = "chrX", width = c(7, 8), wait = as.difftime(1:2, units = "mins"))
  held$`log2(FC)` <- c(1, 2)
  held$hits <- list(c("x", "y"), "z")
  f <- jbrowse_features(held, gapdh)$features
  f <- f[order(as.integer(f$id)), ]
  expect_equal(f$attr_id, held$id)
  expect_equal(f$attr_gene, held$gene)
  same <- c("day", "n", "subfeatures", "uniqueId", "refName", "log2(FC)",
    "hits", "width", "wait")
  expect_equal(f[same], held[same], ignore_attr = "row.names")
  expect_equal(f$chrom, c("chr12", "chr12"))
})

test_that("a geom maps a column of features held in R on a scale of its type", {
  skip_if_not_installed("GenomicRanges")
  p <- ggplot2::ggplot(jbrowse_features(peaks()[1:2], gapdh)) +
    geom_jbrowse_glyphs(ggplot2::aes(fill = lfc))
  expect_true(inherits(ggplot2::ggplot_build(p)$plot$scales$get_scales("fill"),
    "ScaleContinuous"))
})

test_that("a GRanges' names label features with no name column", {
  skip_if_not_installed("GenomicRanges")
  x <- peaks()
  names(x) <- c("a", "b", "c")
  expect_setequal(jbrowse_features(x, gapdh)$features$name, c("a", "b", "c"))
  x$name <- c("d", "e", "f")
  expect_setequal(jbrowse_features(x, gapdh)$features$name, c("d", "e", "f"))
  # as rtracklayer::import() names a GFF3's
  imported <- peaks()
  imported$Name <- c("g", "h", "i")
  expect_setequal(jbrowse_features(imported, gapdh)$labels$text,
    c("g", "h", "i"))
})

test_that("a GPos reads as the bases it holds, as a region and as features", {
  skip_if_not_installed("GenomicRanges")
  bases <- GenomicRanges::GPos("chr12:6534500-6534502")
  bases$score <- c(1, 2, 3)
  expect_equal(jbrowse_wiggle(bases, gapdh)$bins$start, 6534499:6534501)
  expect_equal(regions_of(bases[1])$start, 6534499)
})

test_that("features held in R read under an assembly's aliases and in regions", {
  held <- data.frame(chrom = c("ctgA", "ctgB"), start = c(2000, 3000),
    end = c(2500, 3500), mark = c("a", "b"))
  two <- jbrowse_features(held, c("ctgA:1,001-9,000", "ctgB:1-6,000"))
  expect_equal(two$features$region, 1:2)
  expect_equal(two$features$mark, c("a", "b"))
  aliases <- tempfile(fileext = ".txt")
  writeLines("chr12\t12", aliases)
  held <- data.frame(chrom = "12", start = 6534499, end = 6534799, mark = "a")
  one <- jbrowse_features(held, gapdh,
    assembly = jbrowse_assembly(extdata("gapdh_hg38.fa.gz"), aliases))
  expect_equal(one$features[c("chrom", "start", "mark")],
    data.frame(chrom = "chr12", start = 6534499, mark = "a"))
})

test_that("no features held in R draw an empty track", {
  none <- data.frame(chrom = character(), start = numeric(), end = numeric())
  expect_error(jbrowse_features(none), class = "ggjbrowse_bad_region")
  expect_equal(nrow(jbrowse_features(none, gapdh)$features), 0)
})

test_that("a frame of features that would draw wrong is refused", {
  held <- data.frame(chrom = "chr12", start = 6534499, end = 6534799)
  expect_error(jbrowse_features(transform(held, seqnames = chrom), gapdh),
    "frame of features is 0-based")
  expect_error(jbrowse_features(transform(held, end = NA), gapdh), "row 1")
  expect_error(jbrowse_features(transform(held, end = 1), gapdh), "row 1")
  expect_error(jbrowse_features(held["chrom"], gapdh), "lacks start, end")
  expect_error(jbrowse_features(held[rep(1, HELD_ROWS + 1), ], gapdh),
    class = "ggjbrowse_too_large")
  expect_warning(jbrowse_features(transform(held, type = "exon"), gapdh),
    "gene models")
  expect_error(jbrowse_alignments(held, gapdh), "not a data.frame")
  expect_error(jbrowse_stack(held), "jbrowse_features\\(\\)")
})

test_that("scores held in R draw as the same scores in a bedGraph do", {
  held <- data.frame(chrom = "ctgA", start = c(100, 200, 900),
    end = c(200, 400, 950), score = c(5, 9.5, -2))
  bedgraph <- tempfile(fileext = ".bedgraph")
  utils::write.table(held, bedgraph, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE)
  from_file <- jbrowse_wiggle(bedgraph, "ctgA:1-1,000")
  from_r <- jbrowse_wiggle(held, "ctgA:1-1,000")
  same <- setdiff(names(from_file$marks), "source")
  expect_equal(from_r$marks[same], from_file$marks[same])
  expect_equal(from_r$y_scale, from_file$y_scale)
  names(held)[4] <- "signal"
  expect_error(jbrowse_wiggle(held, "ctgA:1-1,000"), "numeric `score`")
  named <- jbrowse_wiggle(held, "ctgA:1-1,000",
    display = list(encoding = list(y = list(field = "signal"))))
  expect_equal(named$marks$score, from_file$marks$score)
  short <- jbrowse_wiggle(held, "ctgA:1-1,000",
    display = list(encoding = list(y = "signal")))
  expect_equal(short$marks, named$marks)
  y <- list(encoding = list(y = "score"))
  expect_equal(jbrowse_wiggle(bedgraph, "ctgA:1-1,000", display = y)$marks,
    from_file$marks)
})

test_that("a quantitative file stating no contig length ends at its scores", {
  bedgraph <- tempfile(fileext = ".bedgraph")
  writeLines(c("ctgA\t100\t200\t5", "ctgA\t200\t400\t9"), bedgraph)
  expect_equal(jbrowse_wiggle(bedgraph)$regions$end, 400)
})

# A GRanges as a data frame, its metadata columns named as it names them
flat <- function(x) as.data.frame(x, optional = TRUE)

test_that("a table converts to the GRanges Bioconductor reads", {
  skip_if_not_installed("GenomicRanges")
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), gapdh)
  reads <- flat(jbrowse_granges(a$reads))
  # the first read as GenomicAlignments::readGAlignments() gives it
  expect_equal(min(reads$start), 6534506)
  expect_equal(reads$start, a$reads$start + 1)
  expect_equal(reads$end, a$reads$end)
  expect_equal(as.character(reads$strand),
    ifelse(a$reads$strand == 1, "+", "-"))
  expect_equal(reads$mapq, a$reads$mapq)
})

test_that("a position converts to the base there, and a table goes back in", {
  skip_if_not_installed("GenomicRanges")
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), gapdh)
  m <- flat(jbrowse_granges(a$mismatches))
  expect_equal(m$start, a$mismatches$position + 1)
  expect_true(all(m$width == 1))
  g <- jbrowse_features(extdata("gapdh_gencode.gff3.gz"), gapdh)$features
  back <- jbrowse_features(jbrowse_granges(g), gapdh)$features
  same <- c("name", "type", "start", "end", "strand")
  expect_equal(back[same], g[same])
})

test_that("a table converts whatever its columns are named, and when empty", {
  skip_if_not_installed("GenomicRanges")
  svs <- jbrowse_variants(extdata("dog10k_amy2b_svs.vcf.gz"))$variants
  expect_true("END" %in% names(svs))
  expect_equal(flat(jbrowse_granges(svs))$END, svs$END)
  a <- jbrowse_alignments(extdata("gapdh_direct_rna.bam"), gapdh)
  expect_length(jbrowse_granges(a$modifications), 0)
  own <- data.frame(chrom = "chr12", start = 0, end = 5, width = 9,
    element = "x", `log2(FC)` = 1, check.names = FALSE)
  expect_named(flat(jbrowse_granges(own)), c("seqnames", "start", "end",
    "width", "strand", "attr_width", "attr_element", "log2(FC)"))
})

test_that("a table spanning no range is refused as a GRanges", {
  skip_if_not_installed("GenomicRanges")
  a <- jbrowse_alignments(extdata("colo829_tumor_der3.bam"),
    "chr10:58,717,300-58,717,800")
  expect_error(jbrowse_granges(a$junctions), "end_chrom == chrom")
  within <- subset(a$junctions, end_chrom == chrom)
  expect_length(jbrowse_granges(within), nrow(within))
  arcs <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
    "chr1:197,786,900-197,789,700",
    display = list(readConnections = list(show = TRUE)))$arcs
  expect_gt(nrow(arcs), 0)
  expect_error(jbrowse_granges(arcs), "spans no range")
  chained <- jbrowse_alignments(extdata("hg00151_chr1_inversion.bam"),
    "chr1:197,786,900-197,789,700", display = list(unit = "chain"))
  expect_error(jbrowse_granges(chained$connectors), "spans no range")
  expect_s4_class(jbrowse_granges(subset(chained$junctions,
    end_chrom == chrom)), "GRanges")
  expect_error(jbrowse_granges(a$sections), "needs `chrom`")
  expect_error(jbrowse_granges(a), "takes one of a result's tables")
})

test_that("a layer of a GRanges' data frame draws in its own region", {
  g <- jbrowse_features(extdata("volvox.sort.gff3.gz"),
    c("ctgA:1,001-9,000", "ctgB:1-6,000"))
  drawn <- function(d) {
    p <- ggplot2::ggplot(g) + ggplot2::geom_rect(data = d,
      ggplot2::aes(xmin = start, xmax = end, ymin = 0, ymax = 5))
    ggplot2::layer_data(p, 1)[c("xmin", "xmax")]
  }
  bed <- data.frame(chrom = "ctgB", start = 2999, end = 3500)
  granges <- data.frame(seqnames = factor("ctgB"), start = 3000, end = 3500,
    width = 501, strand = "*")
  expect_equal(drawn(granges), drawn(bed))
  expect_gt(drawn(granges)$xmin, 9000)
  expect_equal(drawn(transform(granges, region = 1)), drawn(bed))
})

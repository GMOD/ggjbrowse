extdata <- function(f) system.file("extdata", f, package = "ggjbrowse")
bam <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-3,000")
library(ggplot2)

test_that("a plot-level mapping warns that jbrowse geoms map in the geom", {
  rlang::local_options(rlib_warning_verbosity = "verbose")
  expect_warning(ggplot_build(ggplot(bam, aes(fill = mapq)) +
    geom_jbrowse_reads()), "geom_jbrowse_reads\\(aes\\(fill = mapq\\)\\)")
  expect_no_warning(ggplot_build(ggplot(bam) +
    geom_jbrowse_reads(aes(fill = mapq))))
})

test_that("autoplot refuses an argument it does not take", {
  genes <- jbrowse_features(extdata("volvox.sort.gff3.gz"), "ctgA:1,001-3,000")
  expect_error(autoplot(genes, tracks = bam), "tracks")
  expect_error(autoplot(bam, trakcs = genes), "trakcs")
  expect_error(autoplot(jbrowse_wiggle(extdata("volvox_microarray_posneg.bw"),
    "ctgA:1,001-3,000"), layout = "columns"), "layout")
})

test_that("the display's colors paint as they are, and a mapped column takes its own scale", {
  default <- ggplot_build(ggplot(bam) + geom_jbrowse_reads())
  expect_null(default$plot$scales$get_scales("fill"))
  expect_setequal(default$data[[1]]$fill, unique(bam$reads$color))
  mapped <- ggplot_build(ggplot(bam) + geom_jbrowse_reads(aes(fill = mapq)))
  expect_s3_class(mapped$plot$scales$get_scales("fill"), "ScaleContinuous")
  expect_gt(length(unique(mapped$data[[1]]$fill)), 1)
  recolored <- bam
  recolored$reads$color <- ifelse(bam$reads$strand == 1, "#ff0000", "navy")
  b <- ggplot_build(ggplot(recolored) + geom_jbrowse_reads())
  expect_setequal(b$data[[1]]$fill, c("#ff0000", "navy"))
  mixed <- ggplot(bam) + geom_jbrowse_reads(aes(fill = mapq)) +
    geom_jbrowse_mismatches() + geom_jbrowse_deletions() +
    scale_fill_viridis_c()
  expect_s3_class(ggplotGrob(mixed), "gtable")
  expect_equal(layer_data(mixed, 2)$fill, bam$mismatches$color,
    ignore_attr = TRUE)
})

test_that("a geom reads its table from the plot's result or from its own data", {
  from_plot <- layer_data(ggplot(bam) + geom_jbrowse_mismatches(), 1)
  from_data <- layer_data(ggplot() + geom_jbrowse_mismatches(data = bam), 1)
  expect_equal(nrow(from_plot), nrow(bam$mismatches))
  expect_equal(from_plot$x, from_data$x)
  expect_error(ggplot_build(ggplot(bam$reads) + geom_jbrowse_reads()),
    "needs ggplot")
})

test_that("a data frame as a geom's data stands in for the table it draws", {
  s <- jbrowse_alignments(extdata("spliced.bam"), "ctgA:401-1,300",
    assembly = extdata("volvox.fa"))
  blocks <- ggjbrowse:::read_blocks(s)
  forward <- s$reads[s$reads$strand == 1, ]
  expect_error(geom_jbrowse_reads(data = forward),
    class = "ggjbrowse_parent_data")
  kept <- s
  kept$reads <- forward
  drawn <- layer_data(ggplot(kept) + geom_jbrowse_reads())
  expect_equal(nrow(drawn), sum(blocks$read %in% forward$read))
  skips <- layer_data(ggplot(s) + geom_jbrowse_skips(data = s$gaps))
  expect_equal(nrow(skips), sum(s$gaps$type == "skip"))
  common <- s$mismatches[s$mismatches$frequency > 0.5, ]
  expect_equal(nrow(layer_data(ggplot(s) +
    geom_jbrowse_mismatches(data = common))), nrow(common))
  expect_equal(nrow(layer_data(ggplot(s) +
    geom_jbrowse_junctions(data = s$junctions[1, ]))), 48)
  expect_error(geom_jbrowse_letters(data = s$mismatches), "several")
  expect_error(ggplot_build(ggplot() +
    geom_jbrowse_mismatches(data = common)),
    "replaces one of the plot's result's tables")
})

test_that("a mismatch is a base-wide rect, filled as the display paints it", {
  d <- layer_data(ggplot(bam) + geom_jbrowse_mismatches(), 1)
  expect_equal(d$xmax - d$xmin, rep(max(1, 1 / px_of(bam, NULL)), nrow(d)))
  own <- layer_data(ggplot(bam) + geom_jbrowse_mismatches(aes(fill = base)) +
    scale_fill_manual(values = c(A = "black", C = "black", G = "black",
      T = "black")), 1)
  expect_equal(unique(own$fill), "black")
})

test_that("the display's keys are guides, which an edit to the key relabels", {
  p <- ggplot(bam) + geom_jbrowse_mismatches() + guides_jbrowse(bam, "bases")
  expect_equal(names(drawn_guides(p)), "Base")
  expect_equal(drawn_guides(p)$Base$label, bam$keys$bases$label)
  renamed <- bam
  renamed$keys$bases$label[1] <- "Adenine"
  expect_equal(drawn_guides(ggplot(renamed) + geom_jbrowse_mismatches() +
    guides_jbrowse(renamed, "bases"))$Base$label[1], "Adenine")
  expect_length(drawn_guides(ggplot(bam) + geom_jbrowse_mismatches() +
    guides_jbrowse(bam, "nope")), 0)
  s <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1,001-3,000",
    display = list(encoding = list(color = list(field = "strand",
      scale = list(range = c("#FF0000", "#0000FF"))))))
  expect_setequal(unique(s$reads$color), c("#ff0000", "#0000ff"))
  key <- drawn_guides(ggplot(s) + geom_jbrowse_reads() +
    guides_jbrowse(s, "reads"))[[1]]
  expect_equal(nrow(key), 2)
  expect_setequal(key$color, c("#ff0000", "#0000ff"))
})

test_that("a key takes the plot's theme", {
  p <- ggplot(bam) + geom_jbrowse_mismatches() + guides_jbrowse(bam, "bases")
  label_size <- function(p) {
    grob <- ggplotGrob(p)
    box <- grob$grobs[[which(startsWith(grob$layout$name, "guide-box"))[1]]]
    sizes <- numeric(0)
    walk <- function(g) {
      if (inherits(g, "text") && identical(g$label, bam$keys$bases$label)) {
        sizes <<- c(sizes, g$gp$fontsize)
      }
      for (child in c(g$children, g$grobs)) walk(child)
    }
    walk(box)
    sizes
  }
  expect_equal(label_size(p + theme(legend.text = element_text(size = 13))),
    13)
  expect_false(identical(label_size(p), 13))
})

test_that("a feature track's boxes take any feature column", {
  g <- jbrowse_features(extdata("volvox.sort.gff3.gz"), "ctgA:1-25,000")
  built <- ggplot_build(ggplot(g) + geom_jbrowse_glyphs(aes(fill = type)))
  boxes <- built$data[[3]]
  expect_equal(nrow(boxes), nrow(g$rects))
  expect_equal(length(unique(boxes$fill)),
    length(unique(on_axis(g)$rects$type)))
})

drawn_frame <- function(p, layer) p$layers[[layer]]$layer_data(p$data)

test_that("a feature's marks take any column of features in a mapping", {
  g <- jbrowse_features(extdata("gapdh_gencode.gff3.gz"),
    "chr12:6,534,201-6,538,700")
  by_type <- ggplot(g) + geom_jbrowse_glyphs(aes(fill = gene_type))
  expect_equal(drawn_frame(by_type, 3)$gene_type,
    of(g$rects, g$features, "feature")$gene_type)
  expect_equal(drawn_frame(by_type, 5)$gene_type,
    rep(of(g$arrows, g$features, "feature")$gene_type, each = 3))
  expect_equal(length(unique(ggplot_build(by_type)$data[[3]]$fill)), 2)
  g$features$rank <- c(10, 20)
  ranked <- ggplot(g) + geom_jbrowse_glyphs(aes(fill = rank, colour = rank))
  expect_equal(drawn_frame(ranked, 2)$rank,
    rep(of(g$chevrons, g$features, "feature")$rank, 2))
  expect_setequal(drawn_frame(ranked, 3)$rank, c(10, 20))
  named <- ggplot(g) + geom_jbrowse_labels(aes(colour = .data[["gene_type"]]))
  expect_equal(drawn_frame(named, 1)$gene_type, g$features$gene_type)
})

test_that("a transcript's marks take its own column, or its gene's where it states none", {
  g <- jbrowse_features(extdata("gapdh_gencode.gff3.gz"),
    "chr12:6,534,201-6,538,700")
  transcript <- of(g$rects, g$subfeatures, "subfeature")
  boxes <- drawn_frame(ggplot(g) +
    geom_jbrowse_glyphs(aes(fill = transcript_type)), 3)
  expect_equal(boxes$transcript_type, transcript$transcript_type)
  expect_true("retained_intron" %in% boxes$transcript_type)
  g$features$owner <- "gene"
  g$subfeatures$owner <- ifelse(g$subfeatures$subfeature == 1, "transcript",
    NA)
  owned <- drawn_frame(ggplot(g) + geom_jbrowse_glyphs(aes(fill = owner)), 3)
  expect_equal(owned$owner,
    ifelse(g$rects$subfeature == 1, "transcript", "gene"))
})

test_that("a layer joins only the columns its mapping names and its table lacks", {
  g <- jbrowse_features(extdata("gapdh_gencode.gff3.gz"),
    "chr12:6,534,201-6,538,700")
  placed <- on_axis(g)
  plain <- ggplot(g) + geom_jbrowse_glyphs()
  expect_equal(names(drawn_frame(plain, 1)), names(placed$lines))
  expect_equal(names(drawn_frame(plain, 3)), names(placed$rects))
  mapped <- ggplot(g) + geom_jbrowse_glyphs(aes(fill = gene_type))
  expect_equal(names(drawn_frame(mapped, 1)), names(placed$lines))
  expect_equal(names(drawn_frame(mapped, 3)),
    c(names(placed$rects), "gene_type"))
  expect_equal(drawn_frame(ggplot(g) + geom_jbrowse_glyphs(aes(fill = type)),
    3)$type, of(g$rects, g$features, "feature")$type)
  expect_error(ggplot_build(ggplot(g) + geom_jbrowse_glyphs(aes(fill = nope))),
    "nope")
})

test_that("a genotype cell takes any column of its record or its row", {
  halves <- data.frame(chrom = "chr30", start = c(38258000, 38262000),
    end = c(38262000, 38265000))
  v <- jbrowse_variants(extdata("dog10k_cyp1a2_snvs.vcf.gz"), halves)
  cells <- drawn_frame(ggplot(v) +
    geom_jbrowse_genotypes(aes(alpha = QD, fill = culprit)), 1)
  record <- of(cells, v$variants, "variant")
  expect_equal(cells$QD, record$QD)
  expect_equal(cells$culprit, record$culprit)
  expect_gt(length(unique(cells$QD)), 1)
  people <- jbrowse_variants(extdata("1000g_dcst2.vcf.gz"),
    "1:155,000,001-155,050,000")
  mixed <- drawn_frame(ggplot(people) +
    geom_jbrowse_genotypes(aes(fill = ploidy, alpha = nchar(name))), 1)
  expect_equal(mixed$ploidy, of(mixed, people$rows, "name", "row")$ploidy)
  expect_equal(mixed$name, of(mixed, people$variants, "variant")$name)
})

test_that("a read's marks, a ribbon and a dotplot segment take their record's columns", {
  marks <- drawn_frame(ggplot(bam) + geom_jbrowse_mismatches(aes(alpha = mapq)),
    1)
  expect_equal(marks$mapq, of(bam$mismatches, bam$reads, "read")$mapq)
  s <- jbrowse_synteny(extdata("hg002_chr8.chain"),
    "chr8_PATERNAL:5,250,001-14,250,000",
    "chr8_MATERNAL:5,250,001-14,250,000")
  by_identity <- ggplot(s) + geom_jbrowse_ribbons(aes(fill = identity,
    colour = identity))
  for (layer in 1:2) {
    points <- drawn_frame(by_identity, layer)
    expect_equal(points$identity,
      of(points, s$alignments, "alignment")$identity)
  }
  expect_gt(length(unique(ggplot_build(by_identity)$data[[1]]$fill)), 1)
  d <- jbrowse_dotplot(extdata("hprc_amylase.paf"),
    "GRCh38#0#chr1:103,520,894-103,832,637",
    "HG00133#1#CM090045.1:103,669,666-103,981,330")
  segments <- drawn_frame(ggplot(d) +
    geom_jbrowse_dotplot(aes(colour = identity)), 1)
  expect_equal(segments$identity,
    of(d$segments, d$alignments, "alignment")$identity)
})

test_that("a multi-sample VCF reads as the display paints its genotypes", {
  v <- jbrowse_variants(extdata("dog10k_cyp1a2_snvs.vcf.gz"), "chr30:38,258,001-38,265,000")

  expect_equal(nrow(v$variants), 490)
  expect_equal(nrow(v$rows), 39)
  expect_equal(levels(v$cells$row), v$rows$name)
  expect_false("0/0" %in% v$cells$genotype)
  expect_equal(on_axis(v)$cells$start,
    of(v$cells, v$variants, "variant")$start)
  hom <- unique(v$cells$color[v$cells$genotype == "1/1"])
  genotypes <- v$keys$genotypes
  expect_equal(as.character(hom),
    genotypes$color[genotypes$label == "Alt, full dosage (hom)"])
  expect_equal(unique(as.character(v$variants$color)), "#daa520")
  for (layout in c("genomic", "columns")) {
    built <- ggplot_build(autoplot(v, layout = layout))
    expect_equal(grDevices::col2rgb(built$data[[1]]$fill),
      grDevices::col2rgb(v$keys$genotypes$color[1]))
    expect_equal(nrow(built$data[[2]]), nrow(v$cells))
  }
  p <- autoplot(v, layout = "columns")
  expect_equal(ggplot_build(p)$data[[3]]$label, v$rows$name)
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  find_labels <- function(g) {
    if (inherits(g, "ggjbrowse_row_labels")) return(g)
    for (child in c(g$grobs, g$children)) {
      found <- find_labels(child)
      if (!is.null(found)) return(found)
    }
    NULL
  }
  grob <- find_labels(ggplotGrob(p))
  drawn_pt <- function(row_pt) {
    grid::pushViewport(grid::viewport(height = grid::unit(39 * row_pt, "pt")))
    on.exit(grid::popViewport())
    drawn <- grid::makeContent(grob)$children
    if (length(drawn)) drawn[[1]]$gp$fontsize else 0
  }
  expect_equal(drawn_pt(20), 8)
  expect_equal(drawn_pt(5), 0.85 * 5)
  expect_equal(drawn_pt(2), 0)
  haplotypes <- jbrowse_variants(extdata("dog10k_cyp1a2_snvs.vcf.gz"),
    "chr30:38,258,001-38,265,000", display = list(rows = list(field = "haplotype")))
  expect_equal(nrow(haplotypes$rows), 78)
})

test_that("a key lists every label, several of one color included", {
  paired <- jbrowse_alignments(extdata("volvox-simple-inv-paired.bam"), "ctgA:18,001-32,000",
     display = list(readConnections = list(show = TRUE)))
  paired$keys$arcs$color[2] <- paired$keys$arcs$color[1]
  legend <- paired$keys$arcs
  key <- drawn_guides(ggplot(paired) + geom_jbrowse_arcs() +
    guides_jbrowse(paired, "arcs"))[[1]]
  expect_equal(key$label, legend$label)
})

test_that("a geom takes a constant in its mapping", {
  reads <- jbrowse_alignments(extdata("volvox-sorted.bam"), "ctgA:1-1,000")
  drawn <- layer_data(ggplot(reads) + geom_jbrowse_reads(aes(fill = "reads",
    alpha = 0.5)), 1)
  expect_equal(length(unique(drawn$fill)), 1)
  expect_gt(nrow(drawn), 0)
})

test_that("a factor both parents hold keeps each record's own value", {
  genes <- jbrowse_features(extdata("volvox.sort.gff3.gz"), "ctgA:1-10,000")
  genes$features$level <- factor("gene")
  genes$subfeatures$level <- factor("transcript")
  expect_no_warning(d <- with_record_columns(genes$rects, genes, "level"))
  expect_equal(levels(d$level), c("gene", "transcript"))
  expect_equal(as.character(d$level),
    ifelse(is.na(d$subfeature), "gene", "transcript"))
  genes$subfeatures$level <- "transcript"
  d <- with_record_columns(genes$rects, genes, "level")
  expect_equal(as.character(d$level),
    ifelse(is.na(d$subfeature), "gene", "transcript"))
})

test_that("the multi-layer geoms take any column of their tables", {
  paired <- jbrowse_alignments(extdata("volvox-simple-inv-paired.bam"), "ctgA:18,001-32,000",
     display = list(readConnections = list(show = TRUE)))
  domes <- layer_data(ggplot(paired) + geom_jbrowse_arcs(aes(alpha = span)), 1)
  expect_equal(length(unique(domes$group)), nrow(paired$arcs))
  expect_gt(length(unique(domes$alpha)), 1)
  g <- jbrowse_features(extdata("volvox.sort.gff3.gz"), "ctgA:1-25,000")
  built <- ggplot_build(ggplot(g) + geom_jbrowse_glyphs(aes(alpha = end - start)))
  expect_equal(nrow(built$data[[2]]), 2 * nrow(g$chevrons))
  labelled <- jbrowse_features(extdata("volvox.sort.gff3.gz"), "ctgA:1-25,000",
    width = 5000, display = list(labels = list(subfeatures = list(placement = "below"))))
  expect_true(all(labelled$labels$feature >= 1))
  sub <- labelled$labels[!is.na(labelled$labels$subfeature), ]
  expect_gt(nrow(sub), 0)
  parent <- of(sub, labelled$subfeatures, "subfeature")
  expect_equal(parent$name, sub$text)
  expect_equal(parent$feature, sub$feature)
})

test_that("the junction band keys the strands its arcs are drawn in", {
  spliced <- jbrowse_alignments(extdata("spliced.bam"), "ctgA:401-1,300")
  spliced$junctions$shown <- TRUE
  key <- drawn_guides(autoplot(spliced, "junctions"))[["Aggregate arcs"]]
  expect_equal(key$label, "Forward transcript strand")
  spliced$junctions$shown <- FALSE
  expect_length(drawn_guides(autoplot(spliced, "junctions")), 0)
})

test_that("rows take their samples file's colors under rows$color, keyed by the attribute", {
  v <- jbrowse_variants(extdata("dog10k_amy2b_svs.vcf.gz"),
    "chr6:47,340,001-47,420,000",
    samples = extdata("dog10k_amy2b_samples.tsv"),
    display = list(rows = list(color = list(field = "group"))))
  expect_equal(attr(v$keys$rows, "title"), "Group")
  expect_equal(v$keys$rows$label, c("Breed dog", "Village dog", "Gray wolf"))
  expect_setequal(as.character(unique(v$rows$color)),
    as.character(v$keys$rows$color))
  built <- ggplot_build(autoplot(v))
  bars <- built$data[[3]]
  expect_equal(nrow(bars), nrow(v$rows))
  plain <- jbrowse_variants(extdata("dog10k_amy2b_svs.vcf.gz"),
    "chr6:47,340,001-47,420,000")
  expect_true(all(plain$rows$color == ""))
  expect_false(any(vapply(autoplot(plain)$layers, function(l)
    inherits(l$geom, "GeomSegment"), NA)))
})

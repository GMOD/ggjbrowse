extdata <- function(f) system.file("extdata", f, package = "ggjbrowse")
people <- extdata("1000g_dcst2.vcf.gz")
dcst2 <- "1:155,000,001-155,050,000"
read_people <- function(display = NULL, width = 1500) {
  jbrowse_variants(people, dcst2, samples = extdata("1000g_dcst2_samples.tsv"),
    display = display, width = width)
}

layer_of <- function(p, geom) {
  i <- which(vapply(p$layers, function(l) inherits(l$geom, geom), NA))
  ggplot2::layer_data(p, i[1])
}

test_that("the rows take a saved arrangement: its order, labels and focus", {
  plain <- read_people()
  last <- utils::tail(plain$rows$name, 2)
  v <- read_people(list(rows = list(sort = rev(last),
    labels = stats::setNames(list("Proband"), last[2]))))
  expect_equal(v$rows$name[1:2], rev(last))
  expect_equal(v$rows$label[1], "Proband")
  expect_equal(v$rows$label[-1], v$rows$name[-1])
  p <- ggplot2::autoplot(v, layout = "columns")
  labels <- ggplot2::ggplot_build(p)$data
  expect_equal(labels[[length(labels)]]$label[1], "Proband")
  focused <- read_people(list(rows = list(kept = last)))
  expect_setequal(focused$rows$name, last)
  expect_setequal(as.character(unique(focused$cells$row)), last)
  one <- read_people(list(rows = list(kept = last[1], sort = last[1])))
  expect_equal(one$rows$name, last[1])
})

test_that("a facet stacks the rows in bands that hold whatever order they take", {
  v <- read_people(list(facet = list(field = "superpopulation",
    sort = I("European"))))
  expect_equal(v$bands$label[1], "European")
  expect_equal(rle(v$rows$band)$values, v$bands$key)
  expect_true(all(v$rows$band[1:20] == "European"))
  shuffled <- v
  shuffled$rows <- v$rows[rev(seq_len(nrow(v$rows))), ]
  drawn <- on_axis(shuffled)$rows
  expect_equal(rle(drawn$band)$values, v$bands$key)
  expect_equal(drawn$name[1:20], rev(v$rows$name[1:20]))
  p <- ggplot2::autoplot(v)
  bands <- layer_of(p, "GeomBandLabels")
  expect_equal(bands$label, v$bands$label)
  expect_no_error(ggplot2::ggplotGrob(p))
  expect_null(row_bands(read_people()$rows, read_people()$bands))
})

test_that("under bands a forest draws a clade per band, and a whole tree none", {
  v <- read_people(list(facet = "superpopulation"))
  m <- as.matrix(v)
  v$tree <- lapply(split(rownames(m), v$rows$band), function(r)
    stats::hclust(stats::dist(m[r, ]), "average"))
  p <- ggplot2::autoplot(v, layout = "columns")
  expect_equal(nrow(layer_of(p, "GeomTree")), 3 * (nrow(v$rows) - 5))
  drawn <- on_axis(v)$rows
  expect_equal(rle(drawn$band)$lengths, rep(20, 5))
  expect_no_error(ggplot2::ggplotGrob(p))
  whole <- v
  whole$tree <- stats::hclust(stats::dist(m), "average")
  expect_equal(nrow(layer_of(ggplot2::autoplot(whole), "GeomTree")), 0)
  part <- read_people()
  part$tree <- list(stats::hclust(stats::dist(m[5:10, ])))
  expect_equal(on_axis(part)$rows$name[1:6],
    part$tree[[1]]$labels[part$tree[[1]]$order])
})

test_that("zoomed out, records sharing a pixel fade as the display fades them", {
  alpha <- function(width, ...) {
    p <- ggplot2::ggplot(read_people(width = width)) +
      geom_jbrowse_genotypes(...)
    ggplot2::layer_data(p)$alpha
  }
  far <- alpha(300)
  expect_lt(min(far), 1)
  expect_gt(min(far), 0)
  expect_gt(mean(alpha(1e5)), mean(far))
  expect_true(all(alpha(300, layout = "columns") == 1))
  opaque <- read_people(width = 300)
  opaque$variants$opacity <- 1
  expect_true(all(ggplot2::layer_data(ggplot2::ggplot(opaque) +
    geom_jbrowse_genotypes())$alpha == 1))
  v <- read_people()
  v$variants <- v$variants[c(1, 1), ]
  v$variants$end[1] <- v$variants$start[1] + 30000
  expect_equal(density_alpha(v$variants, 50)[1], 1)
})

dogs <- extdata("dog10k_cyp1a2_snvs.vcf.gz")
cyp1a2 <- "chr30:38,258,001-38,265,000"

test_that("each record carries its FILTER and INFO, typed by the header", {
  v <- jbrowse_variants(dogs, cyp1a2)$variants
  site <- v[v$start == 38258773, ]
  expect_equal(site$alt, "C,A")
  expect_equal(site$filter, "VQSRTrancheSNP99.00to99.90")
  expect_identical(site$AC[[1]], c(33L, 1L))
  expect_identical(site$AN, 78L)
  expect_identical(site$culprit, "MQ")
  expect_type(v$AF, "list")
  expect_type(v$POSITIVE_TRAIN_SITE, "logical")
  expect_equal(sum(v$POSITIVE_TRAIN_SITE), 5)
  expect_equal(sum(v$filter == "PASS"), 22)
  expect_true(all(is.na(unlist(v$RAW_MQandDP))))
  expect_equal(sum(is.na(v$BaseQRankSum)), 4)
})

test_that("the INFO columns agree with bcftools query", {
  skip_if(Sys.which("bcftools") == "")
  # R's LD_LIBRARY_PATH can shadow the htslib bcftools was linked against
  out <- suppressWarnings(system2("bcftools", c("query", "-f",
    shQuote("%POS\\t%FILTER\\t%INFO/AC\\t%INFO/AN\\t%INFO/MQ\\t%INFO/POSITIVE_TRAIN_SITE\\n"),
    dogs), stdout = TRUE, stderr = FALSE, env = "LD_LIBRARY_PATH="))
  skip_if(!is.null(attr(out, "status")), "bcftools does not run")
  query <- utils::read.table(text = out, sep = "\t", na.strings = ".",
    col.names = c("pos", "filter", "AC", "AN", "MQ", "flag"),
    colClasses = c("integer", "character", "character", "integer",
      "numeric", "character"))
  v <- jbrowse_variants(dogs, cyp1a2)$variants
  expect_equal(v$start + 1, query$pos)
  expect_equal(v$filter, query$filter)
  expect_equal(vapply(v$AC, paste, "", collapse = ","), query$AC)
  expect_equal(v$AN, query$AN)
  expect_equal(v$MQ, query$MQ)
  expect_equal(v$POSITIVE_TRAIN_SITE, !is.na(query$flag))
})

test_that("an INFO key named like a column R adds takes an info_ prefix", {
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
    '##INFO=<ID=chrom,Number=1,Type=String,Description="A contig">',
    '##INFO=<ID=opacity,Number=1,Type=Float,Description="A share">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
      "FORMAT", "s1", sep = "\t"),
    paste("ctgA", "100", ".", "A", "G", "50", ".", "chrom=x;opacity=0.25",
      "GT", "0/1", sep = "\t")), vcf)
  v <- jbrowse_variants(vcf, "ctgA:1-1,000")
  expect_equal(v$fields$info$column, c("info_chrom", "info_opacity"))
  expect_equal(v$variants$chrom, "ctgA")
  expect_equal(v$variants$info_chrom, "x")
  expect_equal(v$variants$info_opacity, 0.25)
  expect_equal(v$variants$opacity, 1)
})

test_that("an INFO key named like a record column takes an info_ prefix", {
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
    '##INFO=<ID=type,Number=1,Type=String,Description="Named like a column">',
    '##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
      "FORMAT", "s1", sep = "\t"),
    paste("ctgA", "100", ".", "A", "G", "50", ".", "type=snv;DB;EXTRA=x,y",
      "GT", "0/1", sep = "\t"),
    paste("ctgA", "200", ".", "C", "T", "50", "q10;s50", "type=other", "GT",
      "1/1", sep = "\t")), vcf)
  v <- jbrowse_variants(vcf, "ctgA:1-1,000")
  expect_equal(v$fields$info$key, c("type", "DB", "EXTRA"))
  expect_equal(v$fields$info$column, c("info_type", "DB", "EXTRA"))
  expect_equal(v$variants$type, c("SNV", "SNV"))
  expect_equal(v$variants$info_type, c("snv", "other"))
  expect_equal(v$variants$filter, c(NA, "q10;s50"))
  expect_equal(v$variants$DB, c(TRUE, FALSE))
  expect_equal(v$variants$EXTRA, list(c("x", "y"), NA_character_))
  apart <- jbrowse_variants(vcf, data.frame(chrom = "ctgA", start = c(0, 150),
    end = c(150, 1000)))
  expect_equal(apart$variants$EXTRA, v$variants$EXTRA)
  expect_equal(apart$fields$info$key, c("type", "DB", "EXTRA"))
})

test_that("an INFO column keeps its type with no records or no values", {
  expect_equal(info_column(list(), "A", "Integer"), list())
  expect_identical(info_column(c(1L, NA), "1", "Integer"), c(1L, NA))
  expect_identical(info_column(list(c(1L, 2L), NA), "A", "Integer"),
    list(c(1L, 2L), NA_integer_))
  expect_identical(info_column(c(NA, NA), "R", "Float"),
    list(NA_real_, NA_real_))
})

test_that("a list column stays a list whatever lengths its rows share", {
  v <- jbrowse_variants(dogs, "chr30:38,259,001-38,259,200")$variants
  expect_true(all(lengths(v$AC) == 1))
  expect_type(v$AC, "list")
  expect_identical(v$AC[[1]], v$AC[[1]][1])
})

test_that("two regions bind their INFO columns, each record once", {
  halves <- data.frame(chrom = "chr30", start = c(38258000, 38262000),
    end = c(38262000, 38265000))
  both <- jbrowse_variants(dogs, halves)
  whole <- jbrowse_variants(dogs, cyp1a2)
  expect_equal(both$variants$AC, whole$variants$AC)
  expect_equal(both$variants$filter, whole$variants$filter)
  expect_equal(both$fields$info, whole$fields$info)
})

test_that("a first region with no records leaves every row and the second region's cells", {
  vcf <- system.file("extdata", "1000g_dcst2.vcf.gz", package = "ggjbrowse")
  both <- jbrowse_variants(vcf, c("1:1,001-2,000", "1:155,000,001-155,050,000"))
  alone <- jbrowse_variants(vcf, "1:155,000,001-155,050,000")
  expect_equal(both$rows$name, alone$rows$name)
  expect_equal(nrow(both$cells), nrow(alone$cells))
  expect_true(all(both$variants$region == 2))
  drawn <- ggplot2::layer_data(ggplot2::autoplot(both), 2)
  expect_equal(nrow(drawn), nrow(alone$cells))
})

test_that("a VCF with no region reads whole", {
  whole <- jbrowse_variants(dogs)
  expect_equal(whole$variants$start,
    jbrowse_variants(dogs, "chr30:1-40,000,000")$variants$start)
  expect_gt(nrow(whole$cells), 1000)
})

test_that("the result keeps the display's resolved row field, row height and config", {
  v <- jbrowse_variants(people, dcst2)
  expect_equal(v$display$type, "LinearVariantDisplay")
  expect_equal(v$display$rows$field, "sample")
  expect_equal(v$display$rows$step, "fit")
  phased <- jbrowse_variants(people, dcst2,
    display = list(rows = list(field = "haplotype", step = 4)))
  expect_equal(phased$display$rows$field, "haplotype")
  expect_equal(phased$display$rows$step, 4)
})

test_that("the rows draw at the height the display resolves, the config left as written", {
  v <- jbrowse_variants(people, dcst2)
  expect_null(v$display[["height"]])
  expect_equal(v$height, 390)
  expect_equal(v$row_height, 200 / nrow(v$rows))
  tall <- jbrowse_variants(people, dcst2, display = list(height = 300))
  expect_equal(tall$display[["height"]], 300)
  expect_equal(tall$height, 300)
  expect_equal(tall$row_height, 151 / nrow(tall$rows))
  expect_equal(track_bands(tall)$heights, 151)
  stepped <- jbrowse_variants(people, dcst2,
    display = list(height = 300, rows = list(step = 2)))
  expect_equal(stepped$row_height, 2)
  expect_equal(track_bands(stepped)$heights, 2 * nrow(stepped$rows))
})

test_that("an Integer field past R's integer range reads as doubles, not NA", {
  expect_identical(whole_numbers(c("1", NA)), c(1L, NA))
  expect_identical(whole_numbers(c(1, 2^31)), c(1, 2^31))
})

test_that("jbrowse_rows writes named vectors as maps and leaves unset members out", {
  rows <- jbrowse_rows(field = "haplotype", sort = "HG01879",
    colors = c(HG01879 = "crimson"), color = "superpopulation",
    filter = list(field = "superpopulation", oneOf = "African"))
  expect_equal(names(rows), c("field", "sort", "filter", "colors", "color"))
  expect_equal(display_config(list(rows = rows))$rows$colors,
    list(HG01879 = "crimson"))
  expect_equal(rows$color, list(field = "superpopulation"))
  expect_length(rows$filter, 1)
  expect_error(jbrowse_rows(labels = c("Dad")), "names each row")
  expect_error(jbrowse_rows(step = 0), "above 0")
})

test_that("a sample's color reaches its haplotype rows, named from HP1", {
  v <- read_people(list(rows = jbrowse_rows(field = "haplotype",
    colors = c(HG01879 = "crimson"))))
  hg01879 <- v$rows[v$rows$sample == "HG01879", ]
  expect_equal(as.character(hg01879$name), c("HG01879 HP1", "HG01879 HP2"))
  expect_equal(hg01879$color, c("#dc143c", "#dc143c"))
})

test_that("a row named after an array slot keeps its label and color as one value", {
  config <- display_config(list(rows = jbrowse_rows(
    labels = list(values = "K562 cells", hepg2 = "HepG2"),
    colors = c(category = "red"))))
  expect_identical(config$rows$labels,
    list(values = "K562 cells", hepg2 = "HepG2"))
  expect_identical(config$rows$colors, list(category = "red"))
})

test_that("a boolean stays a boolean, a named vector a map, one kept row an array", {
  config <- display_config(list(rows = list(axis = list(labels = FALSE),
    labels = c(HG01879 = "Mother"), kept = "HG01879")))
  expect_identical(config$rows$axis$labels, FALSE)
  expect_equal(config$rows$labels, list(HG01879 = "Mother"))
  expect_s3_class(config$rows$kept, "AsIs")
  v <- read_people(list(rows = list(axis = list(labels = FALSE))))
  expect_false(v$display$rows$axis$labels)
})

test_that("the rows' background is the reference grey under a cell color field", {
  v <- read_people(list(encoding = list(color = list(field = "AF"))))
  expect_false(v$keys$genotypes$label[1] == "Homozygous reference")
  background <- ggplot2::layer_data(ggplot2::autoplot(v), 1)
  expect_equal(as.character(background$fill), "#ccc")
  v$keys$genotypes$label[] <- "relabelled"
  background <- ggplot2::layer_data(ggplot2::autoplot(v), 1)
  expect_equal(as.character(background$fill), "#ccc")
})

test_that("the rows' grey background shows only while reference calls draw no cell", {
  v <- read_people()
  expect_equal(attr(v$keys$genotypes, "background"), "#ccc")
  expect_equal(nrow(ggplot2::layer_data(autoplot(v), 1)), 1)
  shown <- read_people(list(genotypes = list(reference = list(show = TRUE))))
  expect_true(is.na(attr(shown$keys$genotypes, "background")))
  expect_equal(nrow(ggplot2::layer_data(autoplot(shown), 1)), 0)
})

test_that("tracks sharing a genotype key keep its row background", {
  v <- read_people()
  stacked <- with_shared_keys(list(v, v))
  expect_equal(attr(stacked[[1]]$keys$genotypes, "background"), "#ccc")
})

test_that("a record two regions list has its samples listed once", {
  svs <- extdata("dog10k_amy2b_svs.vcf.gz")
  f <- jbrowse_features(svs, c("chr6:47,376,001-47,380,000",
    "chr6:47,385,001-47,388,000"))
  expect_equal(nrow(f$features), 2)
  expect_equal(anyDuplicated(f$samples[c("feature", "sample")]), 0)
})

drawn_px <- function(layout, row_px, res = 96) {
  v <- read_people()
  p <- ggplot2::ggplot(v) + geom_jbrowse_genotypes(layout = layout) +
    ggplot2::scale_y_reverse(expand = c(0, 0)) + ggplot2::theme_void()
  rects <- ggplot2::layer_grob(p)[[1]]
  withr::local_png(withr::local_tempfile(fileext = ".png"), width = 480,
    height = row_px * nrow(v$rows) / 96 * res, res = res)
  grid::pushViewport(grid::viewport())
  range(grid::convertHeight(grid::makeContent(rects)$height, "inches",
    valueOnly = TRUE) * 96)
}

test_that("a row thinner than a pixel draws its cells as tall as the display", {
  expect_equal(drawn_px("genomic", 0.5), c(1.5, 1.5), tolerance = 0.02)
  expect_equal(drawn_px("columns", 4), c(4, 4), tolerance = 0.02)
  expect_equal(drawn_px("genomic", 4), c(4, 4), tolerance = 0.02)
  expect_gte(min(drawn_px("columns", 0.5)), 0.98)
})

test_that("a matrix cell is at least a display pixel and a device pixel tall", {
  skip_on_os("mac")
  expect_equal(drawn_px("columns", 0.5), c(1, 1), tolerance = 0.02)
  expect_equal(drawn_px("columns", 0.5, res = 48), c(2, 2), tolerance = 0.02)
})

dcst2_vcf <- function() {
  system.file("extdata", "1000g_dcst2.vcf.gz", package = "ggjbrowse")
}

test_that("a filtered VariantAnnotation VCF draws the records it holds", {
  skip_if_not_installed("VariantAnnotation")
  locus <- GenomicRanges::GRanges("1", IRanges::IRanges(155000001, 155050000))
  vcf <- VariantAnnotation::readVcf(dcst2_vcf(), "hg19",
    param = VariantAnnotation::ScanVcfParam(which = locus))
  whole <- jbrowse_variants(dcst2_vcf(), locus)
  expect_setequal(jbrowse_variants(vcf)$variants$name, whole$variants$name)
  kept <- jbrowse_variants(vcf[1:20])
  expect_equal(kept$variants$name, names(vcf)[1:20])
  expect_equal(kept$variants$start, whole$variants$start[1:20])
  expect_equal(nrow(jbrowse_features(vcf[1:20])$features), 20)
})

test_that("a filtered vcfR object draws the records it holds", {
  skip_if_not_installed("vcfR")
  x <- vcfR::read.vcfR(dcst2_vcf(), verbose = FALSE)[1:20, ]
  v <- jbrowse_variants(x)
  expect_equal(v$variants$start, as.numeric(vcfR::getPOS(x)) - 1)
  expect_equal(nrow(v$rows), ncol(x@gt) - 1)
})

test_that("an object no reader takes is named in the error", {
  expect_error(jbrowse_variants(quote(x)), "adapter config, not a name")
})

test_that("a filter keeping no record says so, and reads empty in a region", {
  skip_if_not_installed("vcfR")
  x <- vcfR::read.vcfR(dcst2_vcf(), verbose = FALSE)[0, ]
  expect_error(jbrowse_variants(x), "holds no records",
    class = "ggjbrowse_bad_region")
  expect_warning(v <- jbrowse_variants(dcst2_vcf(), "1:1-100"), NA)
  expect_equal(nrow(v$variants), 0)
})

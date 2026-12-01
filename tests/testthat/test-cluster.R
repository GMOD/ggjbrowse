extdata <- function(f) system.file("extdata", f, package = "ggjbrowse")
vcf <- extdata("dog10k_cyp1a2_snvs.vcf.gz")
locus <- "chr30:38,258,001-38,265,000"

clustered <- function() {
  v <- jbrowse_variants(vcf, locus)
  v$tree <- stats::hclust(stats::dist(as.matrix(v)), "average")
  v
}

test_that("as.matrix() scores each ALT as the display's clustering does", {
  v <- jbrowse_variants(vcf, locus)
  m <- as.matrix(v)
  alts <- lengths(strsplit(v$variants$alt, ","))
  expect_equal(dim(m), c(nrow(v$rows), sum(alts)))
  expect_equal(rownames(m), as.character(v$rows$name))
  at <- function(cell, column = as.character(cell$variant)) {
    unname(m[as.character(cell$row), column])
  }
  biallelic <- v$cells[alts[match(v$cells$variant, v$variants$variant)] == 1, ]
  expect_equal(at(biallelic[biallelic$genotype == "0/1", ][1, ]), 1)
  expect_equal(at(biallelic[biallelic$genotype == "1/1", ][1, ]), 2)
  second <- v$cells[v$cells$genotype == "0/2", ][1, ]
  expect_equal(at(second, paste0(second$variant, c(".1", ".2"))), c(0, 1))
  nocall <- v$cells[v$cells$genotype == "./.", ][1, ]
  expect_true(all(is.na(at(nocall, grep(paste0("^", nocall$variant, "(\\.|$)"),
    colnames(m))))))
  drawn <- paste(v$cells$row, v$cells$variant)
  skipped <- which(!paste(v$rows$name[1], seq_along(alts)) %in% drawn &
    alts == 1)[1]
  expect_equal(unname(m[1, as.character(skipped)]), 0)
})

test_that("as.matrix() of haplotype rows is each haplotype's ALT", {
  h <- jbrowse_variants(vcf, locus, display = list(rows = list(field = "haplotype")))
  m <- as.matrix(h)
  expect_equal(dim(m), c(nrow(h$rows), nrow(h$variants)))
  cells <- h$cells[!is.na(h$cells$dosage), ]
  expect_equal(unname(m[cbind(as.character(cells$row),
    as.character(cells$variant))]), cells$dosage)
})

test_that("a tree of one's own draws beside the rows, each leaf at its row", {
  v <- clustered()
  n <- nrow(v$rows)
  drawn <- on_axis(v)
  segments <- tree_segments(stats::as.hclust(v$tree), drawn$rows$name)
  expect_equal(nrow(segments), 3 * (n - 1))
  leaves <- segments[segments$h == 0 & segments$y == segments$yend &
    segments$y == round(segments$y), ]
  expect_setequal(leaves$y, seq_len(n))
  expect_equal(max(segments$hend), 1)
  p <- ggplot2::autoplot(v, layout = "columns")
  trees <- Filter(function(l) inherits(l$geom, "GeomTree"), p$layers)
  expect_length(trees, 1)
  expect_length(Filter(function(l) inherits(l$geom, "GeomTree"),
    ggplot2::autoplot(jbrowse_variants(vcf, locus))$layers), 0)
  expect_no_error(ggplot2::ggplotGrob(p))
  own <- ggplot2::ggplot(v) + geom_jbrowse_genotypes(layout = "columns") +
    geom_jbrowse_tree(ggplot2::aes(colour = I("red")), span = 20) +
    ggplot2::coord_cartesian(clip = "off")
  expect_equal(nrow(ggplot2::layer_data(own, 2)), 3 * (n - 1))
  expect_no_error(ggplot2::ggplotGrob(own))
  stacked <- jbrowse_stack(jbrowse_features(extdata("dog10k_cyp1a2_snvs.vcf.gz"),
    locus), v)
  expect_no_error(patchwork::patchworkGrob(stacked))
})

test_that("rows draw in x$rows' order, or a tree's leaf order where x$tree holds one", {
  v <- jbrowse_variants(vcf, locus)
  y_of <- function(x) {
    p <- ggplot2::ggplot(x) + geom_jbrowse_genotypes()
    d <- p$layers[[1]]$layer_data(p$data)
    stats::setNames(d$y, d$sample)
  }
  reversed <- v
  reversed$rows <- v$rows[rev(seq_len(nrow(v$rows))), ]
  y <- y_of(reversed)
  expect_true(all(y[names(y) == reversed$rows$name[1]] == 1))
  expect_true(all(y[names(y) == v$rows$name[1]] == nrow(v$rows)))
  labels <- ggplot2::ggplot_build(ggplot2::autoplot(reversed))$data
  expect_equal(labels[[length(labels)]]$label, reversed$rows$name)
  kept <- v
  kept$rows <- v$rows[1:5, ]
  expect_setequal(names(y_of(kept)), v$rows$name[1:5])
  own <- v
  m <- as.matrix(v)
  own$tree <- stats::hclust(stats::dist(m), "complete")
  expect_equal(on_axis(own)$rows$name,
    own$tree$labels[own$tree$order])
  expect_equal(levels(on_axis(own)$cells$row), on_axis(own)$rows$name)
  own$tree <- stats::as.dendrogram(own$tree)
  expect_no_error(ggplot2::ggplotGrob(ggplot2::autoplot(own)))
  wrong <- v
  wrong$tree <- stats::hclust(stats::dist(m[1:5, ]))
  expect_error(ggplot2::autoplot(wrong), "label it by x\\$rows\\$name")
})

dnase <- function(display = NULL) {
  cells <- c("gm12878", "k562", "hepg2", "huvec")
  jbrowse_wiggle(list(type = "MultiWiggleAdapter",
    subadapters = lapply(seq_along(cells), function(i) list(
      type = "BigWigAdapter", name = toupper(cells[i]),
      group = c("blood", "blood", "liver", "liver")[i],
      bigWigLocation = list(uri = extdata(sprintf("hbb_dnase_%s.bw",
        cells[i])))))),
    "chr11:5,270,001-5,320,000", display = display)
}

test_that("a quantitative track's rows follow its sources with a row each, by their order or a tree's", {
  w <- dnase()
  moved <- w
  moved$sources <- w$sources[c(3, 1, 4), ]
  moved$sources$label[1] <- "HepG2"
  drawn <- on_axis(moved)
  expect_equal(drawn$rows, data.frame(index = 0:2,
    name = c("HEPG2", "GM12878", "HUVEC"),
    label = c("HepG2", "GM12878", "HUVEC")))
  expect_equal(unique(drawn$marks$row[drawn$marks$source == "HEPG2"]), 0)
  expect_equal(ggplot2::autoplot(moved)$scales$get_scales("y")$labels,
    c("HepG2", "GM12878", "HUVEC"))

  w$tree <- stats::hclust(stats::dist(as.matrix(w)), "average")
  drawn <- on_axis(w)
  leaves <- w$tree$labels[w$tree$order]
  expect_equal(drawn$rows$name, leaves)
  rows <- tree_rows(drawn)
  expect_equal(rows$name, leaves)
  expect_equal(rows$at(1:4), 4:1 - 0.5)
  segments <- ggplot2::layer_data(ggplot2::ggplot(w) +
    geom_jbrowse_wiggle() + geom_jbrowse_tree(), 8)
  expect_setequal(segments$y[segments$h == 0], 4:1 - 0.5)
})

test_that("a tree on a quantitative track with no row per source is an error naming the layout", {
  for (field in c("group", "")) {
    w <- dnase(list(rows = list(field = field)))
    w$tree <- stats::hclust(stats::dist(as.matrix(w)), "average")
    expect_error(ggplot2::autoplot(w),
      sprintf("rows\\$field = \"%s\"", field))
    expect_error(ggplot2::ggplot_build(ggplot2::ggplot(w) +
      geom_jbrowse_tree()), "the tree's leaves are sources")
    w$tree <- NULL
    expect_no_error(ggplot2::ggplotGrob(ggplot2::autoplot(w)))
  }
})

test_that("a matrix with no rows draws an empty panel", {
  v <- jbrowse_variants(vcf, locus)
  v$rows <- v$rows[0, ]
  expect_no_error(ggplot2::ggplotGrob(ggplot2::autoplot(v)))
})

test_that("a matrix stacks at the display's rows step, and fits without one", {
  fitted <- jbrowse_variants(vcf, locus)
  tall <- jbrowse_variants(vcf, locus, display = list(rows = list(step = 12)))
  rows <- nrow(fitted$rows)
  expect_equal(jbrowse_stack(fitted)$patches$layout$heights, 200)
  expect_equal(jbrowse_stack(tall)$patches$layout$heights, 12 * rows)
})

test_that("as.matrix() of rows with no cells is every row's reference call", {
  people <- extdata("1000g_dcst2.vcf.gz")
  v <- jbrowse_variants(people, "1:155,000,001-155,001,000",
    display = list(rows = jbrowse_rows(kept = "HG00096")))
  expect_equal(nrow(v$cells), 0)
  m <- as.matrix(v)
  expect_equal(dim(m), c(1, nrow(v$variants)))
  expect_true(all(m == 0))
})

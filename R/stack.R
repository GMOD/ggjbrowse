#' Stack tracks as a JBrowse view stacks them
#'
#' Each track's plot, or an alignments track's bands, one above the other in
#' the order given, on one x axis written under the last, with the keys
#' collected beside them: the figure a JBrowse view of these tracks shows.
#' Each piece is an ordinary ggplot, so `autoplot(reads, "pileup")` or a plot
#' of your own built from the same tables restyles one band. A key two tracks
#' share, such as two alignments tracks' "Insertions and clips", is drawn
#' once, listing every entry either track holds.
#'
#' Every track draws at one width, `width` or else the widest any of them was
#' read at. A [jbrowse_features()] or [jbrowse_wiggle()] track read wider
#' than that warns, since its labels and bins were laid out for more pixels
#' than it gets; any other track draws at any width.
#'
#' @param ... [jbrowse_features()], [jbrowse_wiggle()], [jbrowse_variants()]
#'   and [jbrowse_alignments()] results over the same regions, top to bottom,
#'   or lists of them; or a ggplot of your own, drawn on the stack's x axis:
#'   genomic positions over one region, and over several the axis that
#'   `ggplot(<result>)` draws on. A track's name, as an argument's or a list
#'   element's, titles its first band, as the view labels a track:
#'   `jbrowse_stack(genes, CHH = reads)`. A comparative result, which lays
#'   out several axes, stops the stack: `autoplot(<synteny result>, above =,
#'   below =)` stacks tracks over its rows. A data frame in your own plot
#'   with a `chrom` column and `start` and `end`, or `position`, lands in the
#'   region it falls in, as does `as.data.frame()` of a GRanges
#' @param width the pixels the stack draws its regions across, which
#'   [jbrowse_width()] sizes the figure by; `NULL` takes the widest `width`
#'   its tracks were read at
#' @return a patchwork
#' @export
#' @examples
#' e <- function(f) system.file("extdata", f, package = "ggjbrowse")
#' locus <- "chr12:6,534,201-6,538,700"
#' genes <- jbrowse_features(e("gapdh_gencode.gff3.gz"), locus)
#' signal <- jbrowse_wiggle(e("gapdh_phylop100way.bw"), locus)
#' reads <- jbrowse_alignments(e("gapdh_direct_rna.bam"), locus)
#' jbrowse_stack(genes, signal, reads)
#' jbrowse_stack(GENCODE = genes, phyloP = signal, reads)
jbrowse_stack <- function(..., width = NULL) {
  args <- list(...)
  tracks <- do.call(c, unname(Map(named_tracks, args,
    names(args) %||% rep("", length(args)))))
  results <- Filter(function(t) inherits(t, "jbrowse_result"), tracks)
  if (!length(results)) {
    stop("jbrowse_stack needs at least one ggjbrowse reader's result",
      call. = FALSE)
  }
  comparative <- Filter(function(t) inherits(t, COMPARATIVE), results)
  if (length(comparative)) {
    stop("jbrowse_stack stacks linear tracks on one axis, and a ",
      class(comparative[[1]])[1], " result lays out several: draw it with ",
      "autoplot(), which stacks tracks over a synteny or multi-way result's ",
      "rows as autoplot(x, above = , below = )", call. = FALSE)
  }
  same_regions(results)
  tracks <- with_shared_keys(tracks)
  px <- width %||% stack_px(results)
  stack_bands(titled_bands(tracks,
    function(track) band_of(track, results[[1]], px)))
}

# Each track's band, `as_band(track)`, titled by its name in the list
titled_bands <- function(tracks, as_band) {
  unname(Map(function(t, name) titled(as_band(t), name), tracks,
    names(tracks)))
}

# A view's own band, `height` px, between the bands of the tracks above and
# below it, its x axis kept where `main_axis` says and none drawn otherwise
around_band <- function(main, height, above, below, main_axis) {
  if (length(above) || length(below)) {
    own <- if (main_axis) sum(lengths(lapply(above, `[[`, "plots"))) + 1 else 0
    stack_bands(c(above, list(list(plots = list(main), heights = height)),
      below), axis_at = own)
  } else main
}

# An argument's tracks, a lone track named by the argument and a list's by
# its own names
named_tracks <- function(tracks, name) {
  listed <- listed_tracks(tracks)
  if (length(listed) == 1 && is.null(names(listed))) names(listed) <- name
  if (is.null(names(listed))) names(listed) <- rep("", length(listed))
  listed
}

# A band titled on its first plot, as the view labels a track above it
titled <- function(band, name) {
  if (!nzchar(name)) return(band)
  band$plots[[1]] <- band$plots[[1]] + ggplot2::labs(title = name) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 9, hjust = 0,
      margin = ggplot2::margin(0, 0, 2, 0)))
  band
}

# Tracks as a list: one result or ggplot, or a list of them
listed_tracks <- function(tracks) {
  if (inherits(tracks, "jbrowse_result") || ggplot2::is_ggplot(tracks)) {
    list(tracks)
  } else if (is.null(tracks) || is.list(tracks) && !is.data.frame(tracks)) {
    as.list(tracks)
  } else {
    stop("a track is a reader's result or a ggplot, not a ", class(tracks)[1],
      ": read a GRanges or a data frame with jbrowse_features() or ",
      "jbrowse_wiggle()", call. = FALSE)
  }
}

# The tracks with each key title that several results key under one key,
# listing every entry any of them holds, in the order they first list them:
# patchwork collects equal guides into one, and two tracks holding different
# subsets of one key would otherwise show it twice
with_shared_keys <- function(tracks) {
  is_result <- vapply(tracks, inherits, NA, "jbrowse_result")
  keys <- lapply(tracks[is_result], drawn_keys)
  title_of <- function(k) attr(k, "title") %||% ""
  owner <- rep(seq_along(keys), lengths(keys))
  flat <- unlist(lapply(keys, unname), recursive = FALSE)
  titles <- vapply(flat, title_of, "")
  owners <- tapply(owner, titles, function(o) length(unique(o)))
  shared <- setdiff(names(owners)[owners > 1], "")
  merged <- lapply(stats::setNames(shared, shared), function(title) {
    entries <- do.call(rbind, lapply(flat[titles == title], function(k)
      data.frame(label = as.character(k$label),
        color = as.character(k$color))))
    entries <- entries[!duplicated(entries), , drop = FALSE]
    key <- key_frame(entries$label, entries$color, title)
    attr(key, "shared") <- TRUE
    alpha <- unlist(lapply(flat[titles == title], attr, "alpha"))
    if (length(alpha)) attr(key, "alpha") <- alpha[[1]]
    first <- flat[titles == title][[1]]
    for (a in setdiff(names(attributes(first)), names(attributes(key)))) {
      attr(key, a) <- attr(first, a)
    }
    key
  })
  tracks[is_result] <- Map(function(track, own) {
    for (name in names(own)) {
      title <- title_of(own[[name]])
      track$keys[[name]] <- merged[[title]] %||% own[[name]]
    }
    track
  }, tracks[is_result], keys)
  tracks
}

# A track's bands on the axis of `axis`, a result: a ggplot of one's own as
# one band, a result as its display's at the stack's `px`
band_of <- function(track, axis, px = NULL) {
  if (ggplot2::is_ggplot(track)) own_band(track, axis)
  else track_bands(track, px)
}

#' The figure height that draws a stack at its display's sizes
#'
#' The inches a [jbrowse_stack()] figure needs to give each band the pixels
#' the JBrowse display gives it, at the browser's 96 pixels an inch, the
#' scale [jbrowse_width()] gives the panels across, with room for the x axis
#' and for the keys beside the stack, measured as ggplot2 lays them out: a compact pileup makes a
#' shorter figure than a normal one. Pass it as `ggsave()`'s `height`.
#' @param fig a [jbrowse_stack()] figure, restyled or not
#' @return inches, from 2 to 49
#' @export
#' @examples
#' bam <- system.file("extdata", "gapdh_direct_rna.bam",
#'   package = "ggjbrowse")
#' reads <- jbrowse_alignments(bam, "chr12:6,534,201-6,538,700",
#'   display = list(pileup = list(mark = list(height = 3))))
#' jbrowse_height(jbrowse_stack(reads))
jbrowse_height <- function(fig) {
  heights <- fig$patches$layout$heights
  if (is.null(heights)) {
    stop("jbrowse_height() measures a jbrowse_stack() figure", call. = FALSE)
  }
  bands <- sum(heights) / PX_PER_INCH + 0.08 * length(heights) + 0.7
  grob <- patchwork::patchworkGrob(fig)
  keys <- vapply(grob$grobs[startsWith(grob$layout$name, "guide-box")],
    function(g) grid::convertHeight(grid::grobHeight(g), "in",
      valueOnly = TRUE), 0)
  min(49, max(2, bands, max(0, keys) + 0.3))
}

#' The figure width that draws a stack at its display's sizes
#'
#' The inches a [jbrowse_stack()] figure needs to give its panels the pixels
#' the tracks were read at, at the 96 pixels an inch [jbrowse_height()]
#' gives each band, with room for the y axis and the keys beside the stack.
#' A track read at a `width` of 2,500 pixels then draws its labels as large
#' as one read at 800, where a fixed figure width would shrink them to fit.
#' Pass it as `ggsave()`'s `width`.
#' @inheritParams jbrowse_height
#' @return inches, at most 49
#' @export
#' @examples
#' gff <- system.file("extdata", "gapdh_gencode.gff3.gz", package = "ggjbrowse")
#' genes <- jbrowse_features(gff, "chr12:6,534,201-6,538,700", width = 2500)
#' jbrowse_width(jbrowse_stack(genes))
jbrowse_width <- function(fig) {
  if (is.null(fig$patches$layout$heights)) {
    stop("jbrowse_width() measures a jbrowse_stack() figure", call. = FALSE)
  }
  px <- max(vapply(c(fig$patches$plots, list(fig)), function(p)
    result_px(attr(p$data, "jbrowse")), 0))
  if (px == 0) px <- 10 * PX_PER_INCH
  grob <- patchwork::patchworkGrob(fig)
  margins <- grid::convertWidth(sum(grob$widths), "in", valueOnly = TRUE)
  min(49, px / PX_PER_INCH + margins)
}

# The pixels a result draws across, 0 for none
result_px <- function(x) x$width %||% 0

# The widest pixels any of `results` was read across
stack_px <- function(results) max(0, vapply(results, result_px, 0))

# `x` to draw `width` px across, warning where that is narrower than a
# feature or quantitative track was laid out for
drawn_at <- function(x, width) {
  if (is.null(width) || identical(width, x$width)) return(x)
  laid_out <- inherits(x, c("jbrowse_features", "jbrowse_wiggle"))
  if (laid_out && width < x$width) {
    warning(sprintf(paste("drawing a %s track %s px wide, narrower than the",
      "%s px it was laid out for: its labels and bins may crowd; read it",
      "with `width = %s`"), sub("jbrowse_", "", class(x)[1]), width, x$width,
      width), call. = FALSE)
  }
  x$width <- width
  x
}

# The readers whose regions lie on several axes, each drawing its own
COMPARATIVE <- c("jbrowse_synteny", "jbrowse_dotplot", "jbrowse_multiway")

# The display pixels a figure gives an inch: the CSS inch the browser draws
# at, so a label sits beside the theme's text as it sits beside the view's
PX_PER_INCH <- 96

# The pixels a reader lays its regions out across, unless given: jb2export's
# default
DEFAULT_WIDTH <- 1500


# Regions as JBrowse's location box writes them
loci_of_layout <- function(layout) {
  bp <- function(x) formatC(x, format = "f", digits = 0, big.mark = ",")
  sprintf("%s:%s-%s", layout$chrom, bp(layout$start + 1), bp(layout$end))
}

# The loci `layout` lays out, joined for a message or a print header
loci_text <- function(layout) paste(loci_of_layout(layout), collapse = ", ")

# Whether a track reads `layout`'s regions, a contig spelt with or without
# its `chr`, and a PanSN row's contig as its name past the last `#`
same_loci <- function(read, layout) {
  contig <- function(chrom) bare_contig(sub("^.*#", "", chrom))
  identical(paste(contig(read$chrom), read$start, read$end),
    paste(contig(layout$chrom), layout$start, layout$end))
}

# Each region's round breaks placed by `px(r, region, at)`, labelled in the
# region's own coordinates
region_ticks <- function(r, px) {
  at <- region_breaks(r)
  list(breaks = unlist(lapply(seq_len(nrow(r)), function(i)
      px(r, rep(i, length(at[[i]])), at[[i]] - 1))),
    labels = format(unlist(at), big.mark = ",", trim = TRUE,
      scientific = FALSE))
}

# Each region's round 1-based positions, about as many as its share of the
# axis earns, none on an edge facing another region. The view ticks base N at
# its left edge, 0-based N - 1.
region_breaks <- function(r) {
  w <- r$end - r$start
  lapply(seq_len(nrow(r)), function(i) {
    b <- pretty(c(r$start[i] + 1, r$end[i]),
      n = max(2, round(6 * w[i] / sum(w))))
    lo <- if (i == 1) r$start[i] else r$start[i] + 1
    hi <- if (i == nrow(r)) r$end[i] else r$end[i] - 1
    b[b - 1 >= lo & b - 1 <= hi]
  })
}

# Stops where the results read different spans: tracks on one axis must read
# the same regions. A contig may be spelt differently by each file, as an
# exported view spells each track's (`1` beside `chr1`), so a `chr` prefix
# passes, another spelling warns, and contigs that do not pair one to one
# across the tracks stop.
same_regions <- function(results) {
  span <- function(x) {
    r <- x$regions
    paste(r$start, r$end, collapse = ";")
  }
  spans <- vapply(results, span, "")
  differ <- which(spans != spans[1])
  if (length(differ)) {
    stop("jbrowse_stack draws its tracks over the same regions, but track ",
      differ[1], " reads ", loci_text(results[[differ[1]]]$regions),
      " and track 1 ", loci_text(results[[1]]$regions), call. = FALSE)
  }
  first <- results[[1]]$regions$chrom
  for (i in seq_along(results)[-1]) {
    chrom <- results[[i]]$regions$chrom
    pairs <- unique(data.frame(a = first, b = chrom))
    if (anyDuplicated(pairs$a) || anyDuplicated(pairs$b)) {
      stop("jbrowse_stack draws its tracks over the same contigs, but track ",
        i, " reads ", loci_text(results[[i]]$regions),
        " and track 1 ", loci_text(results[[1]]$regions),
        call. = FALSE)
    }
    renamed <- pairs[bare_contig(pairs$a) != bare_contig(pairs$b), , drop = FALSE]
    if (nrow(renamed)) {
      warning("track ", i, " reads ", renamed$b[1], " where track 1 reads ",
        renamed$a[1], "; jbrowse_stack draws them as one contig, as it ",
        "would two spellings of one", call. = FALSE)
    }
  }
}

# A ggplot of the caller's own as a band on the stack's x range and region
# labels, a result's table in it moved onto the axis, and its own y limits and
# x scale kept
own_band <- function(p, axis) {
  ylim <- if (inherits(p$coordinates, "CoordCartesian")) {
    p$coordinates$limits$y
  }
  p <- suppressMessages(p + ggplot2::coord_cartesian(xlim = xlim_of(axis),
    ylim = ylim, expand = FALSE))
  list(plots = list(onto_axis(p, axis)), heights = 100)
}

# A plot over a result's regions with every table in it on the axis that lays
# them end to end, the plot's own and each layer's, and that axis's scale
# where the plot sets none
onto_axis <- function(p, axis) {
  if (is.null(axis$regions) || inherits(axis, COMPARATIVE)) return(p)
  if (is.data.frame(p$data)) p$data <- frame_on_axis(p$data, axis$regions)
  p$layers <- lapply(p$layers, function(layer) {
    if (!is.data.frame(layer$data)) return(layer)
    moved <- ggplot2::ggproto(NULL, layer)
    moved$data <- frame_on_axis(layer$data, axis$regions)
    moved
  })
  if (is.null(p$scales$get_scales("x"))) {
    p <- p + genomic_x(axis)
  }
  p
}

#' @exportS3Method ggplot2::ggplot
ggplot.jbrowse_result <- function(data = NULL, mapping = ggplot2::aes(), ...,
                                  environment = parent.frame()) {
  p <- NextMethod()
  class(p) <- c("ggjbrowse_plot", class(p))
  p
}

#' @exportS3Method ggplot2::ggplot_build
ggplot_build.ggjbrowse_plot <- function(plot, ...) {
  plot <- onto_axis(plot, attr(plot$data, "jbrowse"))
  NextMethod()
}

#' The x axis of a result's regions as a ggplot scale
#'
#' The scale a result's regions draw on: genomic positions written with
#' commas, or, for several regions laid end to end, each tick labelled with
#' its position in its own region and a bar at each seam. Its limits are the
#' regions' span, as the view's are, and a mark running past an edge is kept
#' and clipped by the panel. `ggplot(<result>)` adds it where the plot sets no
#' x scale of its own, and moves the result's tables in other layers onto it.
#' @param object a ggjbrowse reader's result
#' @param ... passed to [ggplot2::scale_x_continuous()], such as `name`, in
#'   place of the regions' own `breaks`, `labels` and `limits`
#' @return a list of a ggplot scale and the seams' layer
#' @export
#' @examples
#' gff <- system.file("extdata", "gapdh_gencode.gff3.gz", package = "ggjbrowse")
#' g <- jbrowse_features(gff, c("chr12:6,534,201-6,535,700",
#'   "chr12:6,537,201-6,538,700"))
#' library(ggplot2)
#' ggplot(g) + geom_jbrowse_glyphs() + scale_x_jbrowse(g)
scale_x_jbrowse <- function(object, ...) genomic_x(object, ...)

# A track's bands and their heights in display pixels: a feature track as
# tall as its laid-out pixels, an alignments track's bands as its display
# sizes them at `px`
track_bands <- function(x, px = NULL) {
  x <- drawn_at(x, px)
  if (inherits(x, "jbrowse_alignments")) {
    return(alignment_bands(x, alignment_options(x)))
  }
  height <- if (inherits(x, "jbrowse_features")) max(30, x$height)
    else if (inherits(x, "jbrowse_variants")) x$row_height * nrow(x$rows)
    else x$height
  list(plots = list(ggplot2::autoplot(x)), heights = height)
}

# Bands sit close, as the display stacks its tracks and a track its bands.
# The plot at index `axis_at` keeps its x axis: the last by default, none for 0.
stack_bands <- function(bands, axis_at = NULL) {
  plots <- do.call(c, lapply(bands, `[[`, "plots"))
  heights <- unlist(lapply(bands, `[[`, "heights"))
  bare <- seq_along(plots) != (axis_at %||% length(plots))
  plots <- lapply(plots, function(p)
    p + ggplot2::theme(plot.margin = ggplot2::margin(1, 26, 1, 5.5)))
  plots[bare] <- lapply(plots[bare], function(p) p + no_x)
  fig <- patchwork::wrap_plots(plots, ncol = 1, heights = heights,
    guides = "collect")
  class(fig) <- c("ggjbrowse_stack", class(fig))
  fig
}

# Drawn as patchwork draws it, with every band's connector curves over every
# band's panel, as the display paints them after every section's reads
#' @export
print.ggjbrowse_stack <- function(x, newpage = is.null(vp), vp = NULL, ...) {
  if (newpage) grid::grid.newpage()
  ggplot2::set_last_plot(x)
  if (!is.null(vp)) {
    if (is.character(vp)) grid::seekViewport(vp) else grid::pushViewport(vp)
  }
  grid::grid.draw(curves_over_panels(patchwork::patchworkGrob(x)))
  if (!is.null(vp)) grid::upViewport()
  invisible(x)
}

curves_over_panels <- function(table) {
  panels <- which(startsWith(table$layout$name, "panel"))
  curves <- lapply(table$grobs[panels], spills_only)
  lifted <- !vapply(curves, is.null, TRUE)
  table$grobs[panels[lifted]] <- lapply(table$grobs[panels[lifted]],
    without_spills)
  cells <- table$layout[panels[lifted], ]
  if (any(lifted)) {
    table <- gtable::gtable_add_grob(table, curves[lifted],
      t = cells$t, l = cells$l, b = cells$b, r = cells$r,
      z = max(table$layout$z[panels]), clip = "off",
      name = paste0("curves-", cells$name))
  }
  table
}

spills_only <- function(g) {
  if (inherits(g, "ggjbrowse_spill")) {
    g
  } else if (inherits(g, "gtable")) {
    kept <- lapply(g$grobs, spills_only)
    has <- !vapply(kept, is.null, TRUE)
    g$grobs <- kept[has]
    g$layout <- g$layout[has, , drop = FALSE]
    if (any(has)) g
  } else if (inherits(g, "gTree")) {
    kept <- Filter(Negate(is.null), lapply(g$children, spills_only))
    if (length(kept)) {
      grid::gTree(children = do.call(grid::gList, kept), vp = g$vp)
    }
  }
}

without_spills <- function(g) {
  if (inherits(g, "ggjbrowse_spill")) {
    grid::nullGrob()
  } else if (inherits(g, "gtable")) {
    g$grobs <- lapply(g$grobs, without_spills)
    g
  } else if (inherits(g, "gTree")) {
    grid::setChildren(g, do.call(grid::gList,
      lapply(g$children, without_spills)))
  } else {
    g
  }
}

# The x axis's title: the contig, the two regions of an axis that lays two end
# to end, or the contigs and the count of more
axis_label <- function(x) {
  r <- x$regions
  if (nrow(r) == 1) return(sprintf("%s (bp)", r$chrom))
  if (nrow(r) <= 2) {
    return(sprintf("%s (bp, end to end)", loci_text(x$regions)))
  }
  sprintf("%s, %d regions (bp, end to end)",
    paste(unique(r$chrom), collapse = ", "), nrow(r))
}

# The x scale: positions written with commas, and on an axis laying several
# regions end to end round genomic positions in each region, about as many as
# its share of the axis earns, each labelled with its position in its own
# region, and none on an edge two regions face across their gap, or within a
# label's width of the last one kept, where two labels would collide. A bar
# in the view's separator grey marks each seam across the band, over what the
# band draws, as the view masks its tracks.
genomic_x <- function(x, ...) {
  r <- x$regions
  if (nrow(r) == 1) {
    return(scale_with(ggplot2::scale_x_continuous,
      list(breaks = function(limits) scales::breaks_extended()(limits + 1) - 1,
        labels = if ("breaks" %in% ...names()) scales::label_comma()
          else function(at) scales::label_comma()(at + 1),
        limits = xlim_of(x), oob = scales::oob_keep), ...))
  }
  ticks <- region_ticks(r, on_offsets)
  breaks <- ticks$breaks
  room <- 0.09 * (max(r$cum_end) - min(r$cum_start))
  kept <- Reduce(function(k, i)
    if (!length(k) || breaks[i] - breaks[k[length(k)]] >= room) c(k, i)
    else k, seq_along(breaks), integer(0))
  list(scale_with(ggplot2::scale_x_continuous, list(breaks = breaks[kept],
      labels = ticks$labels[kept], limits = xlim_of(x), oob = scales::oob_keep),
      ...),
    ggplot2::geom_vline(xintercept = layout_seams(r), colour = REGION_SEPARATOR,
      linewidth = 0.9))
}

# The view's seam between two regions, its palette's regionSeparator
REGION_SEPARATOR <- "#757575"

# The engine's palette's color for each base, which the sequence band tints
# the reference's bases by
base_colors <- function() {
  if (is.null(session$base_colors)) {
    session$base_colors <- unlist(jsonlite::fromJSON(in_engine(function(ctx)
      ctx$eval("jbrowse.alignmentColors()")))$bases)
  }
  session$base_colors
}

# Each read as its aligned blocks: the read split at its splice skips
read_blocks <- function(x) {
  reads <- x$reads
  skips <- x$gaps[x$gaps$type == "skip", , drop = FALSE]
  on <- match(paste(skips$read, skips$region), paste(reads$read, reads$region))
  skips <- skips[!is.na(on), , drop = FALSE]
  on <- on[!is.na(on)]
  if (!length(on)) return(reads)
  skips <- skips[order(on, skips$start), , drop = FALSE]
  n <- tabulate(on, nrow(reads))
  spliced <- which(n > 0)
  rows <- rep(spliced, n[spliced] + 1)
  first <- cumsum(c(1, utils::head(n[spliced] + 1, -1)))
  last <- first + n[spliced]
  starts <- reads$start[rows]
  starts[-first] <- skips$end
  ends <- reads$end[rows]
  ends[-last] <- skips$start
  blocks <- reads[rows, , drop = FALSE]
  blocks$start <- starts
  blocks$end <- ends
  rbind(reads[n == 0, , drop = FALSE], blocks[ends > starts, , drop = FALSE])
}

# Each span's dome as `points` points from foot to foot, a half ellipse as
# high as its `height`, `id` its row
domes <- function(start, end, height, points = 48) {
  t <- rep(seq(0, pi, length.out = points), length(start))
  id <- rep(seq_along(start), each = points)
  data.frame(id = id, x = start[id] + (end - start)[id] * (1 - cos(t)) / 2,
    y = height[id] * sin(t))
}

# The pileup's y axis is packed rows, which mean nothing to a reader
no_y <- ggplot2::theme(axis.text.y = ggplot2::element_blank(),
  axis.ticks.y = ggplot2::element_blank(),
  panel.grid.major.y = ggplot2::element_blank(),
  panel.grid.minor.y = ggplot2::element_blank())

no_x <- ggplot2::theme(axis.text.x = ggplot2::element_blank(),
  axis.title.x = ggplot2::element_blank())

# A band's sections stacked as the display stacks them, one panel each; rows
# keep one height across sections where `rows` says the y axis counts rows
by_section <- function(x, rows = FALSE) {
  if (identical(x$sections$label, "")) return(NULL)
  ggplot2::facet_grid(rows = ggplot2::vars(section), scales = "free_y",
    space = if (rows) "free_y" else "fixed")
}

# Section labels read across, as the display writes them
across <- ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0,
  hjust = 0))

# Each row named left of the panel at its `y`, in text as tall as the row
# the panel gives it at draw time, up to ROW_LABEL_PT, and none under
# MIN_ROW_LABEL_PT. The axis writes the same labels at full size, unseen, so
# the margin fits them; the caller's y scale gives it those labels.
row_names <- function(labels, y, gap_pt = 2.2) {
  list(ggplot2::layer(geom = GeomRowLabels, stat = "identity",
      position = "identity", data = data.frame(y = y, label = labels),
      mapping = ggplot2::aes(x = -Inf, y = y, label = label),
      inherit.aes = FALSE, show.legend = FALSE,
      params = list(rows = length(y), gap_pt = gap_pt, colour = "grey30")),
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = ROW_LABEL_PT,
      colour = NA)),
    axis_gap(gap_pt))
}

# Room of `pt` between a panel and its y axis labels, held by unseen ticks:
# ggplot2 widens the axis by its ticks' length, not by its text's margin
axis_gap <- function(pt) {
  ggplot2::theme(axis.ticks.y = ggplot2::element_line(colour = NA),
    axis.ticks.length.y = grid::unit(pt, "pt"))
}

ROW_LABEL_PT <- 8
MIN_ROW_LABEL_PT <- 3

GeomRowLabels <- ggplot2::ggproto("GeomRowLabels", ggplot2::GeomText,
  extra_params = c("na.rm", "rows", "gap_pt"),
  draw_panel = function(self, data, panel_params, coord, rows, gap_pt) {
    text <- ggplot2::ggproto_parent(ggplot2::GeomText, self)$draw_panel(data,
      panel_params, coord)
    grid::gTree(children = grid::gList(text), rows = rows, gap_pt = gap_pt,
      cl = "ggjbrowse_row_labels")
  })

#' @exportS3Method grid::makeContent
makeContent.ggjbrowse_row_labels <- function(x) {
  row_pt <- grid::convertHeight(grid::unit(1, "npc"), "pt",
    valueOnly = TRUE) / x$rows
  size <- min(ROW_LABEL_PT, 0.85 * row_pt)
  if (size < MIN_ROW_LABEL_PT) return(grid::setChildren(x, grid::gList()))
  text <- x$children[[1]]
  text$gp$fontsize <- size
  text$x <- grid::unit(0, "npc") - grid::unit(x$gap_pt, "pt")
  text$hjust <- 1
  grid::setChildren(x, grid::gList(text))
}

# Each band is the geoms of its tables, the display's keys as scales, its y
# axis, and its sections as facets
band <- function(p, x, rows = FALSE, ylim = NULL, expand = FALSE) {
  p +
    ggplot2::coord_cartesian(xlim = xlim_of(x), ylim = ylim, expand = expand) +
    by_section(x, rows) +
    genomic_x(x) +
    ggplot2::labs(x = axis_label(x), y = NULL) +
    ggplot2::theme_minimal() +
    across
}

# The depth axis the display draws: its autoscaled domain and ticks, shared
# by every section, inset at both ends by the room the display keeps for its
# labels, the triangles sitting in the top one
coverage_plot <- function(x, o) {
  scale <- x$y_scale
  interbase <- x$display$coverage$interbase$show
  p <- ggplot2::ggplot(x) +
    geom_jbrowse_coverage() +
    geom_jbrowse_alleles(width = o$width) +
    geom_jbrowse_modification_coverage(width = o$width) +
    guides_jbrowse(x, c("bases", if (interbase) "interbase"), ramps = FALSE)
  if (interbase) p <- p + geom_jbrowse_interbase() + geom_jbrowse_indicators()
  inset <- x$glyph$coverageInset
  band(p, x, ylim = scale$domain,
    expand = c(top = TRUE, right = FALSE, bottom = TRUE, left = FALSE)) +
    ggplot2::scale_y_continuous(breaks = scale$ticks,
      transform = score_transform(scale),
      expand = ggplot2::expansion(mult = inset / (coverage_px(x) - 2 * inset))) +
    ggplot2::labs(y = "depth")
}

coverage_px <- function(x) {
  px <- x$y_scale$height_px
  if (isTRUE(px > 0)) px else x$display$coverage$height
}

# The reference under the pileup, each base a lettered cell in its color
sequence_plot <- function(x, o) {
  if (is.null(x$sequence)) {
    stop("the sequence band draws the reference's bases: read the alignments ",
      "with `assembly =`", call. = FALSE)
  }
  xlim <- xlim_of(x)
  r <- x$regions
  bases <- do.call(rbind, lapply(seq_len(nrow(r)), function(i) {
    base <- toupper(strsplit(x$sequence[i] %|NA|% "", "")[[1]])
    data.frame(position = r$offset[i] + seq_along(base) - 1, base = base)
  }))
  bases$cell <- rep(max(1, 1 / px_of(x, o$width)), nrow(bases))
  bases$tint <- ggplot2::alpha(base_colors()[bases$base], 0.35)
  ggplot2::ggplot(bases) +
    ggplot2::geom_rect(ggplot2::aes(xmin = position, xmax = position + cell,
      ymin = 0, ymax = 1, fill = I(tint))) +
    ggplot2::geom_text(ggplot2::aes(x = position + 0.5, y = 0.5, label = base),
      size = 2.6) +
    ggplot2::coord_cartesian(xlim = xlim, ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(x = axis_label(x), y = NULL) +
    ggplot2::theme_minimal() +
    no_y
}

pileup_plot <- function(x, o) {
  px <- o$width
  x$keys$arcs <- o$connector_key
  keyed <- c("reads", "bases", if (!is.null(o$connector_key)) "arcs")
  p <- ggplot2::ggplot(x) +
    geom_jbrowse_reads() +
    geom_jbrowse_overlaps() +
    guides_jbrowse(x, keyed) +
    geom_jbrowse_qualities(width = px) +
    geom_jbrowse_skips() +
    geom_jbrowse_deletions(width = px) +
    geom_jbrowse_modifications(width = px) +
    geom_jbrowse_mismatches(width = px) +
    geom_jbrowse_insertions(width = px) +
    geom_jbrowse_clips(width = px) +
    geom_jbrowse_connectors(width = px) +
    geom_jbrowse_deletion_lengths(width = px)
  if (o$letters) p <- p + geom_jbrowse_letters(width = px)
  band(p + ggplot2::scale_y_reverse(), x, rows = TRUE,
    ylim = pileup_rows(x)) + no_y
}

# One section's rows, so a row stays one pitch tall: the engine ends each
# curve's dip above the last row. Sections facet with their own rows.
pileup_rows <- function(x) {
  if (nrow(x$sections) == 1 && nrow(x$reads)) c(0, max(x$reads$row) + 1)
}

shown_junctions <- function(x) {
  j <- summary_table(x, "junctions")
  j[j$shown, , drop = FALSE]
}

junctions_plot <- function(x, o) {
  p <- ggplot2::ggplot(x) +
    geom_jbrowse_junctions() +
    guides_jbrowse(x, "junctions", ramps = FALSE)
  if (x$display[["junctions"]]$labels$show) {
    p <- p + geom_jbrowse_junction_counts()
  }
  band(p, x, ylim = c(0, 1.08)) + no_y
}

# The read-connection band on the engine's arc scale: arcs, or the read cloud
# on a log insert-size axis inset from the band's edges, hanging from the
# band's top under placement "below" and rising from its bottom under "overlay" or "above"
arcs_plot <- function(x, o) {
  s <- x$arc_scale
  cloud <- is_cloud(x)
  transform <- c(if (cloud) "log10", if (s$reverse) "reverse")
  ylim <- if (cloud) {
    pad <- diff(log10(s$domain)) * s$insetPx /
      (arc_band_px(x) - 2 * s$insetPx)
    10^(log10(s$domain) + c(-pad, pad))
  } else c(0, arc_band_px(x) / px_of(x, o$width))
  p <- band(ggplot2::ggplot(x) +
    geom_jbrowse_arc_ticks(width = o$width) +
    geom_jbrowse_arcs(width = o$width) +
    guides_jbrowse(x, "arcs", ramps = FALSE) +
    ggplot2::scale_y_continuous(transform = if (length(transform)) {
      scales::transform_compose(transform)
    } else "identity"),
    x, ylim = ylim)
  if (cloud) p + ggplot2::labs(y = "insert size (bp)") else p + no_y
}

BAND_PLOTS <- list(junctions = junctions_plot, coverage = coverage_plot,
  arcs = arcs_plot, sequence = sequence_plot, pileup = pileup_plot)

#' Draw alignments as JBrowse's alignments track, or one band of it
#'
#' Each band draws what the result says: the junctions whose `shown` is
#' true, the allele segments whose `shown` is true, and each mark faded by
#' its `fade` under the display's `pileup$fadeLowFrequency`. Edit those
#' columns to draw otherwise, as in
#' `a$junctions$shown <- a$junctions$count >= 5`. [jbrowse_stack()] stacks
#' other tracks over the track.
#'
#' @param object a [jbrowse_alignments()] result
#' @param what `"track"`: the display's stack, splice-junction arcs where
#'   the reads splice, the coverage band, the read-connection band under
#'   `display$readConnections` and the pileup, one above the other on a
#'   shared axis, each band split into the `facet`'s sections, and each
#'   drawn where the display's `coverage`, `pileup` and `junctions` bands
#'   `show`; `"pileup"`: each read on its row, split at
#'   its splice gaps, filled as the display's `color` object paints it and
#'   keyed as the display keys it, with its mismatches, deletions,
#'   insertions, clips and base modifications, and its connectors' colors
#'   keyed under "Connector colors" where the read-connection band is not
#'   there to key them; `"coverage"`: the depth, each
#'   mismatch position's alleles stacked in its bases' colors;
#'   `"junctions"`: the arcs alone; `"arcs"`: the read-connection band
#'   alone, mate-pair and split-read arcs or the read cloud on a log
#'   insert-size axis; `"sequence"`: the reference's bases alone
#' @param letters write each mismatch's base and each insertion's length on
#'   the pileup; `NULL` does so where the display does, at 6.5 px a base or
#'   more on reads tall enough for text
#' @param width the pixels the figure spans across its region, which the
#'   sub-pixel fade and the read-connection band's reach read; `NULL` takes
#'   the `width` the track was read at
#' @param ... must be empty, so a misspelt argument errors
#' @return a ggplot, to extend with layers, scales and themes or to stack with
#'   patchwork; a `"track"` is a patchwork of its bands
#' @exportS3Method ggplot2::autoplot
#' @examples
#' e <- function(f) system.file("extdata", f, package = "ggjbrowse")
#' a <- jbrowse_alignments(e("gapdh_direct_rna.bam"),
#'   "chr12:6,534,201-6,538,700",
#'   display = list(encoding = list(color = list(field = "strand"))))
#' autoplot(a)
#' autoplot(a, "coverage") + ggplot2::theme_classic()
autoplot.jbrowse_alignments <- function(object,
                                        what = c("track", "pileup", "coverage",
                                          "junctions", "arcs", "sequence"),
                                        letters = NULL, width = NULL, ...) {
  rlang::check_dots_empty()
  what <- match.arg(what)
  object <- on_axis(drawn_at(object, width))
  o <- alignment_options(object, letters)
  if (what != "track") return(BAND_PLOTS[[what]](object, o))
  stack_bands(list(alignment_bands(object, o)))
}

alignment_options <- function(object, letters = NULL) {
  s <- object$display
  tall <- object$read_pitch$featureHeight >= object$glyph$label$minHeight
  list(
    letters = letters %||% (tall &&
      px_of(object, NULL) >= object$glyph$label$minPxPerBp),
    coverage = s$coverage$show,
    pileup = s$pileup$show,
    junctions = s[["junctions"]]$show,
    connector_key = connector_key(object))
}

# The connection key's rows in the colors the pileup's connectors draw, kept
# whole across sections so every pileup panel keys the same rows
connector_key <- function(object) {
  if (nrow(object$connectors)) {
    key_shown(object$keys$arcs, tolower(object$connectors$color))
  }
}

# Each band an alignments track draws, top to bottom, by its height in the
# display's pixels: the coverage, junctions and read-connection bands at the
# heights the engine draws them, the junctions band at its configured height
# where the display draws its arcs over the coverage, the pileup its rows at the
# read pitch
alignment_px <- function(object, o) {
  s <- object$display
  pitch <- object$read_pitch$featureHeight + object$read_pitch$featureSpacing
  rows <- sum(vapply(split(object$reads$row, object$reads$section),
    function(r) if (length(r)) max(r) + 1 else 0, 0))
  shown <- c(
    junctions = o$junctions && nrow(shown_junctions(object)) > 0,
    coverage = o$coverage,
    arcs = nrow(object$arcs) + nrow(object$arc_ticks) > 0,
    pileup = o$pileup)
  strip <- object$band_stack[["junctions"]]
  c(junctions = if (isTRUE(strip > 0)) strip else s[["junctions"]]$height,
    coverage = coverage_px(object),
    arcs = arc_band_px(object),
    pileup = max(30, rows * pitch))[shown]
}

# A section's bands one after another, as the display stacks each section's
# coverage over its own reads, the section named once, on its first band
alignment_bands <- function(object, o = alignment_options(object)) {
  object <- on_axis(object)
  if (nrow(object$arcs) + nrow(object$arc_ticks) > 0) o$connector_key <- NULL
  labels <- object$sections$label
  sections <- if (length(labels) > 1) {
    lapply(labels, function(l) section_of(object, l))
  } else {
    list(object)
  }
  bands <- lapply(sections, function(x) {
    px <- alignment_px(x, o)
    plots <- lapply(names(px), function(b) BAND_PLOTS[[b]](x, o))
    plots[-1] <- lapply(plots[-1], function(p)
      p + ggplot2::theme(strip.text.y = ggplot2::element_blank()))
    list(plots = plots, heights = unname(px))
  })
  list(plots = do.call(c, lapply(bands, `[[`, "plots")),
    heights = unlist(lapply(bands, `[[`, "heights")))
}

# The result with one section's rows: its reads, their marks and its coverage
section_of <- function(object, label) {
  cls <- class(object)
  object <- unclass(object)
  for (name in setdiff(names(object), "sections")) {
    d <- object[[name]]
    if (!is.data.frame(d) || is.null(d$section)) next
    object[[name]] <- d[d$section == label, , drop = FALSE]
  }
  object$sections <- object$sections[object$sections$label == label, ,
    drop = FALSE]
  structure(object, class = cls)
}

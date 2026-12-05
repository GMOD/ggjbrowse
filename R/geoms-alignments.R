# The alignments track's marks, one geom per table. Each draws what the
# display draws by default and takes any column of its table in `mapping`.

# The pixels a base spans, which the display's sub-pixel fade reads, in a
# figure `width` pixels across its regions, else the width they were read at
px_of <- function(x, width) {
  (width %||% x$width) / diff(xlim_of(x))
}

# The share of a pileup row left empty above and below a read, from the
# engine's read pitch: a read `featureHeight` pixels tall over a row
# `featureSpacing` pixels taller
read_inset <- function(x) {
  p <- x$read_pitch
  (1 - p$featureHeight / (p$featureHeight + p$featureSpacing)) / 2
}


# Each mark of one `kind` (insertions, deletions, mismatches or clips) as the
# pileup draws it at the figure's px per bp: the engine's alignmentMarkAlpha
# of the `marks` columns, its `alpha` and, for an insertion, `widthPx`
mark_alpha <- function(x, width, kind, marks) {
  if (!nrow(marks)) {
    return(list(alpha = numeric(), widthPx = numeric(), labelAlpha = numeric(),
      letterAlpha = numeric()))
  }
  pileup <- x$display$pileup
  args <- list(pxPerBp = px_of(x, width),
    featureHeight = x$read_pitch$featureHeight,
    fadeLowFrequency = pileup$fadeLowFrequency,
    mismatchOpacity = pileup$mismatches$encoding$opacity)
  args[[kind]] <- lapply(marks, I)
  lapply(call_engine("alignmentMarkAlpha", args)[[kind]], as.numeric)
}

with_inset <- function(d, model) {
  d$inset <- rep(read_inset(model), nrow(d))
  d
}

#' The alignments track's marks as ggplot layers
#'
#' One geom per table of a [jbrowse_alignments()] result. Each draws the
#' marks as the display does, in the display's colors, the table's `color`
#' column painted as it is (`I(color)`), so it trains no scale. Map any
#' column of the table and ggplot's own scales take it: `aes(fill = mapq)`
#' fills the reads by mapping quality, beside the other geoms' display
#' colors. A read's marks take any column of `reads` too, so
#' `geom_jbrowse_mismatches(aes(alpha = mapq))` fades each mismatch by its
#' read's mapping quality. [guides_jbrowse()] adds the display's keys. With
#' `data = NULL` a
#' layer reads the result its plot was made from,
#' `ggplot(<jbrowse_alignments>)`.
#'
#' Each geom draws what its table says: `geom_jbrowse_junctions()` the
#' junctions whose `shown` is true, `geom_jbrowse_alleles()` the allele
#' segments whose `shown` is true, and the mismatches, deletions,
#' insertions and clips each faded by its `fade` while the display's
#' `pileup$fadeLowFrequency` is on. An indel also fades as it shrinks below a
#' pixel, an insertion of 10 bp or more draws as the display's wider bar,
#' never faded by its `fade`, and a mismatch fades by its `quality` while
#' `pileup$mismatches$encoding$opacity` maps `"baseQuality"`. The engine's
#' `alignmentMarkAlpha` decides each width and opacity at the figure's pixels
#' per base. Edit the
#' table to draw otherwise:
#' `a$junctions$shown <- a$junctions$shown & a$junctions$count >= 5`, or
#' `a$mismatches$fade <- 1` for no fade.
#'
#' * `geom_jbrowse_reads()`: each read on its pileup row, split at its splice
#'   gaps
#' * `geom_jbrowse_qualities()`: under `pileup$bases` `"baseQuality"`, each
#'   aligned base in its quality's color; `aes(fill = score)` maps the Phred
#'   score through a scale of your own
#' * `geom_jbrowse_skips()`, `geom_jbrowse_deletions()`: the splice gaps'
#'   lines and the deletions' boxes, and `geom_jbrowse_deletion_lengths()`
#'   writes a deletion's length in it where the box is wide enough
#' * `geom_jbrowse_overlaps()`: under `unit = "chain"`, the fill over the span
#'   where two reads of one row of a chain both align, as a tandem
#'   duplication's split segments do; a read that folds back over itself puts
#'   its arms on two rows instead
#' * `geom_jbrowse_connectors()`: the line from each read to its mate or split
#'   segment in the connection's arc color: straight, a curve dipping under
#'   its rows or bowing over them, a loop with its arrowhead, or an elbow
#'   between the two rows of a folded read, each curve
#'   placed by the engine's
#'   `alignmentConnectorCurves` at the figure's pixels per base, so a dip
#'   flattens as the figure zooms out. A dip below its section's last row
#'   runs down over the sections under it, as the display draws it, and
#'   leaves the panel's y axis on the rows
#' * `geom_jbrowse_mismatches()`, `geom_jbrowse_insertions()`,
#'   `geom_jbrowse_clips()`, `geom_jbrowse_modifications()`: the marks on the
#'   reads; `geom_jbrowse_letters()` writes the mismatched bases, faded as
#'   their boxes are and none under 5% opacity, and the insertion lengths
#' * `geom_jbrowse_coverage()`, `geom_jbrowse_alleles()`,
#'   `geom_jbrowse_modification_coverage()`: the coverage band's depth and its
#'   stacks
#' * `geom_jbrowse_interbase()`, `geom_jbrowse_indicators()`: the band's
#'   histogram of insertions and clips, hanging from its top as the display
#'   hangs it (a stack as deep as the depth axis's top reaches halfway down),
#'   and the triangles over the positions where they pile up
#' * `geom_jbrowse_junctions()`, `geom_jbrowse_junction_counts()`: the
#'   junction arcs, a split junction's ending in its two breakend feet, and
#'   their read counts
#' * `geom_jbrowse_arcs()`, `geom_jbrowse_arc_ticks()`: the read-connection
#'   band's arcs (or read-cloud bars, with a square at each foot) and its
#'   interchromosomal ticks, each a stem the band's height with a breakend
#'   foot along its baseline
#'
#' The y aesthetics are the display's: pileup rows down from 0
#' (`scale_y_reverse()` draws them as the display stacks them), read depth,
#' and an arc's genomic radius or a read-cloud bar's insert size.
#' @param mapping aesthetics that override the defaults
#' @param data a [jbrowse_alignments()] result, `NULL` for the plot's,
#'   or a data frame in place of the table the geom draws from the plot's
#'   result, such as a filtered copy of it. `reads` takes no data frame:
#'   assign the filtered reads into the result, which drops their marks too
#' @param width the pixels the figure spans across its region, which decide
#'   the fade, whether a one-base mark reaches a pixel, how high the
#'   read-connection band reaches, how many bases a breakend foot runs and
#'   how high a junction between two contigs rises;
#'   `NULL` takes the result's `width`
#' @param ... passed to [ggplot2::layer()] params
#' @return a ggplot layer
#' @name geom_jbrowse_reads
#' @examples
#' bam <- system.file("extdata", "gapdh_direct_rna.bam",
#'   package = "ggjbrowse")
#' a <- jbrowse_alignments(bam, "chr12:6,534,201-6,538,700")
#' library(ggplot2)
#' ggplot(a) +
#'   geom_jbrowse_reads(aes(fill = mapq)) +
#'   geom_jbrowse_mismatches() +
#'   scale_fill_viridis_c() +
#'   scale_y_reverse()
NULL

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_reads <- function(mapping = NULL, data = NULL, ...) {
  data <- replacing(data, "reads", "geom_jbrowse_reads")
  jbrowse_layer(ggplot2::GeomRect, data, read_blocks, mapping,
    ggplot2::aes(xmin = start, xmax = end, ymin = row + inset,
      ymax = row + 1 - inset,
      fill = I(color)), list(...), rows = TRUE)
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_deletion_lengths <- function(mapping = NULL, data = NULL,
                                          width = NULL, ...) {
  data <- replacing(data, "gaps", "geom_jbrowse_deletion_lengths")
  jbrowse_layer(ggplot2::GeomText, data, function(x) {
    d <- x$gaps[x$gaps$type == "deletion", , drop = FALSE]
    window <- xlim_of(x)
    from <- pmax(d$start, window[1])
    to <- pmin(d$end, window[2])
    d$middle <- (from + to) / 2
    d$alpha <- mark_alpha(x, width, "deletions", data.frame(length = d$length,
      fade = d$fade, visibleLength = to - from))$labelAlpha
    d[d$alpha > 0, , drop = FALSE]
  }, mapping, ggplot2::aes(x = middle, y = row + 0.5,
    label = length, alpha = I(alpha)),
    list(size = 1.7, colour = "white", fontface = "bold", ...))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_overlaps <- function(mapping = NULL, data = NULL, ...) {
  data <- replacing(data, "overlaps", "geom_jbrowse_overlaps")
  jbrowse_layer(ggplot2::GeomRect, data,
    function(x) summary_table(x, "overlaps"), mapping,
    ggplot2::aes(xmin = start, xmax = end, ymin = row + inset,
      ymax = row + 1 - inset, fill = I(color)), list(...),
    rows = TRUE)
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_connectors <- function(mapping = NULL, data = NULL,
                                    width = NULL, ...) {
  data <- replacing(data, "connectors", "geom_jbrowse_connectors")
  jbrowse_layer(GeomJbrowseConnectors, data,
    function(x) connector_paths(x, width), mapping,
    ggplot2::aes(x = x, y = y, group = path, colour = I(color),
      alpha = I(opacity), linewidth = I(px_to_linewidth(.data$width))),
    list(lineend = "butt", ...))
}

# Each connector as the pileup draws it at the figure's px per bp: the
# engine's alignmentConnectorCurves places each cubic, sampled here as a path
# through its row centres, and a loop's arrowhead as two more paths
connector_paths <- function(x, width) {
  d <- summary_table(x, "connectors")
  none <- data.frame(x = numeric(), y = numeric(), path = integer(),
    color = character(), opacity = numeric(), width = numeric(),
    section = factor())
  if (!nrow(d)) return(none)
  p <- x$read_pitch
  curves <- call_engine("alignmentConnectorCurves", list(
    pxPerBp = px_of(x, width), featureHeight = p$featureHeight,
    featureSpacing = p$featureSpacing,
    connectors = lapply(list(start = d$start, end = d$end, row = d$row,
      endRow = d$end_row, kind = d$kind, dip = d$dip, strand = d$strand,
      endStrand = d$end_strand, leading = d$leading, arrow = d$arrow), I)))
  at <- seq(0, 1, length.out = CONNECTOR_SEGMENTS + 1)
  cubic <- function(a, b, c, e) as.vector(t(outer(a, (1 - at)^3) +
    outer(b, 3 * (1 - at)^2 * at) + outer(c, 3 * (1 - at) * at^2) +
    outer(e, at^3)))
  n <- nrow(d)
  each <- function(v) rep(v, each = length(at))
  paths <- data.frame(
    x = cubic(d$start, curves$handle, curves$endHandle, d$end),
    y = cubic(d$row, curves$handleRow, curves$endHandleRow, d$end_row) + 0.5,
    path = each(seq_len(n)), color = each(d$color),
    opacity = each(d$opacity), width = each(d$width),
    section = each(d$section))
  heads <- which(as.logical(curves$arrow))
  arms <- lapply(c(-1, 1), function(side) data.frame(
    x = as.vector(rbind(curves$arrowBack[heads], d$end[heads])),
    y = as.vector(rbind(d$end_row[heads] + 0.5 + side * curves$arrowRows,
      d$end_row[heads] + 0.5)),
    path = rep(n + seq_along(heads) + (side > 0) * length(heads), each = 2),
    color = rep(d$color[heads], each = 2),
    opacity = rep(d$opacity[heads], each = 2),
    width = rep(d$width[heads], each = 2),
    section = rep(d$section[heads], each = 2)))
  rbind(paths, arms[[1]], arms[[2]])
}

# A connector's curve trains its panel's y scale only between its two ends,
# so a panel holds its section's rows, and draws whole: where both ends are
# in the panel, a dip past its last row runs down over the sections below,
# as the display draws it
GeomJbrowseConnectors <- ggplot2::ggproto("GeomJbrowseConnectors",
  ggplot2::GeomPath,
  setup_data = function(data, params) {
    data <- ggplot2::GeomPath$setup_data(data, params)
    data$curve_y <- data$y
    ends <- function(y) range(y[1], y[length(y)])
    low <- stats::ave(data$y, data$group, FUN = function(y) ends(y)[1])
    high <- stats::ave(data$y, data$group, FUN = function(y) ends(y)[2])
    data$y <- pmin(pmax(data$y, low), high)
    data
  },
  draw_panel = function(self, data, panel_params, coord, arrow = NULL,
                        arrow.fill = NULL, lineend = "butt", linejoin = "round",
                        linemitre = 10, na.rm = FALSE) {
    rows <- range(panel_params$y.range)
    ends_in <- stats::ave(data$y >= rows[1] & data$y <= rows[2], data$group,
      FUN = all)
    data$y <- data$curve_y
    draw <- function(d) if (nrow(d)) {
      ggplot2::ggproto_parent(ggplot2::GeomPath, self)$draw_panel(d,
        panel_params, coord, arrow, arrow.fill, lineend, linejoin, linemitre,
        na.rm)
    } else {
      ggplot2::zeroGrob()
    }
    grid::grobTree(draw(data[!ends_in, , drop = FALSE]),
      grid::gTree(children = grid::gList(draw(data[ends_in, , drop = FALSE])),
        name = grid::grobName(prefix = "connectors"), cl = "ggjbrowse_spill"))
  })

# The panel's sides and top, its bottom moved down to the figure's
#' @exportS3Method grid::makeContext
makeContext.ggjbrowse_spill <- function(x) {
  panel <- grid::convertHeight(grid::unit(1, "npc"), "in", valueOnly = TRUE)
  below <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"),
    valueOnly = TRUE)$y
  if (panel > 0) {
    x$vp <- grid::viewport(y = 1, just = "top",
      height = grid::unit(panel + below, "in"), xscale = c(0, 1),
      yscale = c(-below / panel, 1), clip = "on")
  }
  x
}

# The chords the display's connector strip is built from
CONNECTOR_SEGMENTS <- 48

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_skips <- function(mapping = NULL, data = NULL, ...) {
  data <- replacing(data, "gaps", "geom_jbrowse_skips")
  jbrowse_layer(ggplot2::GeomSegment, data, function(x) {
    d <- x$gaps[x$gaps$type == "skip", , drop = FALSE]
    d$alpha <- rep(x$glyph$intronAlpha, nrow(d))
    d
  }, mapping, ggplot2::aes(x = start, xend = end, y = row + 0.5,
    yend = row + 0.5, colour = I(color), alpha = I(alpha)),
    list(linewidth = px_to_linewidth(1), ...))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_deletions <- function(mapping = NULL, data = NULL,
                                   width = NULL, ...) {
  data <- replacing(data, "gaps", "geom_jbrowse_deletions")
  jbrowse_layer(ggplot2::GeomRect, data, function(x) {
    d <- x$gaps[x$gaps$type == "deletion", , drop = FALSE]
    d$alpha <- mark_alpha(x, width, "deletions",
      data.frame(length = d$length, fade = d$fade))$alpha
    widen <- pmax(0, 1 / px_of(x, width) - (d$end - d$start)) / 2
    d$xmin <- d$start - widen
    d$xmax <- d$end + widen
    d
  }, mapping, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = row + inset,
    ymax = row + 1 - inset, fill = I(color), alpha = I(alpha)), list(...), rows = TRUE)
}

# A per-position table drawn as rects one base wide, a pixel at least, over
# the read's row unless `defaults` says otherwise; `prep` adjusts the table
# first
position_rects <- function(table, geom, data, mapping, width, params,
                           defaults, prep = NULL, rows = TRUE) {
  data <- replacing(data, table, geom)
  defaults <- with_defaults(defaults, ggplot2::aes(xmin = position,
    xmax = xmax, ymin = row + inset, ymax = row + 1 - inset))
  jbrowse_layer(ggplot2::GeomRect, data, function(x) {
    d <- if (table %in% SUMMARIES) summary_table(x, table) else x[[table]]
    if (!is.null(prep)) d <- prep(d, x)
    d$xmax <- d$position + max(1, 1 / px_of(x, width))
    d
  }, mapping, defaults, params, rows = rows)
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_modifications <- function(mapping = NULL, data = NULL,
                                       width = NULL, ...) {
  position_rects("modifications", "geom_jbrowse_modifications", data, mapping,
    width, list(...), ggplot2::aes(fill = I(color), alpha = I(opacity)))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_qualities <- function(mapping = NULL, data = NULL,
                                   width = NULL, ...) {
  position_rects("qualities", "geom_jbrowse_qualities", data, mapping, width,
    list(...), ggplot2::aes(fill = I(color)))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_mismatches <- function(mapping = NULL, data = NULL,
                                    width = NULL, ...) {
  position_rects("mismatches", "geom_jbrowse_mismatches", data, mapping,
    width, list(...), ggplot2::aes(fill = I(color), alpha = I(alpha)),
    prep = function(d, x) {
      d$alpha <- mark_alpha(x, width, "mismatches",
        d[c("fade", "quality")])$alpha
      d
    })
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_insertions <- function(mapping = NULL, data = NULL,
                                    width = NULL, ...) {
  data <- replacing(data, "insertions", "geom_jbrowse_insertions")
  jbrowse_layer(ggplot2::GeomRect, data, function(x) {
    d <- x$insertions
    mark <- mark_alpha(x, width, "insertions", d[c("length", "fade")])
    d$alpha <- mark$alpha
    half <- mark$widthPx / px_of(x, width) / 2
    d$xmin <- d$position - half
    d$xmax <- d$position + half
    d
  }, mapping, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = row + inset,
    ymax = row + 1 - inset, fill = I(color), alpha = I(alpha)), list(...),
    rows = TRUE)
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_clips <- function(mapping = NULL, data = NULL,
                               width = NULL, ...) {
  data <- replacing(data, "clips", "geom_jbrowse_clips")
  jbrowse_layer(ggplot2::GeomSegment, data, function(x) {
    d <- x$clips
    d$alpha <- mark_alpha(x, width, "clips", d["fade"])$alpha
    d
  }, mapping, ggplot2::aes(x = position, xend = position, y = row + inset,
    yend = row + 1 - inset, colour = I(color), alpha = I(alpha)),
    list(linewidth = px_to_linewidth(1), ...), rows = TRUE)
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_letters <- function(mapping = NULL, data = NULL, width = NULL,
                                 ...) {
  data <- replacing(data, NULL, "geom_jbrowse_letters")
  letters <- function(x) {
    d <- x$mismatches
    d$alpha <- mark_alpha(x, width, "mismatches",
      d[c("fade", "quality")])$letterAlpha
    d[d$alpha > 0, , drop = FALSE]
  }
  list(
    jbrowse_layer(ggplot2::GeomText, data, letters,
      for_geom(mapping, ggplot2::GeomText),
      ggplot2::aes(x = position + 0.5, y = row + 0.5, label = base,
        alpha = I(alpha)),
      list(size = 2.6, colour = "black", ...)),
    jbrowse_layer(ggplot2::GeomLabel, data, function(x) x$insertions,
      for_geom(mapping, ggplot2::GeomLabel),
      ggplot2::aes(x = position, y = row + 0.5, label = length, fill = I(color)),
      list(size = 2.2, colour = "white",
        label.padding = grid::unit(0.1, "lines"), linewidth = 0, ...)))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_coverage <- function(mapping = NULL, data = NULL, ...) {
  data <- replacing(data, "coverage", "geom_jbrowse_coverage")
  jbrowse_layer(ggplot2::GeomRect, data, function(x) {
    d <- summary_table(x, "coverage")
    d$base <- rep(bar_base(x), nrow(d))
    d[d$depth > d$base, , drop = FALSE]
  }, mapping, ggplot2::aes(xmin = start, xmax = end, ymin = base, ymax = depth,
      fill = I(color)), list(...))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_alleles <- function(mapping = NULL, data = NULL, width = NULL,
                                 ...) {
  position_rects("allele_coverage", "geom_jbrowse_alleles", data, mapping,
    width, list(...), with_defaults(ggplot2::aes(fill = I(color)), stack_rect),
    rows = FALSE, prep = function(a, x) on_bar(a[a$shown, , drop = FALSE], x))
}

stack_rect <- ggplot2::aes(ymin = low, ymax = high)

# The depth the band's bars grow from: the axis's bottom, which a log axis
# floors at one read
bar_base <- function(x) x$y_scale$domain[1]

# A stack's `from` and `to` as the display places them, shares of its bar's
# drawn height from the bar's base, so a share means the same length on a
# log or symlog axis as on a linear one
on_bar <- function(d, x) {
  tr <- score_transform(x$y_scale)
  base <- tr$transform(bar_base(x))
  at <- function(share) tr$inverse(base + share * (tr$transform(d$depth) -
    base))
  d$low <- at(d$from)
  d$high <- at(d$to)
  d
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_interbase <- function(mapping = NULL, data = NULL, ...) {
  data <- replacing(data, "interbase_coverage", "geom_jbrowse_interbase")
  jbrowse_layer(GeomInterbase, data, function(x) {
    d <- summary_table(x, "interbase_coverage")
    full <- 2 * x$y_scale$domain[2]
    n <- nrow(d)
    d$hang <- if (full > 0) d$from / full else rep(0, n)
    d$hang_end <- if (full > 0) d$to / full else rep(0, n)
    d$top <- rep(px_to_pt(x$glyph$interbaseTop), n)
    d$inset <- rep(px_to_pt(x$glyph$coverageInset), n)
    d$width <- rep(px_to_pt(1), n)
    d
  }, mapping, ggplot2::aes(x = position, hang = hang, hang_end = hang_end,
    top = I(top), inset = I(inset), width = I(width), fill = I(color)),
    list(...))
}

# Each position's stack as the display hangs it from the band's top, below
# the indicator triangles' tip row: `hang` and `hang_end` are fractions of
# the depth area, half of it for a stack as deep as the domain's top, so the
# hang is linear on any y scale and trains none
GeomInterbase <- ggplot2::ggproto("GeomInterbase", ggplot2::Geom,
  required_aes = c("x", "hang", "hang_end", "top", "inset", "width"),
  default_aes = ggplot2::aes(fill = "grey30", alpha = NA),
  draw_key = ggplot2::draw_key_rect,
  draw_panel = function(data, panel_params, coord) {
    d <- coord$transform(data, panel_params)
    if (!nrow(d)) return(grid::nullGrob())
    area <- grid::unit(1, "npc") - grid::unit(2 * d$inset, "pt")
    below <- function(f) {
      grid::unit(1, "npc") - grid::unit(d$top, "pt") - f * area
    }
    grid::rectGrob(
      x = grid::unit(d$x, "npc"), y = below(d$hang),
      width = grid::unit(d$width, "pt"),
      height = below(d$hang) - below(d$hang_end),
      just = c("left", "top"),
      gp = grid::gpar(fill = ggplot2::alpha(d$fill, d$alpha), col = NA))
  })

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_indicators <- function(mapping = NULL, data = NULL, ...) {
  data <- replacing(data, "indicators", "geom_jbrowse_indicators")
  jbrowse_layer(GeomIndicator, data, function(x) {
    d <- summary_table(x, "indicators")
    d$width <- rep(px_to_pt(x$glyph$indicatorWidth), nrow(d))
    d$height <- rep(px_to_pt(x$glyph$indicatorHeight), nrow(d))
    d
  }, mapping, ggplot2::aes(x = position, fill = I(color), width = I(width),
    height = I(height)), list(...))
}

# A display's px in grid's points, which are 72.27 to the inch
px_to_pt <- function(px) px / PX_PER_INCH * 72.27

# Pixels at the figure's PX_PER_INCH as ggplot's linewidth, which ggplot
# multiplies by .pt into a device lwd, counted in 96ths of an inch
px_to_linewidth <- function(px) px / PX_PER_INCH * 96 / ggplot2::.pt

# A triangle `width` by `height` points at each `x`, its apex pointing down
# from the panel's top edge, whatever the y scale
GeomIndicator <- ggplot2::ggproto("GeomIndicator", ggplot2::Geom,
  required_aes = c("x", "width", "height"),
  default_aes = ggplot2::aes(fill = "grey30", alpha = NA),
  draw_key = ggplot2::draw_key_polygon,
  draw_panel = function(data, panel_params, coord) {
    d <- coord$transform(data, panel_params)
    n <- nrow(d)
    if (!n) return(grid::nullGrob())
    hw <- rep(d$width / 2, each = 3)
    grid::polygonGrob(
      x = grid::unit(rep(d$x, each = 3), "npc") +
        grid::unit(hw * rep(c(-1, 1, 0), n), "pt"),
      y = grid::unit(1, "npc") -
        grid::unit(rep(d$height, each = 3) * rep(c(0, 0, 1), n), "pt"),
      id = rep(seq_len(n), each = 3),
      gp = grid::gpar(fill = ggplot2::alpha(d$fill, d$alpha), col = NA))
  })

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_modification_coverage <- function(mapping = NULL, data = NULL,
                                               width = NULL, ...) {
  position_rects("modification_coverage", "geom_jbrowse_modification_coverage",
    data, mapping, width, list(...),
    with_defaults(ggplot2::aes(fill = I(color), alpha = I(opacity)), stack_rect),
    rows = FALSE, prep = on_bar)
}

# Each junction the band draws as its arc's points, its stroke the engine's
# px as a linewidth at the figure's PX_PER_INCH, at the engine's opacity
junction_paths <- function(x, width = NULL) {
  j <- shown_junctions(x)
  arcs <- domes(j$start, j$end, junction_apex(x, j, width))
  arcs$color <- j$color[arcs$id]
  arcs$opacity <- j$opacity[arcs$id]
  arcs$section <- j$section[arcs$id]
  arcs$count <- j$count[arcs$id]
  arcs$strand <- j$strand[arcs$id]
  arcs$width <- px_to_linewidth(j$stroke_width[arcs$id])
  arcs
}

# Each junction's apex as a fraction of its band: the engine's `arc_height`,
# or for a split read joining two contigs, which has no span to plot, half as
# high as its feet lie apart at the figure's px per bp, held at the band's
# reach, as the display draws it
junction_apex <- function(x, j, width) {
  reach <- junction_band_px(x) / JUNCTION_BAND_TOP
  apart <- abs(j$end - j$start) * px_of(x, width)
  ifelse(across_contigs(j, x$regions),
    pmin(apart / 2, reach - j$stroke_width / 2) / reach, j$arc_height)
}

# The breakend feet of `d`'s arcs, `d` the junctions table on the figure's
# axis, each as a path of two points: a foot runs the engine's
# `glyph$footPx` pixels from its end at the figure's px per bp, the way
# `start_foot` or `end_foot` says, and stops at the edge of the region holding
# its end, as the display draws it. An end on no region of several has none.
# `arc` is the row of `d` a point's foot belongs to, and `id` sorts a foot
# after its own arc and before the next, the start's foot first, since the
# display paints each arc and then its feet.
breakend_feet <- function(x, d, width) {
  reach <- x$glyph$footPx / px_of(x, width)
  r <- x$regions
  several <- nrow(r) > 1
  tip <- function(at, dir, region) {
    held <- ifelse(is.na(region), 1L, region)
    lo <- if (several) r$cum_start[held] else -Inf
    hi <- if (several) r$cum_end[held] else Inf
    ifelse(several & is.na(region), at, foot_tip(at, dir, reach, lo, hi))
  }
  at <- c(d$start, d$end)
  to <- c(tip(d$start, d$start_foot, d$start_region),
    tip(d$end, d$end_foot, d$end_region))
  drawn <- which(to != at)
  arc <- rep(seq_len(nrow(d)), 2)[drawn]
  data.frame(arc = rep(arc, each = 2),
    id = rep(arc + ifelse(drawn > nrow(d), 2, 1) / 3, each = 2),
    x = as.vector(rbind(at[drawn], to[drawn])))
}

# Where a foot `reach` bp long ends, run from `at` the way `dir` says and
# stopped at `lo` and `hi`, the edges of the region holding it
foot_tip <- function(at, dir, reach, lo, hi) {
  pmin(pmax(at + dir * reach, lo), hi)
}

# The junctions band's arcs and their breakend feet as paths. A foot lies
# half its stroke inside the band, as the display draws it, so the band's
# edge does not cut it.
junction_marks <- function(x, width = NULL) {
  j <- shown_junctions(x)
  arcs <- junction_paths(x, width)
  feet <- breakend_feet(x, j, width)
  px <- JUNCTION_BAND_TOP / junction_band_px(x)
  ticks <- data.frame(id = feet$id, x = feet$x,
    y = j$stroke_width[feet$arc] / 2 * px,
    color = j$color[feet$arc], opacity = j$opacity[feet$arc],
    section = j$section[feet$arc], count = j$count[feet$arc],
    strand = j$strand[feet$arc],
    width = px_to_linewidth(j$stroke_width[feet$arc]))
  rbind(arcs, ticks[names(arcs)])
}

# The junctions band's y axis: an arc's `arc_height` is its apex as a fraction
# of the band, which leaves this much of itself above the tallest
JUNCTION_BAND_TOP <- 1.08

# The junctions band's pixels: its strip's, or its configured height where
# the display draws its arcs over the coverage
junction_band_px <- function(x) {
  strip <- x$band_stack[["junctions"]]
  if (isTRUE(strip > 0)) strip else x$display[["junctions"]]$height
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_junctions <- function(mapping = NULL, data = NULL, width = NULL,
                                   ...) {
  data <- replacing(data, "junctions", "geom_jbrowse_junctions")
  jbrowse_layer(ggplot2::GeomPath, data,
    function(x) junction_marks(x, width), mapping,
    ggplot2::aes(x = x, y = y, group = id, colour = I(color),
      alpha = I(opacity), linewidth = I(width)),
    list(lineend = "butt", ...))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_junction_counts <- function(mapping = NULL, data = NULL,
                                         width = NULL, ...) {
  data <- replacing(data, "junctions", "geom_jbrowse_junction_counts")
  jbrowse_layer(ggplot2::GeomLabel, data, function(x) {
    arcs <- junction_paths(x, width)
    xlim <- xlim_of(x)
    shown <- arcs[arcs$x >= xlim[1] & arcs$x <= xlim[2], , drop = FALSE]
    top <- shown[order(shown$id, -shown$y), , drop = FALSE]
    top[!duplicated(top$id), , drop = FALSE]
  }, mapping, ggplot2::aes(x = x, y = y, label = count),
    list(size = 2.6, linewidth = 0,
      label.padding = grid::unit(0.15, "lines"), ...))
}

# Each connection's arc as points: a dome from foot to foot, its height the
# genomic radius up to the band's reach `top`, as the display rises an arc as
# high as it is wide and flattens one wider than its band
connection_domes <- function(arcs, top) {
  height <- pmin(arcs$y, top)
  points <- domes(arcs$start, arcs$end, height)
  d <- arcs[points$id, , drop = FALSE]
  d$id <- points$id
  d$x <- points$x
  d$height <- height[points$id]
  d$y <- points$y
  d
}

# The read cloud is the band's log insert-size axis
is_cloud <- function(x) identical(x$arc_scale$type, "log")

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_arcs <- function(mapping = NULL, data = NULL, width = NULL,
                              ...) {
  data <- replacing(data, "arcs", "geom_jbrowse_arcs")
  domes <- function(x) {
    a <- summary_table(x, "arcs")
    connection_domes(a[a$shape == "arc", , drop = FALSE], arc_top(x, width))
  }
  bars <- function(x) {
    b <- summary_table(x, "arcs")
    b <- b[b$shape != "arc", , drop = FALSE]
    b$y <- pmax(x$arc_scale$domain[1] %||% -Inf, b$y)
    b
  }
  feet <- function(x) {
    b <- bars(x)
    rbind(transform(b, x = start), transform(b, x = end))
  }
  list(
    jbrowse_layer(ggplot2::GeomPath, data, domes,
      for_geom(mapping, ggplot2::GeomPath),
      ggplot2::aes(x = x, y = y, group = id, colour = I(color),
        linewidth = I(px_to_linewidth(.data$width))), list(...)),
    jbrowse_layer(ggplot2::GeomSegment, data, bars,
      for_geom(mapping, ggplot2::GeomSegment),
      ggplot2::aes(x = start, xend = end, y = y, yend = y, colour = I(color),
        alpha = I(opacity), linewidth = I(px_to_linewidth(.data$width))),
      list(...)),
    jbrowse_layer(ggplot2::GeomPoint, data, feet,
      for_geom(mapping, ggplot2::GeomPoint),
      ggplot2::aes(x = x, y = y, colour = I(color)),
      list(shape = 15, size = 1.3, ...)))
}

#' @rdname geom_jbrowse_reads
#' @export
geom_jbrowse_arc_ticks <- function(mapping = NULL, data = NULL,
                                   width = NULL, ...) {
  data <- replacing(data, "arc_ticks", "geom_jbrowse_arc_ticks")
  jbrowse_layer(ggplot2::GeomPath, data, function(x) tick_paths(x, width),
    mapping, ggplot2::aes(x = x, y = y, group = id, colour = I(color),
      linewidth = I(px_to_linewidth(.data$width))),
    list(lineend = "butt", linejoin = "mitre", ...))
}

# Each interchromosomal tick as a path, as the display draws it: a stem from
# the band's top down to the baseline its arcs rise from, then a foot
# `glyph$tickFootPx` pixels long at the figure's px per bp, running `foot`
# along the baseline half its stroke inside the band, and stopped at the edge
# of its region. A tick on that edge has no foot.
tick_paths <- function(x, width = NULL) {
  t <- summary_table(x, "arc_ticks")
  r <- x$regions
  tip <- foot_tip(t$position, t$foot, x$glyph$tickFootPx / px_of(x, width),
    r$cum_start[t$region], r$cum_end[t$region])
  footed <- tip != t$position
  top <- rep(arc_band_y(x, arc_band_px(x), width), nrow(t))
  sole <- arc_band_y(x, ifelse(footed, t$width / 2, 0), width)
  point <- cbind(rep(seq_len(nrow(t)), each = 3), rep(1:3, nrow(t)))
  point <- point[point[, 2] < 3 | footed[point[, 1]], , drop = FALSE]
  d <- t[point[, 1], , drop = FALSE]
  d$id <- point[, 1]
  d$x <- cbind(t$position, t$position, tip)[point]
  d$y <- cbind(top, sole, sole)[point]
  d
}

# The arc band's reach, as the engine's arc scale gives it: the read cloud's
# widest insert, or as many bp as the arcs' pixels span in a figure `width`
# pixels across, so an arc rises as high as it is wide and one wider than the
# band runs off it, as the display draws it
arc_top <- function(x, width = NULL) {
  s <- x$arc_scale
  if (is_cloud(x)) s$domain[2]
  else (arc_band_px(x) - s$marginPx) / px_of(x, width)
}

# The arc band's pixels: the engine's, or, where the display draws the arcs
# over the coverage band, the arc band's own height, as R draws them apart
arc_band_px <- function(x) {
  s <- x$arc_scale
  if (identical(s$band, "arcs")) s$heightPx
  else x$display$readConnections$height
}

# The arc band's y on its scale `px` pixels up from its baseline: the read
# cloud's log insert size, inset from the band's edges, or bp at the figure's
# px per bp
arc_band_y <- function(x, px, width = NULL) {
  s <- x$arc_scale
  if (is_cloud(x)) {
    10^(log10(s$domain[1]) + (px - s$insetPx) * diff(log10(s$domain)) /
      (arc_band_px(x) - 2 * s$insetPx))
  } else px / px_of(x, width)
}
